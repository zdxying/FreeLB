#!/bin/bash
# Precision x compiler matrix on cancon: {double, float} x {GCC 9.3.0, 13.3.0}.
#
#   sbatch benchmarks/scaling/slurm/run_matrix.sbatch
#   N=512 STEPS=10 sbatch benchmarks/scaling/slurm/run_matrix.sbatch
#
# All four combinations run RCB on N=512 at 32/64/128 ranks inside one 4-node
# allocation, so the rows are one session and directly comparable.  That is the
# point of the job: a point measured in another session is not comparable, and
# both the precision and the compiler change the result by a few percent.
#
# Every phase rebuilds from clean.  Compiler flags and FLOAT_TYPE are not
# tracked as make dependencies (make.mk), so without `make clean` a phase
# silently reuses the previous binary.  Each phase asserts the built binary's
# `--describe` scalar before running, because a stale binary would otherwise
# write rows that look identical to the previous precision.
#
# The GCC 9.3.0 double phase repeats the committed curve
# (results/cancon_2026-11_gcc9.3/strong_N512_j128463906_rcb.csv); its delta is the
# cross-session error bar for every other comparison in the study.
#
# src/xcore/build/install/lib/libxcore.a is a prebuilt library made with GCC
# 4.8.5 and is identical in all four phases, so it does not differentiate them.
#
#SBATCH -J flb-matrix
#SBATCH -p kshctest
#SBATCH -N 4
#SBATCH --ntasks-per-node=32
#SBATCH --exclusive
#SBATCH -t 01:00:00
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.out

set -uo pipefail
if [ -z "${SLURM_JOB_ID:-}" ]; then
  echo "run_matrix.sbatch must run inside a Slurm allocation" >&2
  exit 2
fi
# shellcheck disable=SC1091
source "$(dirname "${BASH_SOURCE[0]}")/common.sh" 2>/dev/null ||
  source "${FREELB_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}/benchmarks/scaling/slurm/common.sh" ||
  { echo "run_matrix.sbatch: cannot locate benchmarks/scaling/slurm/common.sh" >&2; exit 2; }

flb_find_repo run_matrix.sbatch || exit 2
REPO=$PWD

N=${N:-512}
B=${B:-8}
STEPS=${STEPS:-10}
REPS=${REPS:-1}
NNODES=${SLURM_NNODES:-4}
NTASKS=${SLURM_NTASKS:-$(( NNODES * 32 ))}
PPN=$(( NTASKS / NNODES ))
RES=$REPO/benchmarks/scaling/results/cancon_2026-11_gcc13.3
mkdir -p "$RES"
TAG=j${SLURM_JOB_ID}

export N B STEPS REPS
export BASE_RANKS=$PPN
export SLOTS=$NTASKS
export OMP_NUM_THREADS=1
export ENGINE=full DECOMP=rcb THREADS=1

# Not ${UCX_NET_DEVICES:-...}: a login shell on this cluster exports the
# four-device list, sbatch propagates it, and that list is what makes UCX time
# out at multi-node.  The device is probed rather than assumed: some compute
# nodes abort in `ib_iface.c:764 gid->global.interface_id != 0` on mlx5_0:1
# while a neighbouring node runs the same binary, and a `hostname` launch check
# cannot see it because it never opens a real exchange.
BENCH=benchmarks/scaling/3d/scaling_bench3d.exe

echo "== matrix: N=$N B=$B steps=$STEPS reps=$REPS"
echo "== $NNODES node(s), $PPN ranks/node ($NTASKS total): $(scontrol show hostnames "$SLURM_JOB_NODELIST" | tr '\n' ' ')"
echo "== repo $REPO at $(git -C "$REPO" rev-parse HEAD 2>/dev/null || echo 'not a git checkout')"
echo "== mpirun launch check on $NTASKS ranks"
mpirun -np "$NTASKS" hostname | sort | uniq -c | head -5 || echo "WARNING: launch check failed"

# The probe needs a binary; every phase rebuilds anyway, so this build is not
# wasted work beyond one compiler pass.
GCC_VER=13.3.0
flb_source_env || { echo "== env.sh failed" >&2; exit 2; }
make -s -C benchmarks/scaling/3d clean
make -s -C benchmarks/scaling/3d FLOAT_TYPE=double || { echo "== probe build failed" >&2; exit 1; }

PICKED=
pick_device() {
  local dev
  for dev in mlx5_0 mlx5_1 mlx5_2 mlx5_3; do
    echo "== probing $dev:1 on $NTASKS ranks" >&2
    export UCX_NET_DEVICES=$dev:1
    if mpirun -np "$NTASKS" "$BENCH" 128 8 2 rcb 1 full >/dev/null 2>&1; then
      PICKED=$dev:1
      return 0
    fi
  done
  return 1
}

if [ -n "${UCX_NET_DEVICES_FORCE:-}" ]; then
  export UCX_NET_DEVICES=$UCX_NET_DEVICES_FORCE
  echo "== device forced: $UCX_NET_DEVICES"
elif pick_device; then
  export UCX_NET_DEVICES=$PICKED
  echo "== device picked: $UCX_NET_DEVICES"
else
  echo "== no HCA passed a two-step run on this allocation" >&2
  mpirun -np "$NNODES" --map-by ppr:1:node bash -c \
    'hostname; ibv_devinfo -l 2>/dev/null | head -6; ibstat 2>/dev/null | grep -E "^State|^Rate" | head -4' || true
  exit 3
fi

describe() {  # -> "scalar cc"
  flb_describe_fields "$(flb_describe_raw "$BENCH")"
}

run_phase() {  # gcc_ver float_type expected_scalar
  local ver=$1 ft=$2 want=$3 label="gcc${1}" out got scalar cc
  echo
  echo "== phase $label: $(date +%H:%M:%S)"
  GCC_VER=$ver
  if ! flb_source_env; then
    echo "== phase $label FAILED: env.sh could not put g++ ${ver} in PATH" >&2
    return 1
  fi
  echo "== g++ $(g++ -dumpversion), mpicxx $(which mpicxx)"

  make -s -C benchmarks/scaling/3d clean
  if ! make -s -C benchmarks/scaling/3d FLOAT_TYPE=$ft; then
    echo "== phase $label FAILED: build" >&2
    return 1
  fi
  got=$(describe)
  scalar=${got%% *}
  cc=${got#* }
  if [ "${scalar:-x}" != "$want" ]; then
    echo "== phase $label FAILED: binary scalar='${scalar:-none}' (expected $want), cc='${cc:-}'" >&2
    return 1
  fi
  echo "== binary: scalar=$scalar cc=$cc"

  out=$RES/matrix_N${N}_${ft}_${label}_${TAG}.csv
  if ! RANKS="$PPN $(( 2 * PPN )) $(( 4 * PPN ))" OUT="$out" \
       bash benchmarks/scaling/scaling.sh 3d; then
    echo "== phase $label FAILED: run" >&2
    return 1
  fi
  echo "== phase $label done -> $out"
  sed -n '1p' "$out"
}

run_phase 9.3.0  double 8
run_phase 9.3.0  float  4
run_phase 13.3.0 double 8
run_phase 13.3.0 float  4

echo
echo "== matrix finished $(date +%H:%M:%S)"
ls -1 "$RES"/matrix_N${N}_*_${TAG}.csv 2>/dev/null
