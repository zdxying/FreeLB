#!/bin/bash
# Strong-scaling sweep on cancon (Slurm, kshctest partition), 3D only.
# Merges the former single-node, multinode and full-vs-hidden Slurm drivers and
# the web-portal wrapper entry point.
#
# Must run inside a Slurm allocation (sbatch or the web portal's job-command
# field); it refuses to run on a login shell.
#
# Examples:
#   # default: 1 node x 32 ranks, full engine, blocks, pow2 ranks 1..32
#   sbatch benchmarks/scaling/slurm/run_scaling.sbatch
#
#   # any rank start: e.g. single-core np=1 only, or start at 16
#   RANKS="1" N=256 B=4 sbatch benchmarks/scaling/slurm/run_scaling.sbatch
#   START_RANK=16 sbatch benchmarks/scaling/slurm/run_scaling.sbatch
#
#   # multi-node equivalent of the old multinode driver (4 nodes x 32 PPN,
#   # node-count points starting at one full node, RCB + blocks CSVs separately):
#   DECOMP=both START_RANK=32 N=256 B=8 STEPS=20 REPS=2 \
#     sbatch -N 4 --ntasks-per-node=32 benchmarks/scaling/slurm/run_scaling.sbatch
#   # (or START_RANK=$PPN inside a portal shell after computing PPN)
#
#   # equivalent of the old full-vs-hidden driver (both back to back in
#   # one allocation, same binary and build flags, 32/64/128 ranks on 4 nodes):
#   ENGINE=both DECOMP=rcb N=512 B=8 STEPS=10 REPS=1 START_RANK=32 \
#     sbatch -N 4 --ntasks-per-node=32 -t 00:45:00 benchmarks/scaling/slurm/run_scaling.sbatch
#
#   # web portal ("command line" field, nodes/cores chosen in the form):
#   # run this file directly with bash from any working directory; it finds
#   # the repo from its own path (or set FREELB_DIR explicitly).  It locates
#   # itself via BASH_SOURCE, not Slurm's spool dir, and never needs sbatch.
#   START_RANK=32 DECOMP=both bash /public/home/hpcuser/FreeLB/benchmarks/scaling/slurm/run_scaling.sbatch
#
# Both ENGINE=full and ENGINE=hidden use benchmarks/scaling/3d/scaling_bench3d.exe
# via scaling.sh (schedule is chosen from ENGINE there), so ENGINE=both does not
# switch binaries or need two different source trees.
#
#SBATCH -J flb-scale
#SBATCH -p kshctest
#SBATCH -N 1
#SBATCH --ntasks-per-node=32
#SBATCH --exclusive
#SBATCH -t 00:30:00
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.out

set -uo pipefail

if [ -z "${SLURM_JOB_ID:-}" ] && [ -z "${SLURM_JOBID:-}" ]; then
  echo "run_scaling.sbatch must run inside a Slurm allocation" >&2
  echo "  sbatch ... or the portal's job-command field, not the login shell" >&2
  exit 2
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" 2>/dev/null && pwd || true)
CANDS=("${FREELB_DIR:-}" "${SLURM_SUBMIT_DIR:-}")
[ -n "$SCRIPT_DIR" ] && CANDS+=("$SCRIPT_DIR/../../..")
CANDS+=("$PWD")
REPO=
for cand in "${CANDS[@]}"; do
  if [ -n "$cand" ] && [ -f "$cand/benchmarks/scaling/scaling.sh" ]; then
    REPO=$(cd "$cand" && pwd)
    break
  fi
done
if [ -z "$REPO" ]; then
  echo "run_scaling.sbatch: cannot locate repo root (set FREELB_DIR=/path/to/FreeLB)" >&2
  exit 2
fi
cd "$REPO"

GCC_VER=${GCC_VER:-13.3.0}
export GCC_VER
if ! source benchmarks/scaling/slurm/env.sh; then
  echo "== env.sh could not put g++ ${GCC_VER} in PATH" >&2
  exit 2
fi

TRANSPORT=${TRANSPORT:-ib}
case "$TRANSPORT" in
  ucx) ;;
  ib)
    # Forced, not inherited: a login shell on this cluster exports the
    # four-device list and sbatch propagates it, which is what times out.
    export UCX_NET_DEVICES=${UCX_NET_DEVICES_FORCE:-mlx5_0:1}
    ;;
  rc)
    export UCX_TLS=rc
    export UCX_NET_DEVICES=${UCX_NET_DEVICES:-mlx5_0:1}
    ;;
  tcp)
    export OMPI_MCA_pml=ob1
    export OMPI_MCA_btl=tcp,self
    ;;
  *)
    echo "unknown TRANSPORT=$TRANSPORT (use ib, ucx, rc or tcp)" >&2
    exit 2
    ;;
esac

ENGINE=${ENGINE:-full}
case "$ENGINE" in
  full|hidden|both) ;;
  *) echo "unknown ENGINE=$ENGINE (use full, hidden or both)" >&2; exit 2 ;;
esac
DECOMP=${DECOMP:-blocks}
case "$DECOMP" in
  blocks|rcb|both) ;;
  *) echo "unknown DECOMP=$DECOMP (use blocks, rcb or both)" >&2; exit 2 ;;
esac

N=${N:-128}
B=${B:-4}
STEPS=${STEPS:-50}
REPS=${REPS:-3}
THREADS=${THREADS:-1}
FLOAT_TYPE=${FLOAT_TYPE:-double}
CLEAN_BUILD=${CLEAN_BUILD:-0}

NNODES=${SLURM_NNODES:-${SLURM_JOB_NUM_NODES:-1}}
PPN=${PPN:-${SLURM_NTASKS_PER_NODE:-32}}
NTASKS=${SLURM_NTASKS:-$(( NNODES * PPN ))}
SLOTS=${SLOTS:-$NTASKS}
START_RANK=${START_RANK:-1}
MAX_RANKS=${MAX_RANKS:-$NTASKS}
USER_BASE_RANKS=${BASE_RANKS:-}

if [ "$START_RANK" -lt 1 ] 2>/dev/null; then
  echo "START_RANK must be a positive integer (got $START_RANK)" >&2
  exit 2
fi

# RANKS wins when given explicitly; otherwise powers of two START_RANK*2^k
# up to MAX_RANKS (default the allocation's task count).
if [ -n "${RANKS:-}" ]; then
  LIST="$RANKS"
  RANKS_EXPLICIT=1
else
  LIST=""
  r=$START_RANK
  while [ "$r" -le "$MAX_RANKS" ]; do
    LIST="${LIST:+$LIST }$r"
    r=$(( r * 2 ))
  done
  RANKS_EXPLICIT=0
fi
if [ -z "$LIST" ]; then
  echo "empty RANKS list (START_RANK=$START_RANK, MAX_RANKS=$MAX_RANKS)" >&2
  exit 2
fi

is_pow2() { [ "$1" -gt 0 ] && [ $(( $1 & ($1 - 1) )) -eq 0 ]; }

# RCB exits on non-power-of-two rank counts (RCBOptimization); blocks needs
# rank count to divide the B^3 grid.  Filter each into its own list and CSV.
rcb_ranks=""
blocks_ranks=""
for r in $LIST; do
  if is_pow2 "$r"; then
    rcb_ranks="${rcb_ranks:+$rcb_ranks }$r"
  else
    echo "== skip rcb np=$r: RCB requires a power-of-two rank count"
  fi
  if [ "$RANKS_EXPLICIT" -eq 1 ] || [ $(( (B * B * B) % r )) -eq 0 ]; then
    blocks_ranks="${blocks_ranks:+$blocks_ranks }$r"
  else
    echo "== skip blocks np=$r: does not divide the $((B*B*B))-block grid"
  fi
done

if [ "$DECOMP" = "blocks" ]; then
  DECOMP_LIST="blocks"
elif [ "$DECOMP" = "rcb" ]; then
  DECOMP_LIST="rcb"
else
  DECOMP_LIST="blocks rcb"
fi
if [ "$ENGINE" = "both" ]; then
  ENGINE_LIST="full hidden"
else
  ENGINE_LIST="$ENGINE"
fi

RES=${RES:-$REPO/benchmarks/scaling/results}
mkdir -p "$RES"
TAG=${TAG:-j${SLURM_JOB_ID:-manual}}
NJOBS=$(( $(printf '%s\n' $ENGINE_LIST | wc -l) * $(printf '%s\n' $DECOMP_LIST | wc -l) ))

export N B STEPS REPS THREADS FLOAT_TYPE SLOTS
export OMP_NUM_THREADS=$THREADS

echo "== job ${SLURM_JOB_ID:-?} on ${SLURM_JOB_NODELIST:-?}: $NNODES node(s), $PPN ranks/node ($NTASKS tasks), PPN=$PPN"
echo "== ENGINE=$ENGINE DECOMP=$DECOMP ranks='$LIST' START_RANK=$START_RANK TRANSPORT=$TRANSPORT"
echo "== transport=$TRANSPORT UCX_TLS=${UCX_TLS:-} UCX_NET_DEVICES=${UCX_NET_DEVICES:-} OMPI_MCA_pml=${OMPI_MCA_pml:-}"
echo "== g++ $(g++ -dumpversion), $(mpirun --version 2>/dev/null | head -1 || true)"
echo "== hosts: $(scontrol show hostnames "${SLURM_JOB_NODELIST:-}" 2>/dev/null | tr '\n' ' ' || true)"

# Build once up front so launch/HCA issues surface before the sweep; with
# CLEAN_BUILD=1 each phase below cleans and rebuilds from scratch as well.
PROFILE=${PROFILE:-0}
export PROFILE
build_bench() {
  make -s -C benchmarks/scaling/3d FLOAT_TYPE="$FLOAT_TYPE" PROFILE="$PROFILE" MPI=1
}
if [ "$CLEAN_BUILD" = "1" ]; then
  make -s -C benchmarks/scaling/3d clean || exit 1
fi
build_bench || { echo "== initial build failed" >&2; exit 1; }

# Non-fatal launch check: report which hosts answered and keep the sweep running.
echo "== mpirun launch check on $NTASKS ranks"
mpirun -np "$NTASKS" hostname | sort | uniq -c || echo "WARNING: mpirun launch check failed"

STATUS=0
for eng in $ENGINE_LIST; do
  for dec in $DECOMP_LIST; do
    if [ "$dec" = "rcb" ]; then
      rlist=$rcb_ranks
    else
      rlist=$blocks_ranks
    fi
    if [ -z "$rlist" ]; then
      echo "== skip $eng/$dec: no usable rank counts"
      continue
    fi
    base=$USER_BASE_RANKS
    case " $rlist " in
      *" $base "*) ;;
      *) base=${rlist%% *} ;;
    esac

    if [ -n "${OUT:-}" ]; then
      if [ "$NJOBS" -eq 1 ]; then
        csv=$OUT
      else
        csv="${OUT%.csv}_${eng}_${dec}.csv"
      fi
    else
      csv="$RES/cancon_3d_${eng}_${dec}_N${N}_${NNODES}n_${TAG}.csv"
    fi

    if [ "$CLEAN_BUILD" = "1" ]; then
      echo "== clean rebuild for $eng/$dec ($(date +%H:%M:%S))"
      make -s -C benchmarks/scaling/3d clean || exit 1
      build_bench || { echo "== build failed for $eng/$dec" >&2; STATUS=1; continue; }
    fi

    echo "== phase $eng/$dec: RANKS='$rlist' BASE_RANKS=$base -> $csv ($(date +%H:%M:%S))"
    if ! ENGINE=$eng DECOMP=$dec RANKS="$rlist" BASE_RANKS=$base OUT="$csv" \
         bash benchmarks/scaling/scaling.sh 3d; then
      echo "== phase $eng/$dec FAILED" >&2
      STATUS=1
    fi
  done
done

echo "== finished $(date +%H:%M:%S), status=$STATUS"
exit "$STATUS"
