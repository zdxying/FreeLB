#!/bin/bash
# Weak scaling repeat + a long fabric run on cancon.
#
#   sbatch benchmarks/scaling/slurm/run_weak_soak.sbatch
#   SOAK_STEPS=2000 sbatch benchmarks/scaling/slurm/run_weak_soak.sbatch
#
# Phase 1 repeats the ~1M cells/rank weak curve three times, each sweep writing
# its own CSV.  The committed curve's 64-rank point is 7% low and one external
# repeat cannot tell a real dip from noise; three sweeps in one allocation give
# the spread at each rank count without a second queue wait.
#
# Phase 2 keeps 128 ranks busy for ~10 minutes.  The longest committed job was
# 3:48, and this fabric already dropped a UD endpoint once under the cluster's
# default four-device UCX stack, so a sustained run is the only evidence that
# pinning mlx5_0:1 holds.
#
# The build is clean and asserted: the previous job in the queue leaves
# whichever FLOAT_TYPE it finished with, flags are not tracked as make
# dependencies (make.mk), and the bench's internal repetition is 3, so the soak
# costs 3x its nominal time.
#
# Phase 1 runs with GCC 13.3.0 (the default in env.sh).  The committed weak
# curve is GCC 9.3.0, so compare the two through the compiler delta measured by
# run_matrix.sbatch rather than directly.
#
#SBATCH -J flb-weak
#SBATCH -p kshctest
#SBATCH -N 4
#SBATCH --ntasks-per-node=32
#SBATCH --exclusive
#SBATCH -t 00:45:00
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.out

set -uo pipefail
if [ -z "${SLURM_JOB_ID:-}" ]; then
  echo "run_weak_soak.sbatch must run inside a Slurm allocation" >&2
  exit 2
fi
REPO=${FREELB_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}
cd "$REPO"

GCC_VER=${GCC_VER:-13.3.0}
export GCC_VER
if ! source benchmarks/scaling/slurm/env.sh; then
  echo "== env.sh could not put g++ ${GCC_VER} in PATH" >&2
  exit 2
fi
# Forced, not inherited: a login shell here exports the four-device UCX list
# and sbatch propagates it, which is the configuration that times out.
export UCX_NET_DEVICES=${UCX_NET_DEVICES_FORCE:-mlx5_0:1}

NNODES=${SLURM_NNODES:-4}
NTASKS=${SLURM_NTASKS:-$(( NNODES * 32 ))}
PPN=$(( NTASKS / NNODES ))
RES=$REPO/benchmarks/scaling/results/matrix_2026-11
mkdir -p "$RES"
TAG=j${SLURM_JOB_ID}
BENCH=benchmarks/scaling/3d/scaling_bench3d.exe

echo "== weak+soak: $NNODES node(s), $PPN ranks/node ($NTASKS total)"
echo "== hosts: $(scontrol show hostnames "$SLURM_JOB_NODELIST" | tr '\n' ' ')"
echo "== g++ $(g++ -dumpversion), UCX_NET_DEVICES=$UCX_NET_DEVICES"

make -s -C benchmarks/scaling/3d clean
if ! make -s -C benchmarks/scaling/3d FLOAT_TYPE=double; then
  echo "== build failed" >&2
  exit 1
fi
desc=$("$BENCH" --describe)
echo "== binary: $desc"
scalar=$(printf '%s\n' "$desc" | sed -n 's/.*scalar=\([0-9]*\).*/\1/p')
if [ "$scalar" != "8" ]; then
  echo "== expected a double build, got scalar=${scalar:-none}" >&2
  exit 2
fi

for r in 1 2 3; do
  echo
  echo "== weak sweep $r: $(date +%H:%M:%S)"
  if ! OUT=$RES/weak_sweep${r}_${TAG}.csv STEPS=10 REPS=1 CELLS_PER_RANK=1000000 TRANSPORT=ib \
       bash benchmarks/scaling/slurm/run_weak.sbatch; then
    echo "== weak sweep $r failed" >&2
  fi
done

SOAK_STEPS=${SOAK_STEPS:-1000}
echo
echo "== soak: $NTASKS ranks, N=512, $SOAK_STEPS steps x3 internal, $(date +%H:%M:%S)"
mpirun -np "$NTASKS" "$BENCH" 512 8 "$SOAK_STEPS" rcb 1 full
echo "== soak finished $(date +%H:%M:%S)"
