#!/bin/bash
# Strong-scaling sweep on the cancon cluster (Slurm, kshctest partition).
#
#   sbatch benchmarks/scaling/slurm/run_scaling.sbatch
#   N=256 B=4 STEPS=100 RANKS="1 2 4 8 16 32" \
#     sbatch benchmarks/scaling/slurm/run_scaling.sbatch
#   N=256 B=4 RANKS="1 2 4 8 16 32 64" \
#     sbatch --nodes=2 benchmarks/scaling/slurm/run_scaling.sbatch
#
# Each node has 32 cores, so --nodes=N reserves 32*N ranks at most.  The
# domain must be divisible by the rank count in blocks mode; with B=4 that is
# 64 blocks, so 64 ranks is the natural top of the curve.  Use DECOMP=rcb to
# go past it (one compact block per rank).
#
# The executable is built inside the job so the run uses the binary that job's
# toolchain produced.  It compiles with -march=native; the login and compute
# nodes are the same CPU model, so the flag resolves to the same target either
# way.
#
# Environment (all optional):
#   DIM 3d|2d   ENGINE full|hidden   N B STEPS   DECOMP blocks|rcb
#   RANKS       rank list, default "1 2 4 8 16 32"
#   REPS        repetitions per point, default 3
#   THREADS     OpenMP threads per rank, default 1
#   SLOTS       slots per node for the oversubscribe check, default 32

#SBATCH -J flb-scale
#SBATCH -p kshctest
#SBATCH -N 1
#SBATCH --ntasks-per-node=32
#SBATCH --exclusive
#SBATCH -t 00:30:00
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source benchmarks/scaling/slurm/env.sh

DIM=${DIM:-3d}
ENGINE=${ENGINE:-full}
N=${N:-128}
B=${B:-4}
STEPS=${STEPS:-50}
REPS=${REPS:-3}
THREADS=${THREADS:-1}
DECOMP=${DECOMP:-blocks}
RANKS=${RANKS:-"1 2 4 8 16 32"}
SLOTS=${SLOTS:-$(( ${SLURM_NNODES:-1} * 32 ))}

export DIM ENGINE N B STEPS REPS THREADS DECOMP RANKS SLOTS
export OMP_NUM_THREADS=$THREADS
export OUT=${OUT:-$SLURM_SUBMIT_DIR/benchmarks/scaling/results/cancon_${DIM}_${ENGINE}_N${N}_B${B}_j${SLURM_JOB_ID}.csv}

echo "== job $SLURM_JOB_ID on $SLURM_JOB_NODELIST: ${SLURM_NNODES:-1} node(s), engines $ENGINE, ranks: $RANKS"
mpirun --version | head -1

if [ "$ENGINE" = "hidden" ]; then
  make -C benchmarks/hidden_comm "$DIM"
else
  make -C benchmarks/scaling/"$DIM"
fi

bash benchmarks/scaling/scaling.sh "$DIM"
