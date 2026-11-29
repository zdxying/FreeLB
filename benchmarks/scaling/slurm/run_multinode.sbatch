#!/bin/bash
# Multi-node strong-scaling phase for cancon: every node count from 1 to N.
#
#   sbatch benchmarks/scaling/slurm/run_multinode.sbatch            # 8 nodes
#   sbatch --nodes=4 benchmarks/scaling/slurm/run_multinode.sbatch
#
# On a web portal that runs a command inside an allocation (nodes already
# selected in the form), use the script as the command instead of sbatch:
#
#   FREELB_DIR=/public/home/hpcuser/FreeLB \
#     bash /public/home/hpcuser/FreeLB/benchmarks/scaling/slurm/run_multinode.sbatch
#
# The script refuses to run outside a Slurm job, so a login-node paste cannot
# start 256 ranks on the login node.
#
# The rank list is derived from the allocation: ranks/node is
# SLURM_NTASKS / SLURM_NNODES, so the same script covers 1..8 nodes and also
# a form that asks for fewer cores per node.  Two decompositions are measured back to
# back in one allocation:
#
#   rcb      one compact block per rank, so every power-of-two rank count is
#            representable; non-power-of-two counts (e.g. 96 at 3 nodes) are
#            skipped because RCBOptimization exits on them.  This is the
#            1..N curve at the node counts it supports.
#   blocks   the fixed 8^3=512-block grid, restricted to the power-of-two
#            node counts that divide it (1,2,4,8).
#
# TRANSPORT selects the inter-node MPI path (default ib):
#   ib   UCX/IB with the default transports, restricted to mlx5_0:1; the
#        cluster's 4-device default hits a UD endpoint timeout on this fabric
#   ucx  the cluster's default UCX/IB stack (known to time out here)
#   rc   UCX/IB reliable-connected only, restricted to mlx5_0:1
#   tcp  OpenMPI ob1 + btl tcp,self; slower fallback that does not use IB
#
# N=256 gives 16.7M cells, 65k owned cells/rank at 256 ranks.  The 1-node
# point (PPN ranks) is measured first and is the efficiency baseline; the
# single-core np=1 point is deliberately skipped because it dominates wall
# time and is not a node count.
#
# Environment: N B STEPS REPS BASE_RANKS (defaults 256 8 20 2; BASE_RANKS is
# set to PPN below).

#SBATCH -J flb-multinode
#SBATCH -p kshctest
#SBATCH -N 4
#SBATCH --ntasks-per-node=32
#SBATCH --exclusive
#SBATCH -t 00:30:00
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.out

set -euo pipefail
if [ -z "${SLURM_JOB_ID:-}" ]; then
  echo "run_multinode.sbatch must run inside a Slurm allocation" >&2
  echo "  sbatch ... or the portal's job-command field, not the login shell" >&2
  exit 2
fi
REPO=${FREELB_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}
cd "$REPO"
source benchmarks/scaling/slurm/env.sh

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
    echo "unknown TRANSPORT=$TRANSPORT (use ucx, rc or tcp)" >&2
    exit 2
    ;;
esac

N=${N:-256}
B=${B:-8}
STEPS=${STEPS:-20}
REPS=${REPS:-2}
NNODES=${SLURM_NNODES:-8}
NTASKS=${SLURM_NTASKS:-$(( NNODES * 32 ))}
PPN=$(( NTASKS / NNODES ))
if [ "$PPN" -le 0 ]; then
  echo "invalid allocation: NNODES=$NNODES NTASKS=$NTASKS" >&2
  exit 2
fi

export N B STEPS REPS
export BASE_RANKS=$PPN
export SLOTS=$NTASKS
export OMP_NUM_THREADS=1
export OUT=

RES=$REPO/benchmarks/scaling/results
mkdir -p "$RES"
TAG=j${SLURM_JOB_ID}

echo "== transport=$TRANSPORT  UCX_TLS=${UCX_TLS:-}  UCX_NET_DEVICES=${UCX_NET_DEVICES:-}  OMPI_MCA_pml=${OMPI_MCA_pml:-}"
echo "== $NNODES node(s), $PPN ranks/node ($NTASKS total): $(scontrol show hostnames "$SLURM_JOB_NODELIST" | tr '\n' ' ')"
mpirun --version | head -1
make -s -C benchmarks/scaling/3d

# Launch check across the allocation; non-fatal so the sweep still reports
# every point and its failure mode instead of dying here.
if [ "$NNODES" -ge 2 ]; then
  echo "== mpirun launch check on $NTASKS ranks"
  mpirun -np "$NTASKS" hostname | sort | uniq -c ||
    echo "WARNING: ${NNODES}-node mpirun failed"
fi

is_pow2() { [ "$1" -gt 0 ] && [ $(( $1 & ($1 - 1) )) -eq 0 ]; }

if is_pow2 "$PPN"; then
  RANKS="$PPN"
  for k in $(seq 2 "$NNODES"); do
    r=$(( k * PPN ))
    is_pow2 "$r" && RANKS="$RANKS $r"
  done
  echo "== RCB sweep: $RANKS"
  DECOMP=rcb RANKS="$RANKS" OUT="$RES/cancon_3d_rcb_${NNODES}n_${TAG}.csv" \
    bash benchmarks/scaling/scaling.sh 3d
else
  echo "== RCB skipped: PPN=$PPN is not a power of two"
fi

BRANKS="$PPN"
if [ $(( 512 % PPN )) -eq 0 ]; then
  for k in 2 4 8; do
    [ "$k" -le "$NNODES" ] && BRANKS="$BRANKS $(( k * PPN ))"
  done
  echo "== blocks sweep: $BRANKS"
  DECOMP=blocks RANKS="$BRANKS" OUT="$RES/cancon_3d_blocks_${NNODES}n_${TAG}.csv" \
    bash benchmarks/scaling/scaling.sh 3d
else
  echo "== blocks sweep skipped: $PPN ranks/node does not divide the 512-block grid"
fi
