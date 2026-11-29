#!/bin/bash
# full vs hidden communication schedule at 4 nodes, matched build flags.
#
#   sbatch benchmarks/scaling/slurm/run_hidden.sbatch
#
# docs/PERF.md section 2.2 reports the hidden schedule 13-21% slower on one
# node, but the two engines were built at different optimization levels then:
# benchmarks/hidden_comm used -O2 while benchmarks/scaling used -O3.  This job
# builds both from clean at -O3 -march=native in one allocation, so the
# scheduling difference is the only difference left.
#
# The hidden engine is a profiling build (-D_HIDDEN_PROFILE, which makes its
# interior collision serial).  With one thread per rank that is the same work
# the full engine does, so the comparison holds at THREADS=1 only.
#
# The hidden schedule exists to hide fabric latency, which is why a one-node
# result cannot settle it.  32/64/128 ranks on 4 nodes is the first setting
# where the exchange actually crosses the fabric.
#
#SBATCH -J flb-hidden
#SBATCH -p kshctest
#SBATCH -N 4
#SBATCH --ntasks-per-node=32
#SBATCH --exclusive
#SBATCH -t 00:45:00
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.out

set -uo pipefail
if [ -z "${SLURM_JOB_ID:-}" ]; then
  echo "run_hidden.sbatch must run inside a Slurm allocation" >&2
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

N=${N:-512}
B=${B:-8}
STEPS=${STEPS:-10}
REPS=${REPS:-1}
NNODES=${SLURM_NNODES:-4}
NTASKS=${SLURM_NTASKS:-$(( NNODES * 32 ))}
PPN=$(( NTASKS / NNODES ))
RES=$REPO/benchmarks/scaling/results/matrix_2026-11
mkdir -p "$RES"
TAG=j${SLURM_JOB_ID}
RANKS="$PPN $(( 2 * PPN )) $(( 4 * PPN ))"

export N B STEPS REPS
export BASE_RANKS=$PPN
export SLOTS=$NTASKS
export OMP_NUM_THREADS=1
export DECOMP=rcb THREADS=1 SCHEDULE=full

echo "== full vs hidden: N=$N B=$B steps=$STEPS reps=$REPS"
echo "== $NNODES node(s), $PPN ranks/node ($NTASKS total): $(scontrol show hostnames "$SLURM_JOB_NODELIST" | tr '\n' ' ')"
echo "== g++ $(g++ -dumpversion), UCX_NET_DEVICES=$UCX_NET_DEVICES"

# Both engines from clean: optimization level and FLOAT_TYPE are not tracked as
# make dependencies, so a leftover object would silently keep the old flags.
echo
echo "== build full, $(date +%H:%M:%S)"
make -s -C benchmarks/scaling/3d clean
if ! make -s -C benchmarks/scaling/3d FLOAT_TYPE=double; then
  echo "== full build failed" >&2
  exit 1
fi
desc=$(benchmarks/scaling/3d/scaling_bench3d.exe --describe)
echo "== full binary: $desc"

echo
echo "== build hidden, $(date +%H:%M:%S)"
make -s -C benchmarks/hidden_comm/3d clean
if ! make -s -C benchmarks/hidden_comm/3d; then
  echo "== hidden build failed" >&2
  exit 1
fi
echo "== hidden binary: $(ls -l benchmarks/hidden_comm/3d/hidden_comm_bench3d.exe | awk '{print $5}') bytes"

echo
echo "== phase full: $(date +%H:%M:%S)"
if ! ENGINE=full RANKS="$RANKS" OUT="$RES/hidden_N${N}_full_${TAG}.csv" \
     bash benchmarks/scaling/scaling.sh 3d; then
  echo "== full phase failed" >&2
fi

echo
echo "== phase hidden: $(date +%H:%M:%S)"
if ! ENGINE=hidden RANKS="$RANKS" OUT="$RES/hidden_N${N}_hidden_${TAG}.csv" \
     bash benchmarks/scaling/scaling.sh 3d; then
  echo "== hidden phase failed" >&2
fi

echo
echo "== finished $(date +%H:%M:%S)"
for f in "$RES/hidden_N${N}_full_${TAG}.csv" "$RES/hidden_N${N}_hidden_${TAG}.csv"; do
  [ -f "$f" ] && { echo "-- $f"; cat "$f"; }
done
