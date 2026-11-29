#!/bin/bash
# Weak-scaling phase on cancon: fixed cells/rank, domain grows with rank count.
#
#   sbatch benchmarks/scaling/slurm/run_weak.sbatch
#   sbatch --dependency=afterok:<strong_jobid> benchmarks/scaling/slurm/run_weak.sbatch
#
# One rank count per node count: 32, 64, 128 ranks on 1, 2, 4 nodes.  N is
# chosen as cbrt(ranks * CELLS_PER_RANK), so every point keeps roughly the
# same owned cells per rank.  RCB is used because it gives one compact block
# per rank and accepts any power-of-two rank count; the 512-block grid would
# change blocks/rank between points and is not a weak-scaling test.
#
# Environment: CELLS_PER_RANK (default 1e6), STEPS (10), REPS (1),
#              B (8, passed to the benchmark but unused by RCB),
#              TRANSPORT (ib default; see run_multinode.sbatch).

#SBATCH -J flb-weak
#SBATCH -p kshctest
#SBATCH -N 4
#SBATCH --ntasks-per-node=32
#SBATCH --exclusive
#SBATCH -t 00:30:00
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.out

set -euo pipefail
if [ -z "${SLURM_JOB_ID:-}" ]; then
  echo "run_weak.sbatch must run inside a Slurm allocation" >&2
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
    echo "unknown TRANSPORT=$TRANSPORT" >&2
    exit 2
    ;;
esac

NODES=${SLURM_NNODES:-4}
NTASKS=${SLURM_NTASKS:-$(( NODES * 32 ))}
PPN=$(( NTASKS / NODES ))
CELLS=${CELLS_PER_RANK:-1000000}
STEPS=${STEPS:-10}
REPS=${REPS:-1}
B=${B:-8}
MPIRUN=${MPIRUN:-mpirun}
EXE=./benchmarks/scaling/3d/scaling_bench3d.exe

RES=$REPO/benchmarks/scaling/results
mkdir -p "$RES"
OUT=${OUT:-$RES/cancon_3d_weak_${NODES}n_j${SLURM_JOB_ID}.csv}

export N B STEPS
export SLOTS=$NTASKS
export OMP_NUM_THREADS=1

echo "== transport=$TRANSPORT  UCX_NET_DEVICES=${UCX_NET_DEVICES:-}  OMPI_MCA_pml=${OMPI_MCA_pml:-}"
echo "== $NODES node(s), $PPN ranks/node ($NTASKS total), ~$CELLS cells/rank"
echo "== hosts: $(scontrol show hostnames "$SLURM_JOB_NODELIST" | tr '\n' ' ')"
"$MPIRUN" --version | head -1
make -s -C benchmarks/scaling/3d

is_pow2() { [ "$1" -gt 0 ] && [ $(( $1 & ($1 - 1) )) -eq 0 ]; }

# What the binary was built with, from the binary itself: FLOAT_TYPE is not a
# tracked make dependency, so a stale executable would otherwise write rows
# that look identical to the previous precision.
SCALAR=-; CCVER=-
if [ -x "$EXE" ]; then
  desc=$("$EXE" --describe 2>/dev/null || true)
  SCALAR=$(printf '%s\n' "$desc" | sed -n 's/.*scalar=\([0-9]*\).*/\1/p' | head -1)
  CCVER=$(printf '%s\n' "$desc" | sed -n 's/.*cc=\([^ ]*\).*/\1/p' | head -1)
fi

{
  echo "# weak scaling 3d engine=full scalar=${SCALAR:--} cc=${CCVER:--} cells_per_rank=$CELLS steps=$STEPS B=$B decomp=rcb threads=1 transport=$TRANSPORT nodes=$NODES host=$(lscpu | sed -n 's/^Model name: *//p' | head -1) date=$(date +%Y%m%d-%H%M%S)"
  echo "ranks,N,cells_owned_per_rank,best_s,mlups_owned_agg,weak_efficiency,comm_pct,collide_pct"
} > "$OUT"

BASE=0
for k in $(seq 1 "$NODES"); do
  np=$(( k * PPN ))
  if ! is_pow2 "$np"; then
    echo "== skip np=$np: RCB requires a power-of-two rank count" >&2
    continue
  fi
  N=$(awk -v np="$np" -v c="$CELLS" 'BEGIN { printf "%d", int(exp(log(np*c)/3) + 0.5) }')
  best=""
  cells=""
  out=""
  for _ in $(seq 1 "$REPS"); do
    run=$("$MPIRUN" -np "$np" "$EXE" "$N" "$B" "$STEPS" rcb 1 full 2>/dev/null || true)
    [ -z "$run" ] && continue
    b=$(printf '%s\n' "$run" | sed -n 's/.*\[result\] best=\([0-9.]*\) s.*/\1/p' | head -1)
    c=$(printf '%s\n' "$run" | sed -n 's/.*Base CellNum: *\([0-9]*\).*/\1/p' | head -1)
    if [ -n "$b" ] && [ -n "$c" ]; then
      if [ -z "$best" ] || awk -v a="$best" -v b="$b" 'BEGIN { exit !(b < a) }'; then
        best=$b
        cells=$c
        out=$run
      fi
    fi
  done
  if [ -z "$best" ]; then
    echo "== np=$np N=$N: run failed" >&2
    continue
  fi
  mlups=$(awk -v c="$cells" -v s="$STEPS" -v b="$best" 'BEGIN { printf "%.3f", c*s/b/1e6 }')
  if [ "$np" -eq "$PPN" ]; then BASE=$mlups; fi
  # weak efficiency: per-rank throughput relative to the PPN-rank point.
  # MLUPS is aggregate, so the ideal grows linearly with np; dividing by
  # np/PPN is what makes 100% mean "same throughput per rank".
  eff=$(awk -v m="$mlups" -v b="${BASE:-0}" -v np="$np" -v bn="$PPN" \
    'BEGIN { if (b > 0) printf "%.1f", 100*m*bn/(np*b); else print "-" }')
  comm=$(printf '%s\n' "$out" | sed -n 's/.*comm= *\([0-9.]*\)%.*/\1/p' | head -1)
  coll=$(printf '%s\n' "$out" | sed -n 's/.*collide= *\([0-9.]*\)%.*/\1/p' | head -1)
  echo "$np,$N,$(( cells / np )),$best,$mlups,$eff,${comm:--},${coll:--}" >> "$OUT"
  echo "== np=$np N=$N MLUPS=$mlups weak_eff=$eff%"
done

echo "CSV: $OUT"
