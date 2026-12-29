#!/bin/bash
# Weak scaling on cancon: fixed cells/rank, domain grows with rank count.
# Also absorbs the former weak+soak job via SWEEPS and SOAK_STEPS.
#
# Two modes:
#   # 1) default: ONE weak sweep, no soak
#   sbatch benchmarks/scaling/slurm/run_weak.sbatch
#   sbatch --dependency=afterok:<strong_jobid> benchmarks/scaling/slurm/run_weak.sbatch
#
#   # 2) weak+soak reproduction: 3 weak sweeps (each its own CSV)
#   #    + a long soak on all allocated ranks in the same allocation
#   SWEEPS=3 SOAK_STEPS=1000 sbatch benchmarks/scaling/slurm/run_weak.sbatch
#   SWEEPS=3 SOAK_STEPS=2000 sbatch benchmarks/scaling/slurm/run_weak.sbatch
#
# One rank count per node count: 32, 64, 128 ranks on 1, 2, 4 nodes.  N is
# chosen as cbrt(ranks * CELLS_PER_RANK), so every point keeps roughly the
# same owned cells per rank.  RCB is used because it gives one compact block
# per rank and accepts any power-of-two rank count; the 512-block grid would
# change blocks/rank between points and is not a weak-scaling test.
#
# Environment (all optional):
#   SWEEPS        weak sweeps per allocation, default 1 (each sweep writes
#                 its own CSV: OUT for SWEEPS=1, weak_sweep<s>_j<id>.csv or
#                 ${OUT%.csv}_s<s>.csv for SWEEPS>1)
#   SOAK_STEPS    soak steps on SOAK_RANKS ranks, default 0 (no soak).  The
#                 benchmark itself takes the best of 3 internal repetitions,
#                 so SOAK_STEPS=1000 runs ~3x1000 steps (~10 min on 128 ranks)
#   SOAK_N SOAK_B soak domain/blocks edge, defaults 512 and 8 (old soak args)
#   SOAK_RANKS    ranks for the soak, default NTASKS (all allocated ranks)
#   CELLS_PER_RANK (1e6), STEPS (10), REPS (1), B (8, unused by RCB)
#   OUT           weak CSV path (single-sweep default
#                 cancon_3d_weak_<nodes>n_j<id>.csv)
#   RES           output directory, default $REPO/benchmarks/scaling/results;
#                 the soak log tee's stdout+stderr to soak_N<n>_<steps>_j<id>.log
#   TRANSPORT     ib (default; pins mlx5_0:1) | ucx | rc | tcp
#   GCC_VER       13.3.0 default (env.sh), FLOAT_TYPE double, CLEAN_BUILD 0
#                 (set CLEAN_BUILD=1 to `make clean` and rebuild from scratch
#                 so FLOAT_TYPE switches cannot reuse stale objects)

#SBATCH -J flb-weak
#SBATCH -p kshctest
#SBATCH -N 4
#SBATCH --ntasks-per-node=32
#SBATCH --exclusive
#SBATCH -t 00:45:00
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.out

set -uo pipefail
if [ -z "${SLURM_JOB_ID:-}" ] && [ -z "${SLURM_JOBID:-}" ]; then
  echo "run_weak.sbatch must run inside a Slurm allocation" >&2
  echo "  sbatch ... or the portal's job-command field, not the login shell" >&2
  exit 2
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" 2>/dev/null && pwd || true)
CANDS=("${FREELB_DIR:-}" "${SLURM_SUBMIT_DIR:-}")
[ -n "$SCRIPT_DIR" ] && CANDS+=("$SCRIPT_DIR/../../..")
CANDS+=("$PWD")
REPO=
for cand in "${CANDS[@]}"; do
  if [ -n "$cand" ] && [ -f "$cand/benchmarks/scaling/3d/Makefile" ]; then
    REPO=$(cd "$cand" && pwd)
    break
  fi
done
if [ -z "$REPO" ]; then
  echo "run_weak.sbatch: cannot locate repo root (set FREELB_DIR=/path/to/FreeLB)" >&2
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

NODES=${SLURM_NNODES:-${SLURM_JOB_NUM_NODES:-4}}
NTASKS=${SLURM_NTASKS:-$(( NODES * ${SLURM_NTASKS_PER_NODE:-32} ))}
PPN=$(( NTASKS / NODES ))
CELLS=${CELLS_PER_RANK:-1000000}
STEPS=${STEPS:-10}
REPS=${REPS:-1}
B=${B:-8}
SWEEPS=${SWEEPS:-1}
SOAK_STEPS=${SOAK_STEPS:-0}
SOAK_N=${SOAK_N:-512}
SOAK_B=${SOAK_B:-8}
SOAK_RANKS=${SOAK_RANKS:-$NTASKS}
FLOAT_TYPE=${FLOAT_TYPE:-double}
PROFILE=${PROFILE:-0}
CLEAN_BUILD=${CLEAN_BUILD:-0}
MPIRUN=${MPIRUN:-mpirun}
BENCH=benchmarks/scaling/3d/scaling_bench3d.exe
EXE=./$BENCH

if [ "$SWEEPS" -lt 1 ]; then
  echo "SWEEPS must be >= 1 (got $SWEEPS)" >&2
  exit 2
fi

RES=${RES:-$REPO/benchmarks/scaling/results}
mkdir -p "$RES"
TAG=j${SLURM_JOB_ID:-manual}

export OMP_NUM_THREADS=1

echo "== transport=$TRANSPORT  UCX_NET_DEVICES=${UCX_NET_DEVICES:-}  OMPI_MCA_pml=${OMPI_MCA_pml:-}"
echo "== $NODES node(s), $PPN ranks/node ($NTASKS total), ~$CELLS cells/rank, sweeps=$SWEEPS, soak_steps=$SOAK_STEPS"
echo "== hosts: $(scontrol show hostnames "${SLURM_JOB_NODELIST:-}" 2>/dev/null | tr '\n' ' ' || true)"
"$MPIRUN" --version 2>/dev/null | head -1 || true

if [ "$CLEAN_BUILD" = "1" ]; then
  make -s -C benchmarks/scaling/3d clean || exit 1
fi
if ! make -s -C benchmarks/scaling/3d FLOAT_TYPE=$FLOAT_TYPE PROFILE=$PROFILE MPI=1; then
  echo "== build failed" >&2
  exit 1
fi

# What the binary was built with, from the binary itself: FLOAT_TYPE is not a
# tracked make dependency, so a stale executable would otherwise write rows
# that look identical to the previous precision.
SCALAR=-; CCVER=-
if [ -x "$EXE" ]; then
  desc=$("$EXE" --describe 2>/dev/null || true)
  echo "== binary: $desc"
  SCALAR=$(printf '%s\n' "$desc" | sed -n 's/.*scalar=\([0-9]*\).*/\1/p' | head -1)
  CCVER=$(printf '%s\n' "$desc" | sed -n 's/.*cc=\([^ ]*\).*/\1/p' | head -1)
fi

is_pow2() { [ "$1" -gt 0 ] && [ $(( $1 & ($1 - 1) )) -eq 0 ]; }

run_weak_sweep() {
  local csv=$1 sweep_steps=$STEPS sweep_reps=$REPS
  {
    echo "# weak scaling 3d engine=full scalar=${SCALAR:--} cc=${CCVER:--} cells_per_rank=$CELLS steps=$sweep_steps B=$B decomp=rcb threads=1 transport=$TRANSPORT nodes=$NODES host=$(lscpu | sed -n 's/^Model name: *//p' | head -1) date=$(date +%Y%m%d-%H%M%S)"
    echo "ranks,N,cells_owned_per_rank,best_s,mlups_owned_agg,weak_efficiency,comm_pct,collide_pct"
  } > "$csv"

  local BASE=0 k np N run b c best cells out mlups eff comm coll _ failed=0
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
    for _ in $(seq 1 "$sweep_reps"); do
      run=$("$MPIRUN" -np "$np" "$EXE" "$N" "$B" "$sweep_steps" rcb 1 full 2>/dev/null || true)
      [ -z "$run" ] && continue
      b=$(printf '%s\n' "$run" | sed -n 's/^\[metric\] .*best_s=\([0-9.]*\).*/\1/p' | head -1)
      c=$(printf '%s\n' "$run" | sed -n 's/^\[metric\] .*owned_global=\([0-9]*\).*/\1/p' | head -1)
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
      failed=1
      continue
    fi
    mlups=$(awk -v c="$cells" -v s="$sweep_steps" -v b="$best" 'BEGIN { printf "%.3f", c*s/b/1e6 }')
    if [ "$np" -eq "$PPN" ]; then BASE=$mlups; fi
    # weak efficiency: per-rank throughput relative to the PPN-rank point.
    # MLUPS is aggregate, so the ideal grows linearly with np; dividing by
    # np/PPN is what makes 100% mean "same throughput per rank".
    eff=$(awk -v m="$mlups" -v b="${BASE:-0}" -v np="$np" -v bn="$PPN" \
      'BEGIN { if (b > 0) printf "%.1f", 100*m*bn/(np*b); else print "-" }')
    comm=$(printf '%s\n' "$out" | sed -n 's/.*comm= *\([0-9.]*\)%.*/\1/p' | head -1)
    coll=$(printf '%s\n' "$out" | sed -n 's/.*collide= *\([0-9.]*\)%.*/\1/p' | head -1)
    echo "$np,$N,$(( cells / np )),$best,$mlups,$eff,${comm:--},${coll:--}" >> "$csv"
    echo "== np=$np N=$N MLUPS=$mlups weak_eff=$eff%"
  done
  echo "CSV: $csv"
  return "$failed"
}

STATUS=0
for s in $(seq 1 "$SWEEPS"); do
  if [ "$SWEEPS" -eq 1 ]; then
    csv=${OUT:-$RES/cancon_3d_weak_${NODES}n_${TAG}.csv}
  elif [ -n "${OUT:-}" ]; then
    csv="${OUT%.csv}_s${s}.csv"
  else
    csv=$RES/weak_sweep${s}_${TAG}.csv
  fi
  echo
  echo "== weak sweep $s/$SWEEPS: $(date +%H:%M:%S)"
  run_weak_sweep "$csv" || { echo "== weak sweep $s failed" >&2; STATUS=1; }
done

if [ "$SOAK_STEPS" -gt 0 ]; then
  SOAK_LOG=${SOAK_LOG:-$RES/soak_N${SOAK_N}_${SOAK_STEPS}_${TAG}.log}
  echo
  echo "== soak: $SOAK_RANKS ranks, N=$SOAK_N, $SOAK_STEPS steps x3 internal, $(date +%H:%M:%S) -> $SOAK_LOG"
  if ! "$MPIRUN" -np "$SOAK_RANKS" "$REPO/$BENCH" "$SOAK_N" "$SOAK_B" "$SOAK_STEPS" rcb 1 full 2>&1 | tee "$SOAK_LOG"; then
    echo "== soak failed" >&2
    STATUS=1
  fi
  echo "== soak finished $(date +%H:%M:%S), log: $SOAK_LOG"
fi

exit "$STATUS"
