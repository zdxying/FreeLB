#!/usr/bin/env bash
# Strong-scaling sweep over MPI ranks for one fixed 3-D domain.
#
#   ./scaling.sh [3d]                    default: 3d
#   N=128 B=4 STEPS=50 RANKS="1 2 4 8" ./scaling.sh
#
# Both schedules run in benchmarks/scaling/3d/scaling_bench3d.exe, selected by
# the 6th positional argument:
#   full    ApplyCellDynamics -> Stream -> NormalFullCommunicate
#   hidden  Stream -> ApplyCellDynamicsWithHiddenComm
# Boundaries ride inside the collision's task selector on both schedules; there
# is no separate boundary manager in the loop.  For 2-D exchange sweeps use
# benchmarks/plain_comm instead.
#
# Throughput is recomputed from the binary's machine-readable [metric] line:
#   aggregate MLUPS = owned_global * steps / best_wall
# where owned_global is the global non-void owned cell count and best_wall is
# rank 0's minimum batch time over 3 internal reps (barrier between reps).
# Efficiency is relative to BASE_RANKS, which must appear in RANKS.
#
# Weak scaling is not attempted here; see slurm/run_weak.sbatch on the cluster.
#
# Environment:
#   ENGINE      full|hidden (default full)
#   N B STEPS   domain edge, blocks per side, timed steps (default 128 4 50)
#   DECOMP      blocks|rcb|planner|adaptive (default blocks)
#   THREADS     OpenMP threads per rank (default 1; requires PROFILE=0)
#   GEOM        uniform|corner|slab|shell (default uniform)
#   PROFILE     0|1 (default 0).  PROFILE=1 adds _HIDDEN_PROFILE phase columns
#               for hidden runs and serializes interior collision under OpenMP.
#   FLOAT_TYPE  double|float (default double)
#   PLAN_THREADS blocks per rank for DECOMP=planner (default 1)
#   CUT_WEIGHT  planner CrossRankCut search weight (default 0.5)
#   OVERLAP_WEIGHT planner Overlap search weight (default 0.5)
#   RANKS       rank list (default "1 2 4 8")
#   BASE_RANKS  rank count used as the 100% efficiency point (default 1; must
#               appear in RANKS)
#   REPS        outer repetitions per rank count, best kept (default 2)
#   SLOTS       slots per node used by the oversubscribe check (default nproc;
#               set it when a multi-node allocation exceeds one node's cores)
#   MPIRUN      launcher (default mpirun)
#   MPIRUN_ARGS extra launcher flags; --use-hwthread-cpus/--oversubscribe are
#               added automatically when np exceeds the visible slots
#   OUT         CSV path (default results/scaling_3d_<engine>_<stamp>.csv)

set -u
cd "$(dirname "$0")"

DIM=${1:-3d}
if [ "$DIM" != "3d" ]; then
  echo "usage: $0 [3d]  (2d was removed with hidden_comm; use benchmarks/plain_comm)" >&2
  exit 2
fi

ENGINE=${ENGINE:-full}
PROFILE=${PROFILE:-0}
FLOAT_TYPE=${FLOAT_TYPE:-double}
DECOMP=${DECOMP:-blocks}
THREADS=${THREADS:-1}
GEOM=${GEOM:-uniform}
PLAN_THREADS=${PLAN_THREADS:-1}
CUT_WEIGHT=${CUT_WEIGHT:-0.5}
OVERLAP_WEIGHT=${OVERLAP_WEIGHT:-0.5}
N=${N:-128}
B=${B:-4}
STEPS=${STEPS:-50}
RANKS=${RANKS:-"1 2 4 8"}
BASE_RANKS=${BASE_RANKS:-1}
REPS=${REPS:-2}
MPIRUN=${MPIRUN:-mpirun}
MPIRUN_ARGS=${MPIRUN_ARGS:-}
STAMP=$(date +%Y%m%d-%H%M%S)
OUT=${OUT:-results/scaling_3d_${ENGINE}_${STAMP}.csv}
EXE=./3d/scaling_bench3d.exe

case "$ENGINE" in full|hidden) ;; *) echo "unknown ENGINE=$ENGINE" >&2; exit 2 ;; esac
case "$PROFILE" in 0|1) ;; *) echo "PROFILE must be 0 or 1" >&2; exit 2 ;; esac
case "$FLOAT_TYPE" in double|float) ;; *) echo "FLOAT_TYPE must be double or float" >&2; exit 2 ;; esac
case "$DECOMP" in
  blocks|rcb|planner|adaptive) ;;
  *) echo "unknown DECOMP=$DECOMP (expected blocks, rcb, planner or adaptive)" >&2; exit 2 ;;
esac
case "$GEOM" in
  uniform|corner|slab|shell) ;;
  *) echo "unknown GEOM=$GEOM (expected uniform, corner, slab or shell)" >&2; exit 2 ;;
esac
case " $RANKS " in
  *" $BASE_RANKS "*) ;;
  *) echo "BASE_RANKS=$BASE_RANKS is not in RANKS ($RANKS)" >&2; exit 2 ;;
esac
if [ $(( N % B )) -ne 0 ]; then
  echo "N=$N is not divisible by B=$B" >&2
  exit 2
fi
if [ "$PROFILE" = "1" ] && [ "$THREADS" -gt 1 ] && [ "$ENGINE" = "hidden" ]; then
  echo "warning: PROFILE=1 serializes hidden interior collision at THREADS=$THREADS" >&2
fi

EXPECT_SCALAR=8
[ "$FLOAT_TYPE" = "float" ] && EXPECT_SCALAR=4
desc=$([ -x "$EXE" ] && "$EXE" --describe 2>/dev/null || true)
got_scalar=$(printf '%s\n' "$desc" | sed -n 's/.*scalar=\([0-9]*\).*/\1/p' | head -1)
got_profile=$(printf '%s\n' "$desc" | sed -n 's/.*profile=\([0-9]*\).*/\1/p' | head -1)
got_mpi=$(printf '%s\n' "$desc" | sed -n 's/.*mpi=\([0-9]*\).*/\1/p' | head -1)
if [ "$got_scalar" != "$EXPECT_SCALAR" ] || [ "$got_profile" != "$PROFILE" ] || [ "$got_mpi" != "1" ]; then
  echo "building $EXE (scalar=$EXPECT_SCALAR profile=$PROFILE mpi=1)" >&2
  make -s -C 3d clean >/dev/null || { echo "clean failed" >&2; exit 1; }
  make -s -C 3d FLOAT_TYPE="$FLOAT_TYPE" PROFILE="$PROFILE" MPI=1 >&2 || { echo "build failed" >&2; exit 1; }
fi

desc=$("$EXE" --describe)
SCALAR=$(printf '%s\n' "$desc" | sed -n 's/.*scalar=\([0-9]*\).*/\1/p' | head -1)
CCVER=$(printf '%s\n' "$desc" | sed -n 's/.*cc=\([^ ]*\).*/\1/p' | head -1)

BLOCKS=$(( B * B * B ))
EDGE=$(( N / B ))
SLOTS=${SLOTS:-$(nproc)}

mkdir -p "$(dirname "$OUT")"
{
  echo "# scaling $DIM engine=$ENGINE scalar=${SCALAR:--} cc=${CCVER:--} profile=$PROFILE N=$N B=$B steps=$STEPS decomp=$DECOMP threads=$THREADS schedule=$ENGINE geom=$GEOM plan_threads=$PLAN_THREADS cut_w=$CUT_WEIGHT ov_w=$OVERLAP_WEIGHT base_ranks=$BASE_RANKS ucx_dev=${UCX_NET_DEVICES:-default} host=$(lscpu | sed -n 's/^Model name: *//p' | head -1) slots=$SLOTS date=$STAMP"
  echo "ranks,blocks,edge,cells_owned_per_rank,best_s,mlups_owned_agg,efficiency,comm_pct,collide_pct,send_pct,recv_pct,waitall_pct,set_pct,shared_pct"
} > "$OUT"

launcher_args() {  # np -> flags for this launcher
  local np=$1 args=$MPIRUN_ARGS
  if [ "$np" -gt "$SLOTS" ]; then
    args="$args --use-hwthread-cpus --oversubscribe"
  fi
  printf '%s' "$args"
}

# one run -> "best owned cf cl send recv wait shared set comm_pct coll_pct csvtail"
run_once() {  # np -> "best owned comm coll csvtail" on success
  local np=$1 out rc best owned cf cl sd rcv wt sh st comm coll csvtail err
  err=$(mktemp)
  out=$("$MPIRUN" $(launcher_args "$np") -np "$np" "$EXE" "$N" "$B" "$STEPS" "$DECOMP" \
    "$THREADS" "$ENGINE" none "$GEOM" "$PLAN_THREADS" "$CUT_WEIGHT" "$OVERLAP_WEIGHT" \
    2>"$err")
  rc=$?
  best=$(printf '%s\n' "$out" | sed -n 's/^\[metric\] .*best_s=\([0-9.]*\).*/\1/p' | head -1)
  owned=$(printf '%s\n' "$out" | sed -n 's/^\[metric\] .*owned_global=\([0-9]*\).*/\1/p' | head -1)
  if [ "$rc" -ne 0 ] || [ -z "$best" ] || [ -z "$owned" ]; then
    echo "run failed (rc=$rc): np=$np N=$N B=$B steps=$STEPS decomp=$DECOMP engine=$ENGINE" >&2
    head -6 "$err" >&2
    printf '%s\n' "$out" | tail -10 >&2
    rm -f "$err"
    return 1
  fi
  rm -f "$err"

  if [ "$ENGINE" = "hidden" ] && [ "$PROFILE" = "1" ]; then
    cf=$(printf '%s\n' "$out" | sed -n 's/.*collideFirst= *\([0-9.]*\)%.*/\1/p' | head -1)
    cl=$(printf '%s\n' "$out" | sed -n 's/.*collideLast= *\([0-9.]*\)%.*/\1/p' | head -1)
    sd=$(printf '%s\n' "$out" | sed -n 's/.*send= *\([0-9.]*\)%.*/\1/p' | head -1)
    rcv=$(printf '%s\n' "$out" | sed -n 's/.*recv= *\([0-9.]*\)%.*/\1/p' | head -1)
    wt=$(printf '%s\n' "$out" | sed -n 's/.*waitall= *\([0-9.]*\)%.*/\1/p' | head -1)
    sh=$(printf '%s\n' "$out" | sed -n 's/.*shared= *\([0-9.]*\)%.*/\1/p' | head -1)
    st=$(printf '%s\n' "$out" | sed -n 's/.*set= *\([0-9.]*\)%.*/\1/p' | head -1)
    if [ -z "$cf" ] || [ -z "$cl" ] || [ -z "$sd" ] || [ -z "$rcv" ] || \
       [ -z "$wt" ] || [ -z "$sh" ] || [ -z "$st" ]; then
      echo "run failed: missing _HIDDEN_PROFILE fields at np=$np" >&2
      return 1
    fi
    read -r comm coll <<<"$(awk -v sd="$sd" -v r="$rcv" -v w="$wt" -v st="$st" -v s="$sh" \
      -v cf="$cf" -v cl="$cl" 'BEGIN { printf "%.1f %.1f", sd+r+w+st+s, cf+cl }')"
    csvtail="$sd,$rcv,$wt,$st,$sh"
  elif [ "$ENGINE" = "hidden" ]; then
    comm="-"; coll="-"
    csvtail="-,-,-,-,-"
  else
    cf=$(printf '%s\n' "$out" | sed -n 's/.*collide= *\([0-9.]*\)%.*/\1/p' | head -1)
    comm=$(printf '%s\n' "$out" | sed -n 's/.*collide=.*comm= *\([0-9.]*\)%.*/\1/p' | head -1)
    if [ -z "$cf" ] || [ -z "$comm" ]; then
      echo "run failed: missing [profile] fields at np=$np" >&2
      return 1
    fi
    coll=$cf
    csvtail="-,-,-,-,-"
  fi
  echo "$best $owned $comm $coll $csvtail"
}

# np -> "mlups best owned cells_per_rank comm coll csvtail"
measure() {  # np
  local np=$1 rep best=0 row b owned comm coll csvtail
  local best_owned=0 best_comm="-" best_coll="-" best_tail="-,-,-,-,-"
  for rep in $(seq "$REPS"); do
    if ! row=$(run_once "$np"); then return 1; fi
    read -r b owned comm coll csvtail <<<"$row"
    if awk -v a="$best" -v b="$b" 'BEGIN { exit !(b > a) }'; then
      best=$b
      best_owned=$owned
      best_comm=$comm
      best_coll=$coll
      best_tail=$csvtail
    fi
  done
  local cells_rank mlups
  cells_rank=$(awk -v c="$best_owned" -v n="$np" 'BEGIN { printf "%.0f", c/n }')
  mlups=$(awk -v bt="$best" -v ce="$best_owned" -v stp="$STEPS" \
    'BEGIN { printf "%.3f", ce*stp/bt/1e6 }')
  echo "$mlups $best $best_owned $cells_rank $best_comm $best_coll $best_tail"
}

echo "== strong scaling, 3d, engine=$ENGINE, domain ${N}^3, steps=$STEPS, profile=$PROFILE, float=$FLOAT_TYPE"
if [ "$DECOMP" = "rcb" ]; then
  echo "== RCB: one compact block per rank"
elif [ "$DECOMP" = "planner" ]; then
  echo "== rank-first planner: $PLAN_THREADS block(s)/rank, cut_w=$CUT_WEIGHT ov_w=$OVERLAP_WEIGHT"
elif [ "$DECOMP" = "adaptive" ]; then
  echo "== AdaptiveOptimization + greedy"
else
  echo "== fixed blocks: $B^3=$BLOCKS blocks of edge $EDGE"
fi
if [ "$ENGINE" = "hidden" ] && [ "$PROFILE" = "1" ]; then
  echo "== comm% is send+recv+waitall+set+shared; collide% is collideFirst+collideLast (_HIDDEN_PROFILE)"
elif [ "$ENGINE" = "hidden" ]; then
  echo "== unprofiled hidden run: phase columns are '-'"
else
  echo "== comm% is NormalFullCommunicate; collide% is ApplyCellDynamics"
fi
echo "== host: $(lscpu | sed -n 's/^Model name: *//p' | head -1), ${SLOTS} slots, $($MPIRUN --version 2>/dev/null | head -1)"
printf '%-6s %-7s %-6s %10s %9s %7s %7s %8s %7s %6s\n' \
  "ranks" "blocks" "edge" "cells/rank" "MLUPS" "eff" "comm%" "collide%" "wait%" "set%"

BASE=0
for np in $RANKS; do
  if ! row=$(measure "$np"); then
    echo "np=$np measurement failed; removing incomplete CSV $OUT" >&2
    rm -f "$OUT"
    exit 1
  fi
  read -r mlups best owned cells comm coll csvtail <<<"$row"
  [ "$np" -eq "$BASE_RANKS" ] && BASE=$mlups
  blk=$BLOCKS
  edg=$EDGE
  if [ "$DECOMP" = "rcb" ]; then
    blk=$np; edg="-"
  elif [ "$DECOMP" = "planner" ]; then
    blk=$(( np * PLAN_THREADS )); edg="-"
  elif [ "$DECOMP" = "adaptive" ]; then
    blk="?"; edg="-"
  fi
  eff=$(awk -v m="$mlups" -v n="$np" -v b="$BASE" -v br="$BASE_RANKS" \
    'BEGIN { printf "%.1f", (b > 0 ? 100*m*br/(n*b) : 0) }')
  if [ "$ENGINE" = "hidden" ] && [ "$PROFILE" = "1" ]; then
    wdisp=$(printf '%s' "$csvtail" | cut -d, -f3)
    sdisp=$(printf '%s' "$csvtail" | cut -d, -f4)
  else
    wdisp="-"; sdisp="-"
    csvtail="-,-,-,-,-"
  fi
  printf '%-6s %-7s %-6s %10d %9.2f %7s %7s %8s %7s %6s\n' \
    "$np" "$blk" "$edg" "$cells" "$mlups" "${eff}%" "$comm" "$coll" "$wdisp" "$sdisp"
  echo "$np,$blk,$edg,$cells,$best,$mlups,$eff,$comm,$coll,$csvtail" >> "$OUT"
done

echo
echo "CSV: $OUT"
