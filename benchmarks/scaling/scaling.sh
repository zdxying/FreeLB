#!/usr/bin/env bash
# Strong-scaling sweep over MPI ranks for one fixed domain.
#
#   ./scaling.sh [3d|2d]                 default: 3d
#   N=128 B=4 STEPS=50 RANKS="1 2 4 8" ./scaling.sh
#
# ENGINE selects what is timed:
#   full    (default, 3d only) the whole solver step from benchmarks/scaling/3d:
#           collide, stream, NormalFullCommunicate, boundary managers.  This is
#           the curve that describes the solver; it builds at -O3 -march=native
#           like the examples.
#   hidden  benchmarks/hidden_comm: Stream() plus the hidden-communication step,
#           with the same boundary application and the same flags as the full
#           engine (the boundaries ride inside the collision's task selector on
#           both halves).  Use it to attribute exchange cost; its numbers are not
#           the solver's scaling curve, because the loop is the examples'
#           schedule rather than the full benchmark's.
#
# Why the throughput is recomputed here instead of read from [result]:
#   * both engines print a rank-0 MLUPS whose denominator includes the halo; the
#     total throughput is cells_owned * steps / wall, so it is recomputed from
#     the rank-0 "Base CellNum" line and the wall time;
#   * efficiency is then against the BASE_RANKS run of the same domain (default
#     np=1), and the halo
#     share (reported as cells_alloc / cells_owned) explains the difference.
#
# Weak scaling is not attempted here: it needs constant per-rank memory and a
# real fabric. On one node both are artificial, so the per-rank point would be
# a property of the host, not of the decomposition.
#
# Columns: ranks, blocks, block edge, owned cells per rank, best wall time,
# aggregate owned-cell MLUPS, efficiency vs np=1, and the per-step profile:
# comm (every non-collision phase), collide, then the MPI phases separately
# (send = pack+post, set = wait-for-receives+unpack, waitall = wait for sends)
# and shared (the same-rank halo copy, local work but still decomposition cost).
# The full engine reports collide/stream/comm/boundary instead, and the driver
# maps them onto the same columns as far as they correspond.
#
# Environment:
#   ENGINE      full|hidden (default full; full is 3d only)
#   N B STEPS   domain edge, blocks per side, timed steps (default 128 4 50)
#   DECOMP      blocks|rcb|planner|adaptive (default blocks; non-blocks 3d only)
#   THREADS     OpenMP threads per rank, full engine only (default 1)
#   GEOM        uniform|corner|slab|shell (default uniform; 3d full engine only)
#   PLAN_THREADS blocks per rank for DECOMP=planner (default 1)
#   CUT_WEIGHT  planner CrossRankCut search weight (default 0.5)
#   OVERLAP_WEIGHT planner Overlap search weight (default 0.5)
#   SCHEDULE    full|hidden step schedule inside the full engine (default full)
#   RANKS       rank list (default "1 2 4 8")
#   BASE_RANKS  rank count used as the 100% efficiency point (default 1; it
#               must appear in RANKS)
#   REPS        repetitions per rank count, best kept (default 2)
#   SLOTS       slots per node used by the oversubscribe check (default nproc;
#               set it when a multi-node allocation exceeds one node's cores)
#   MPIRUN      launcher (default mpirun)
#   MPIRUN_ARGS extra launcher flags; --use-hwthread-cpus/--oversubscribe are
#               added automatically when np exceeds the visible slots
#   OUT         CSV path (default results/scaling_<dim>_<stamp>.csv)

set -u
cd "$(dirname "$0")"

DIM=${1:-3d}
case "$DIM" in
  2d) SUB=2d; BENCH=hidden_comm_bench2d; DIMN=2 ;;
  3d) SUB=3d; BENCH=hidden_comm_bench3d; DIMN=3 ;;
  *) echo "usage: $0 [2d|3d]" >&2; exit 2 ;;
esac

ENGINE=${ENGINE:-full}
DECOMP=${DECOMP:-blocks}
THREADS=${THREADS:-1}
SCHEDULE=${SCHEDULE:-full}
GEOM=${GEOM:-uniform}
PLAN_THREADS=${PLAN_THREADS:-1}
CUT_WEIGHT=${CUT_WEIGHT:-0.5}
OVERLAP_WEIGHT=${OVERLAP_WEIGHT:-0.5}

if [ "$ENGINE" = "hidden" ]; then
  EXE=../hidden_comm/$SUB/$BENCH.exe
else
  EXE=./$SUB/scaling_bench$SUB.exe
fi

N=${N:-128}
B=${B:-4}
STEPS=${STEPS:-50}

if [ "$DIM" = "2d" ] && [ "$ENGINE" = "full" ]; then
  echo "ENGINE=full is implemented for 3d only" >&2
  exit 2
fi
# The 2d benchmark ignores a fourth argument, so passing a non-blocks
# decomposition there would silently measure the fixed grid instead.
if [ "$DIM" = "2d" ] && [ "$DECOMP" != "blocks" ]; then
  echo "DECOMP=$DECOMP is implemented for 3d only" >&2
  exit 2
fi
if [ "$ENGINE" = "hidden" ] && [ "$DECOMP" != "blocks" ]; then
  echo "DECOMP=$DECOMP is implemented for the full engine only" >&2
  exit 2
fi
case "$DECOMP" in
  blocks|rcb|planner|adaptive) ;;
  *) echo "unknown DECOMP=$DECOMP (expected blocks, rcb, planner or adaptive)" >&2; exit 2 ;;
esac
if [ "$ENGINE" = "hidden" ] && [ "$GEOM" != "uniform" ]; then
  echo "GEOM=$GEOM is implemented for the full engine only" >&2
  exit 2
fi
case "$GEOM" in
  uniform|corner|slab|shell) ;;
  *) echo "unknown GEOM=$GEOM (expected uniform, corner, slab or shell)" >&2; exit 2 ;;
esac
RANKS=${RANKS:-"1 2 4 8"}
BASE_RANKS=${BASE_RANKS:-1}
case " $RANKS " in
  *" $BASE_RANKS "*) ;;
  *) echo "BASE_RANKS=$BASE_RANKS is not in RANKS ($RANKS)" >&2; exit 2 ;;
esac
REPS=${REPS:-2}
MPIRUN=${MPIRUN:-mpirun}
MPIRUN_ARGS=${MPIRUN_ARGS:-}
STAMP=$(date +%Y%m%d-%H%M%S)
OUT=${OUT:-results/scaling_${DIM}_${ENGINE}_${STAMP}.csv}

mkdir -p results

if [ ! -x "$EXE" ]; then
  echo "building $EXE" >&2
  if [ "$ENGINE" = "hidden" ]; then
    make -s -C ../hidden_comm "$SUB" >/dev/null || { echo "build failed" >&2; exit 1; }
  else
    make -s -C "$SUB" >/dev/null || { echo "build failed" >&2; exit 1; }
  fi
fi

BLOCKS=$(( B * B ))
EDGE=$(( N / B ))
if [ "$DIMN" -eq 3 ]; then BLOCKS=$(( B * B * B )); fi
if [ $(( N % B )) -ne 0 ]; then
  echo "N=$N is not divisible by B=$B" >&2
  exit 2
fi

SLOTS=${SLOTS:-$(nproc)}
launcher_args() {  # np -> flags for this launcher
  local np=$1 args=$MPIRUN_ARGS
  if [ "$np" -gt "$SLOTS" ]; then
    args="$args --use-hwthread-cpus --oversubscribe"
  fi
  printf '%s' "$args"
}

# one run -> "best base cf cl send recv wait shared set"
run_once() {  # np
  local np=$1 out best base cf cl send recv wait sh st err
  err=$(mktemp)
  if [ "$ENGINE" = "hidden" ]; then
    out=$("$MPIRUN" $(launcher_args "$np") -np "$np" "$EXE" "$N" "$B" "$STEPS" "$DECOMP" 2>"$err")
  else
    out=$("$MPIRUN" $(launcher_args "$np") -np "$np" "$EXE" "$N" "$B" "$STEPS" "$DECOMP" \
      "$THREADS" "$SCHEDULE" none "$GEOM" "$PLAN_THREADS" "$CUT_WEIGHT" "$OVERLAP_WEIGHT" \
      2>"$err")
  fi
  if [ -z "$out" ]; then
    echo "  np=$np: no result; first lines of stderr:" >&2
    head -6 "$err" >&2
    rm -f "$err"
    echo "0 0 0 0 0"
    return
  fi
  rm -f "$err"
  best=$(printf '%s\n' "$out" | sed -n 's/.*\[result\] best=\([0-9.]*\) s.*/\1/p' | head -1)
  base=$(printf '%s\n' "$out" | sed -n 's/.*Base CellNum: *\([0-9]*\).*/\1/p' | head -1)
  if [ "$ENGINE" = "hidden" ]; then
    wait=$(printf '%s\n' "$out" | sed -n 's/.*waitall= *\([0-9.]*\)%.*/\1/p' | head -1)
    send=$(printf '%s\n' "$out" | sed -n 's/.*send= *\([0-9.]*\)%.*/\1/p' | head -1)
    recv=$(printf '%s\n' "$out" | sed -n 's/.*recv= *\([0-9.]*\)%.*/\1/p' | head -1)
    cf=$(printf '%s\n' "$out" | sed -n 's/.*collideFirst= *\([0-9.]*\)%.*/\1/p' | head -1)
    cl=$(printf '%s\n' "$out" | sed -n 's/.*collideLast= *\([0-9.]*\)%.*/\1/p' | head -1)
    sh=$(printf '%s\n' "$out" | sed -n 's/.*shared= *\([0-9.]*\)%.*/\1/p' | head -1)
    st=$(printf '%s\n' "$out" | sed -n 's/.*set= *\([0-9.]*\)%.*/\1/p' | head -1)
  else
    # The full engine reports four phases: collide, stream, comm, boundary.
    # comm is everything the exchange costs, stream is the POP rotation, and
    # the hidden engine's per-phase split has no counterpart here.
    cf=$(printf '%s\n' "$out" | sed -n 's/.*collide= *\([0-9.]*\)%.*/\1/p' | head -1)
    cl=0
    send=$(printf '%s\n' "$out" | sed -n 's/.*comm= *\([0-9.]*\)%.*/\1/p' | head -1)
    recv=0
    wait=0
    sh=0
    st=0
  fi
  echo "${best:-0} ${base:-0} ${cf:-0} ${cl:-0} ${send:-0} ${recv:-0} ${wait:-0} ${sh:-0} ${st:-0}"
}

# np -> "mlups best cells cf cl send recv wait shared set"
measure() {  # np
  local np=$1 rep best=0 row b base=0 cf=0 cl=0 sd=0 rc=0 wt=0 sh=0 st=0
  local b2 c2 l2 s2 r2 w2 h2 t2
  for rep in $(seq "$REPS"); do
    row=$(run_once "$np")
    read -r b base c2 l2 s2 r2 w2 h2 t2 <<<"$row"
    if awk -v a="$best" -v b="$b" 'BEGIN { exit !(b > a) }'; then
      best=$b; cf=$c2; cl=$l2; sd=$s2; rc=$r2; wt=$w2; sh=$h2; st=$t2
    fi
  done
  if [ "$best" = "0" ] || [ "$base" = "0" ]; then
    echo "0 0 0 0 0 0 0 0 0 0"
    return
  fi
  awk -v bt="$best" -v ce="$base" -v stp="$STEPS" -v cf="$cf" -v cl="$cl" -v sd="$sd" \
      -v rc="$rc" -v wt="$wt" -v sh="$sh" -v sg="$st" \
    'BEGIN { printf "%.3f %.3f %d %.1f %.1f %.1f %.1f %.1f %.1f %.1f\n", ce*stp/bt/1e6, bt, ce, cf, cl, sd, rc, wt, sh, sg }'
}

if [ "$DECOMP" = "rcb" ]; then
  echo "== strong scaling, $DIM, engine=$ENGINE, domain ${N}^${DIMN}, RCB: one compact block per rank, ${STEPS} steps"
elif [ "$DECOMP" = "planner" ]; then
  echo "== strong scaling, $DIM, engine=$ENGINE, domain ${N}^${DIMN}, rank-first planner: ${PLAN_THREADS} block(s)/rank, ${STEPS} steps"
elif [ "$DECOMP" = "adaptive" ]; then
  echo "== strong scaling, $DIM, engine=$ENGINE, domain ${N}^${DIMN}, AdaptiveOptimization + greedy, ${STEPS} steps"
else
  echo "== strong scaling, $DIM, engine=$ENGINE, domain ${N}^${DIMN}, ${B}^${DIMN}=${BLOCKS} blocks of edge ${EDGE}, ${STEPS} steps"
fi
if [ "$ENGINE" = "full" ]; then
  echo "== threads/rank=$THREADS  schedule=$SCHEDULE  geom=$GEOM  cut_w=$CUT_WEIGHT  ov_w=$OVERLAP_WEIGHT"
fi
echo "== host: $(lscpu | sed -n 's/^Model name: *//p' | head -1), ${SLOTS} slots, $($MPIRUN --version 2>/dev/null | head -1)"
if [ "$ENGINE" = "hidden" ]; then
  echo "== comm% is every non-collision share (send+recv+waitall+set+shared); collide% is collideFirst+collideLast"
else
  echo "== comm% is NormalFullCommunicate; collide% is ApplyCellDynamics; wait%/set% do not apply to this engine"
fi
printf '%-6s %-7s %-6s %10s %9s %7s %7s %8s %7s %6s\n' \
  "ranks" "blocks" "edge" "cells/rank" "MLUPS" "eff" "comm%" "collide%" "wait%" "set%"

# What the binary was built with, from the binary itself: FLOAT_TYPE switching
# needs `make clean` and the flags are not tracked, so a stale executable would
# otherwise produce rows indistinguishable from the previous precision.
# The hidden benchmark is a different source file and has no --describe.
SCALAR=-
CCVER=-
if [ "$ENGINE" = "full" ] && [ -x "$EXE" ]; then
  desc=$("$EXE" --describe 2>/dev/null || true)
  SCALAR=$(printf '%s\n' "$desc" | sed -n 's/.*scalar=\([0-9]*\).*/\1/p' | head -1)
  CCVER=$(printf '%s\n' "$desc" | sed -n 's/.*cc=\([^ ]*\).*/\1/p' | head -1)
fi

{
  echo "# scaling $DIM engine=$ENGINE scalar=${SCALAR:--} cc=${CCVER:--} N=$N B=$B steps=$STEPS decomp=$DECOMP threads=$THREADS schedule=$SCHEDULE geom=$GEOM plan_threads=$PLAN_THREADS cut_w=$CUT_WEIGHT ov_w=$OVERLAP_WEIGHT base_ranks=$BASE_RANKS ucx_dev=${UCX_NET_DEVICES:-default} host=$(lscpu | sed -n 's/^Model name: *//p' | head -1) slots=$SLOTS date=$STAMP"
  echo "ranks,blocks,edge,cells_owned_per_rank,best_s,mlups_owned_agg,efficiency,comm_pct,collide_pct,send_pct,recv_pct,waitall_pct,set_pct,shared_pct"
} > "$OUT"

BASE=0
for np in $RANKS; do
  read -r mlups best cells cf cl sd rc wt sh st <<<"$(measure "$np")"
  if [ "$mlups" = "0" ]; then
    printf '%-6s run failed\n' "$np"
    continue
  fi
  [ "$np" -eq "$BASE_RANKS" ] && BASE=$mlups
  # RCB gives one block per rank and a non-cubic block, so neither the block
  # count nor a single edge describes it.
  blk=$BLOCKS
  edg=$EDGE
  if [ "$DECOMP" = "rcb" ]; then
    blk=$np; edg="-"
  elif [ "$DECOMP" = "planner" ]; then
    blk=$(( np * PLAN_THREADS )); edg="-"
  elif [ "$DECOMP" = "adaptive" ]; then
    blk="?"; edg="-"
  fi
  eff=$( [ "$BASE" != "0" ] && awk -v m="$mlups" -v n="$np" -v b="$BASE" -v br="$BASE_RANKS" 'BEGIN { printf "%.1f", 100*m*br/(n*b) }' || echo "-" )
  comm=$(awk -v a="$sd" -v b="$rc" -v c="$wt" -v d="$st" -v e="$sh" \
    'BEGIN { printf "%.1f", a+b+c+d+e }')
  coll=$(awk -v a="$cf" -v b="$cl" 'BEGIN { printf "%.1f", a+b }')
  # The hidden engine splits the exchange into send/recv/waitall/set/shared; the
  # full engine reports one comm figure, so those columns stay empty.
  if [ "$ENGINE" = "hidden" ]; then
    wdisp="$wt"; sdisp="$st"; csvtail="$sd,$rc,$wt,$st,$sh"
  else
    wdisp="-"; sdisp="-"; csvtail="-,-,-,-,-"
  fi
  printf '%-6s %-7s %-6s %10d %9.2f %7s %7s %8s %7s %6s\n' \
    "$np" "$blk" "$edg" "$(( cells / np ))" "$mlups" "${eff}%" "$comm" "$coll" "$wdisp" "$sdisp"
  echo "$np,$blk,$edg,$(( cells / np )),$best,$mlups,$eff,$comm,$coll,$csvtail" >> "$OUT"
done

echo
echo "CSV: $OUT"
