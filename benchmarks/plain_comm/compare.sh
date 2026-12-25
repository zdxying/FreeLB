#!/usr/bin/env bash
# commplan vs the pre-plan per-communicator exchange (legacy_comm.h).
#
#   ./compare.sh                       step + comm A/B, REPS=4 rounds of both paths
#   MEASURE=step ./compare.sh          full-step only (MEASURE=comm for exchange only)
#   ASSIGN=rcb ./compare.sh            RCB block assignment instead of greedy
#   REPS=2 SLEEP=0 ./compare.sh        smoke run only (no rest between runs)
#
# Times are world-max batch wall times (MPI_Allreduce max of per-rank times per
# rep, outside the timer).  comm speedup is end-to-end plan vs legacy wall ratio
# (includes persistent buffers/requests and overlap, not coalescing alone).
# Every measurement is an independent mpirun process.  Within one case, odd
# rounds run "plan legacy" and even rounds "legacy plan", so order drift does
# not systematically favour one path.  The script fails (exit 1) if a run
# produces no result or if checksums differ across runs/paths of a case.

set -u
cd "$(dirname "$0")"

MPIRUN=${MPIRUN:-mpirun}
MAKE=${MAKE:-make}
SLEEP=${SLEEP:-2}
REPS=${REPS:-4}
ASSIGN=${ASSIGN:-greedy}
MEASURE=${MEASURE:-both}
OUT=${OUT:-results/comm_plan_compare.csv}
EXTRA_FLAGS=${EXTRA_FLAGS:-}

case "$ASSIGN" in
  greedy) rcb_flag=0 ;;
  rcb) rcb_flag=1 ;;
  *) echo "ASSIGN must be greedy or rcb (got $ASSIGN)" >&2; exit 1 ;;
esac
case "$MEASURE" in
  comm|step|both) ;;
  *) echo "MEASURE must be comm, step or both (got $MEASURE)" >&2; exit 1 ;;
esac
STEPS_FACTOR=${STEPS_FACTOR:-$([ "$MEASURE" = comm ] && echo 4 || echo 1)}

mkdir -p "$(dirname "$OUT")"
$MAKE -s clean >/dev/null 2>&1
$MAKE -s EXTRA_FLAGS="$EXTRA_FLAGS" >/dev/null 2>&1 || { echo "build failed" >&2; exit 1; }

# dim N blocksPerSide ranks steps (scaled by STEPS_FACTOR; default 4 for MEASURE=comm, else 1)
CASES=${CASES:-"2d:120:10:2:2500
2d:120:10:4:2500
2d:120:10:8:4000
2d:240:20:8:800
3d:32:4:8:800
3d:64:2:8:80
3d:64:4:8:60"}

header="dim,N,blocks_per_side,rcb,ranks,path,measure,steps,comms_per_rank,msgs_per_rank,cells_per_rank,comm_us,step_us,mlups,checksum_sum,checksum_sumsq"
echo "$header" >"$OUT"
echo "[compare] ASSIGN=$ASSIGN MEASURE=$MEASURE REPS=$REPS SLEEP=$SLEEP STEPS_FACTOR=$STEPS_FACTOR"

failures=0
while IFS=: read -r dim n b np base_steps; do
  [ -n "$dim" ] || continue
  steps=$((base_steps * STEPS_FACTOR))
  for round in $(seq 1 "$REPS"); do
    if [ $((round % 2)) -eq 1 ]; then
      paths="plan legacy"
    else
      paths="legacy plan"
    fi
    for path in $paths; do
      out=$("$MPIRUN" -np "$np" "./$dim/plain_comm_bench${dim}.exe" "$n" "$b" "$steps" "$path" full "$MEASURE" "$rcb_flag" 2>/dev/null </dev/null)
      comm=$(printf '%s\n' "$out" | sed -n 's/.* comm= *\([0-9.]*\) us.*/\1/p')
      step=$(printf '%s\n' "$out" | sed -n 's/.*step= *\([0-9.]*\) us.*/\1/p')
      mlups=$(printf '%s\n' "$out" | sed -n 's/.*MLUPS= *\([0-9.]*\).*/\1/p')
      comms=$(printf '%s\n' "$out" | sed -n 's/^\[layout_world\] full max_comms=\([0-9]*\).*/\1/p')
      msgs=$(printf '%s\n' "$out" | sed -n 's/^\[layout_world\] full .*max_msgs=\([0-9]*\).*/\1/p')
      cells=$(printf '%s\n' "$out" | sed -n 's/^\[layout_world\] full .*max_cells=\([0-9]*\).*/\1/p')
      chk=$(printf '%s\n' "$out" | sed -n 's/^\[checksum\].*sum=\([^ ]*\).*sumsq=\(.*\)$/\1,\2/p')
      if { [ "$MEASURE" != "comm" ] && [ -z "$step" ]; } || { [ "$MEASURE" != "step" ] && [ -z "$comm" ]; } || [ -z "$chk" ]; then
        echo "[compare] failed: $dim N=$n b=$b np=$np $path round=$round steps=$steps" >&2
        printf '%s\n' "$out" | tail -20 >&2
        failures=$((failures + 1))
      else
        echo "[compare] $dim N=$n b=$b np=$np $path r=$round comm=${comm:-NA}us step=${step:-NA}us"
      fi
      echo "$dim,$n,$b,$rcb_flag,$np,$path,$MEASURE,$steps,$comms,$msgs,$cells,$comm,$step,$mlups,$chk" >>"$OUT"
      sleep "$SLEEP"
    done
  done
done < <(printf '%s\n' "$CASES")

python3 - "$OUT" "$failures" <<'PY'
import csv
import statistics
import sys

path, failures = sys.argv[1], int(sys.argv[2])
rows = list(csv.DictReader(open(path)))
groups = {}
chk_fail = 0
for r in rows:
    key = (r["dim"], r["N"], r["blocks_per_side"], r["rcb"], r["ranks"], r["steps"])
    sig = (r["checksum_sum"], r["checksum_sumsq"])
    groups.setdefault(key, {}).setdefault(r["path"], []).append(r)
per_case_sigs = {}
for r in rows:
    key = (r["dim"], r["N"], r["blocks_per_side"], r["rcb"], r["ranks"], r["steps"])
    per_case_sigs.setdefault(key, set()).add((r["checksum_sum"], r["checksum_sumsq"]))
for key, s in per_case_sigs.items():
    if len(s) != 1:
        print(f"[compare] CHECKSUM MISMATCH for {key}: {s}", file=sys.stderr)
        chk_fail += 1
    for p in ("plan", "legacy"):
        if len(groups.get(key, {}).get(p, [])) == 0:
            print(f"[compare] MISSING {p} rows for {key}", file=sys.stderr)
            chk_fail += 1

def med(rs, field):
    vals = [float(r[field]) for r in rs if r[field]]
    return statistics.median(vals) if vals else float("nan")

print("[compare] medians over REPS independent runs:")
for key, by_path in groups.items():
    if "plan" not in by_path or "legacy" not in by_path:
        continue
    p, l = by_path["plan"], by_path["legacy"]
    if p[0]["comm_us"]:
        pm, lm = med(p, "comm_us"), med(l, "comm_us")
        print(f"  {key[0]} N={key[1]} b={key[2]} np={key[4]} comm us: plan {pm:.1f} vs legacy {lm:.1f} "
              f"(speedup {lm / pm:.3f}x)")
    if p[0]["step_us"]:
        pm, lm = med(p, "step_us"), med(l, "step_us")
        pml, lml = med(p, "mlups"), med(l, "mlups")
        print(f"  {key[0]} N={key[1]} b={key[2]} np={key[4]} step us: plan {pm:.1f} vs legacy {lm:.1f} "
              f"(speedup {lm / pm:.3f}x, MLUPS {pml:.2f} vs {lml:.2f})")

sys.exit(1 if (failures or chk_fail) else 0)
PY
