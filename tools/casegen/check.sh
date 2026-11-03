#!/usr/bin/env bash
#
# Build and run every casegen golden case.
#
# Steps:
#   1. python3 -m unittest discover -s tools/casegen/tests
#   2. for each tests/feature/casegen*: make clean -> make -> run its TARGET
#
# The generated binaries assert their own fixed checksums, so a non-zero exit
# is a numeric or structural regression.  The CUDA golden is skipped when the
# toolchain or a visible GPU device is missing.
#
# Usage:
#   tools/casegen/check.sh [--no-cuda]
#
#   --no-cuda   skip the CUDA golden even when nvcc and a GPU are present
#
# Exit status: 0 if nothing failed, 1 otherwise.
#
set -u

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
cd "$ROOT"

NO_CUDA=0
while [ $# -gt 0 ]; do
  case "$1" in
    --no-cuda) NO_CUDA=1 ;;
    -h|--help) sed -n '2,18p' "$0"; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
  shift
done

have() { command -v "$1" >/dev/null 2>&1; }

# Order matches the golden list in docs/CASEGEN_PLAN.md.
CASES=(casegen casegen_op casegen_dsl casegen_dsl_math casegen_3d casegen_3d_cu casegen_cu casegen_force casegen_mrt casegen_les casegen_plain)

UNITTEST_LOG="$(mktemp)"
BUILD_LOG="$(mktemp)"
RUN_LOG="$(mktemp)"
trap 'rm -f "$UNITTEST_LOG" "$BUILD_LOG" "$RUN_LOG"' EXIT

pass=0; fail=0; skip=0
FAILED=()
SKIPPED=()

clean_case() {
  make -C "$1" clean >/dev/null 2>&1 || true
}

run_target() {
  if have timeout; then
    timeout 300 "./$1"
  else
    "./$1"
  fi
}

echo "[1/2] generator unit tests"
if ( cd "$ROOT" && python3 -m unittest discover -s tools/casegen/tests ) >"$UNITTEST_LOG" 2>&1; then
  echo "PASS  tools/casegen/tests ($(grep -m1 '^Ran ' "$UNITTEST_LOG" | tr -d '\n'))"
  pass=$((pass+1))
else
  echo "FAIL  tools/casegen/tests"
  tail -n 15 "$UNITTEST_LOG"
  fail=$((fail+1)); FAILED+=("tools/casegen/tests")
fi

if [ "$fail" -ne 0 ]; then
  echo
  echo "-----------------------------------------"
  echo "PASS: $pass   FAIL: $fail   SKIP: $skip"
  printf '  failed: %s\n' "${FAILED[@]}"
  exit 1
fi

echo "[2/2] golden cases"
for name in "${CASES[@]}"; do
  rel="tests/feature/$name"
  is_cuda=0
  grep -qE '^CXXC[[:space:]]*:?=[[:space:]]*nvcc' "$rel/Makefile" && is_cuda=1
  target="$(sed -n 's/^TARGET[[:space:]]*=[[:space:]]*//p' "$rel/Makefile" | head -1 | tr -d '[:space:]')"

  if [ "$is_cuda" = 1 ]; then
    reason=""
    if [ "$NO_CUDA" = 1 ]; then
      reason="--no-cuda"
    elif ! have nvcc; then
      reason="nvcc not found"
    elif ! have nvidia-smi; then
      reason="nvidia-smi not found"
    elif ! nvidia-smi -L >/dev/null 2>&1; then
      reason="no visible GPU device"
    fi
    if [ -n "$reason" ]; then
      echo "SKIP  $rel (cuda: $reason)"
      skip=$((skip+1)); SKIPPED+=("$rel: $reason")
      continue
    fi
  fi

  if [ -z "$target" ]; then
    echo "FAIL  $rel (no TARGET in Makefile)"
    fail=$((fail+1)); FAILED+=("$rel:no-target")
    continue
  fi

  echo "=== $rel"
  clean_case "$rel"
  if ! make -C "$rel" >"$BUILD_LOG" 2>&1; then
    echo "FAIL  $rel (build)"
    tail -n 8 "$BUILD_LOG"
    fail=$((fail+1)); FAILED+=("$rel:build")
    clean_case "$rel"
    continue
  fi

  ( cd "$rel" && run_target "$target" ) >"$RUN_LOG" 2>&1
  rc=$?
  clean_case "$rel"
  if [ "$rc" -ne 0 ]; then
    echo "FAIL  $rel (run rc=$rc)"
    tail -n 10 "$RUN_LOG"
    fail=$((fail+1)); FAILED+=("$rel:run($rc)")
    continue
  fi
  echo "PASS  $rel"
  pass=$((pass+1))
done

echo
echo "-----------------------------------------"
echo "PASS: $pass   FAIL: $fail   SKIP: $skip"
if [ "${#SKIPPED[@]}" -ne 0 ]; then
  printf '  skipped: %s\n' "${SKIPPED[@]}"
fi
if [ "$fail" -ne 0 ]; then
  printf '  failed: %s\n' "${FAILED[@]}"
  exit 1
fi
