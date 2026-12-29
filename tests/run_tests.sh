#!/usr/bin/env bash
#
# FreeLB test runner.
#
# Builds and runs every tests/<category>/<name> target and checks its exit
# status.  A target that fails to build or returns non-zero counts as FAIL.
#
# Usage:
#   tests/run_tests.sh [-j N] [--no-cuda] [--no-mpi]
#
#   -j N, --jobs N   build up to N targets concurrently (default: 4, or
#                    nproc when lower; 1 = one at a time)
#   --no-cuda        skip targets that need nvcc / a GPU
#   --no-mpi         skip targets that need mpic++ (block/refblock, smoke mpi build)
#
# The generated casegen goldens (feature/casegen*) are built and run by
# tools/casegen/check.sh (`make test-casegen`), together with the generator
# unit tests; this runner skips them to avoid a second build of the same cases.
#
# A target that must run as a real MPI job sets `MPI_RANKS = N` in its
# Makefile; run_tests.sh then launches it with `mpirun -np N`.
#
# Every target still gets its own `make clean` + full `make` and its binary
# still runs under a 300 s timeout.  Builds run concurrently, but the *runs*
# of MPI targets are serialised: several of them call MPI_Comm_spawn, and
# concurrent ORTE sessions deadlock there (block/amr_comm hung under -j8 and
# -j16).  Non-MPI runs have no such constraint.  Output is buffered per target
# and printed in discovery order, so the log never depends on completion order.
#
# Exit status: 0 if no target failed, 1 otherwise.
#
set -u

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SELF="$SCRIPT_DIR/$(basename "${BASH_SOURCE[0]}")"
cd "$SCRIPT_DIR"

NO_CUDA=0
NO_MPI=0
JOBS=""
while [ $# -gt 0 ]; do
  case "$1" in
    -j|--jobs)
      if [ $# -lt 2 ]; then echo "option $1 needs a value" >&2; exit 2; fi
      JOBS="$2"; shift 2; continue ;;
    --jobs=*) JOBS="${1#--jobs=}" ;;
    -j*)      JOBS="${1#-j}" ;;
    --no-cuda) NO_CUDA=1 ;;
    --no-mpi)  NO_MPI=1 ;;
    -h|--help) sed -n '2,27p' "$SELF"; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
  shift
done

if [ -z "$JOBS" ]; then
  JOBS="$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)"
  case "$JOBS" in ''|*[!0-9]*) JOBS=4 ;; esac
  [ "$JOBS" -ge 1 ] || JOBS=4
  # Four build jobs leave the rest of the machine usable; -j raises it.
  [ "$JOBS" -gt 4 ] && JOBS=4
else
  case "$JOBS" in ''|*[!0-9]*) echo "invalid job count: $JOBS" >&2; exit 2 ;; esac
  if [ "$JOBS" -lt 1 ]; then echo "invalid job count: $JOBS" >&2; exit 2; fi
fi

have() { command -v "$1" >/dev/null 2>&1; }

# OpenMPI refuses to run as root unless told to; other MPI launchers do not
# understand the flag, so only add it when actually running as root.
MPIRUN="mpirun"
if [ "$(id -u)" = "0" ]; then MPIRUN="mpirun --allow-run-as-root"; fi

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# Discover test directories (tests/<category>/<name>/Makefile).
mapfile -t DIRS < <(find . -mindepth 3 -maxdepth 3 -name Makefile -printf '%h\n' \
                      | sed 's|^\./||' | sort)

# Per-target metadata.  KIND is one of: skipcuda, skipmpi, skipcsegen, bad,
# nompi, mpi.
KIND=()
TARGETS=()
RANKS=()
for i in "${!DIRS[@]}"; do
  d="${DIRS[$i]}"
  TARGETS[$i]="$(sed -n 's/^TARGET[[:space:]]*=[[:space:]]*//p' "$d/Makefile" | head -1 | tr -d '[:space:]')"
  RANKS[$i]="$(sed -n 's/^MPI_RANKS[[:space:]]*=[[:space:]]*//p' "$d/Makefile" | head -1 | tr -d '[:space:]')"
  is_cuda=0; grep -qE '^CXXC[[:space:]]*:?=[[:space:]]*nvcc' "$d/Makefile" && is_cuda=1
  is_mpi=0;  grep -qE '^CXXC[[:space:]]*:?=[[:space:]]*mpic\+\+' "$d/Makefile" && is_mpi=1
  is_cse=0;  grep -qE '^REQUIRES_CSE[[:space:]]*=[[:space:]]*1' "$d/Makefile" && is_cse=1
  # A CUDA target may get MPI flags from mpic++; detect the switch too.
  if [ "$is_mpi" = 0 ] && grep -qE '^[[:space:]]*FLAGS[[:space:]]*\+?=.*-DMPI_ENABLED' "$d/Makefile"; then
    is_mpi=1
  fi
  if [ -z "${TARGETS[$i]}" ]; then
    KIND[$i]=bad
  elif [[ "$d" == feature/casegen* ]]; then
    KIND[$i]=skipcasegen
  elif [ "$is_cse" = 1 ] && [ ! -f ../tools/cse/csegen ]; then
    KIND[$i]=skipcsegen
  elif [ "$is_cuda" = 1 ] && { [ "$NO_CUDA" = 1 ] || ! have nvcc; }; then
    KIND[$i]=skipcuda
  elif [ "$is_mpi" = 1 ] && { [ "$NO_MPI" = 1 ] || ! have mpic++; }; then
    KIND[$i]=skipmpi
  elif [ "$is_mpi" = 1 ]; then
    KIND[$i]=mpi
  else
    KIND[$i]=nompi
  fi
done

# Geometry goldens invoke tools/geometry_build from their own Makefiles.  Build
# it once before the parallel phase: two concurrent `make -C tools/geometry_build`
# runs can replace geometry_build.exe while another target is executing it
# (ETXTBSY).  Targets still run the binary themselves; it is read-only at that
# point.
needs_geometry_build=0
for d in "${DIRS[@]}"; do
  if grep -q "tools/geometry_build" "$d/Makefile"; then
    needs_geometry_build=1
    break
  fi
done
if [ "$needs_geometry_build" = 1 ]; then
  if ! make -C ../tools/geometry_build >"$WORK/geometry_build.log" 2>&1; then
    echo "FAIL  tools/geometry_build (prebuild)"
    tail -n 10 "$WORK/geometry_build.log"
    exit 1
  fi
fi

# Phase 1: clean build of one target.  Writes its console block and a status
# token (OK, SKIP, FAIL:<reason>) for the parent.
build_one() {
  local i="$1" d="${DIRS[$1]}" st="$WORK/$1.build.status"
  case "${KIND[$i]}" in
    skipcuda)   echo "SKIP  $d (cuda)"; echo SKIP >"$st"; return ;;
    skipmpi)    echo "SKIP  $d (mpi)";  echo SKIP >"$st"; return ;;
    skipcsegen) echo "SKIP  $d (csegen)"; echo SKIP >"$st"; return ;;
    skipcasegen) echo "SKIP  $d (casegen: make test-casegen)"; echo SKIP >"$st"; return ;;
    bad)        echo "FAIL  $d (no TARGET in Makefile)"; echo "FAIL:no-target" >"$st"; return ;;
  esac
  echo "=== $d"
  make -C "$d" clean >/dev/null 2>&1 || true
  if ! make -C "$d" >"$WORK/$i.make.log" 2>&1; then
    echo "FAIL  $d (build)"; tail -n 8 "$WORK/$i.make.log"
    echo "FAIL:build" >"$st"; return
  fi
  # Compile-only MPI smoke target lives in the same directory.
  if [ "$d" = "feature/instantiation_smoke" ] && have mpic++ && [ "$NO_MPI" = 0 ]; then
    if ! make -C "$d" mpi >"$WORK/$i.make.log" 2>&1; then
      echo "FAIL  $d (mpi build)"; tail -n 8 "$WORK/$i.make.log"
      echo "FAIL:mpi-build" >"$st"; return
    fi
  fi
  echo OK >"$st"
}

# Phase 2: run one built target.  MPI targets are called by the parent one at
# a time; the caller decides that, not this function.
run_one() {
  local i="$1" d="${DIRS[$1]}" tgt="${TARGETS[$1]}" ranks="${RANKS[$1]}" st="$WORK/$1.run.status"
  if [ "$(cat "$WORK/$1.build.status" 2>/dev/null || true)" != OK ]; then
    echo SKIP >"$st"; return
  fi
  local rc=0
  if [ -n "$ranks" ]; then
    ( cd "$d" && timeout 300 $MPIRUN -np "$ranks" "./$tgt" ) >"$WORK/$i.run.log" 2>&1 || rc=$?
  else
    ( cd "$d" && timeout 300 "./$tgt" ) >"$WORK/$i.run.log" 2>&1 || rc=$?
  fi
  if [ "$rc" -ne 0 ]; then
    echo "FAIL  $d (run rc=$rc)"; tail -n 10 "$WORK/$i.run.log"
    echo "FAIL:run($rc)" >"$st"; return
  fi
  echo "PASS  $d"
  echo PASS >"$st"
}

# Run a list of indices with at most $JOBS in flight.  $RUN_FN names the
# function to call (build_one or run_one); each job's console output goes to
# $WORK/<index>.<phase>.out so the parent can print it in discovery order.
RUN_FN=""
run_pool() {
  local phase="$1" running=0 i
  shift
  for i in "$@"; do
    "$RUN_FN" "$i" >"$WORK/$i.$phase.out" 2>&1 &
    running=$((running+1))
    if [ "$running" -ge "$JOBS" ]; then
      wait -n || true
      running=$((running-1))
    fi
  done
  wait
}

build_idx=()
nompi_idx=()
mpi_idx=()
for i in "${!DIRS[@]}"; do
  build_idx+=("$i")
  case "${KIND[$i]}" in
    nompi) nompi_idx+=("$i") ;;
    mpi)   mpi_idx+=("$i") ;;
  esac
done

RUN_FN=build_one
run_pool build "${build_idx[@]}"

RUN_FN=run_one
if [ "${#nompi_idx[@]}" -gt 0 ]; then
  run_pool run "${nompi_idx[@]}"
fi
# One MPI run at a time: concurrent ORTE sessions can deadlock in
# MPI_Comm_spawn, and the serial cost is small next to the parallel builds.
for i in "${mpi_idx[@]}"; do
  run_one "$i" >"$WORK/$i.run.out" 2>&1
done

pass=0; fail=0; skip=0
FAILED=()
for i in "${!DIRS[@]}"; do
  d="${DIRS[$i]}"
  cat "$WORK/$i.build.out" 2>/dev/null
  cat "$WORK/$i.run.out" 2>/dev/null
  bst="$(cat "$WORK/$i.build.status" 2>/dev/null || true)"
  rst="$(cat "$WORK/$i.run.status" 2>/dev/null || true)"
  case "$bst" in
    SKIP) skip=$((skip+1)) ;;
    FAIL:*) fail=$((fail+1)); FAILED+=("$d:${bst#FAIL:}") ;;
    OK)
      case "$rst" in
        PASS) pass=$((pass+1)) ;;
        FAIL:*) fail=$((fail+1)); FAILED+=("$d:${rst#FAIL:}") ;;
        *) fail=$((fail+1)); FAILED+=("$d:no-status") ;;
      esac ;;
    *) fail=$((fail+1)); FAILED+=("$d:no-status") ;;
  esac
done

echo
echo "-----------------------------------------"
echo "PASS: $pass   FAIL: $fail   SKIP: $skip"
if [ "$fail" -ne 0 ]; then
  printf '  failed: %s\n' "${FAILED[@]}"
  exit 1
fi
