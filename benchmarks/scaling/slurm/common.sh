#!/usr/bin/env bash
# Shared preamble for the cancon Slurm scaling jobs (run_*.sbatch): repo
# discovery, module env, UCX transport and --describe parsing.
#
# Sourced, not executed.  The caller locates this file from its own directory,
# FREELB_DIR, SLURM_SUBMIT_DIR or the current directory.

# flb_find_repo <label>: cd to the repo root, or print an error and return 1.
flb_find_repo() {
  local label=${1:-slurm job}
  local script_dir cand repo
  local cands=("${FREELB_DIR:-}" "${SLURM_SUBMIT_DIR:-}")
  script_dir=$(cd "$(dirname "${BASH_SOURCE[1]}")" 2>/dev/null && pwd || true)
  [ -n "$script_dir" ] && cands+=("$script_dir/../../..")
  cands+=("$PWD")
  repo=
  for cand in "${cands[@]}"; do
    if [ -n "$cand" ] && [ -f "$cand/benchmarks/scaling/3d/Makefile" ]; then
      repo=$(cd "$cand" && pwd)
      break
    fi
  done
  if [ -z "$repo" ]; then
    echo "$label: cannot locate repo root (set FREELB_DIR=/path/to/FreeLB)" >&2
    return 1
  fi
  cd "$repo"
}

# flb_source_env: put the GCC_VER compiler and the OpenMPI module in PATH.
flb_source_env() {
  GCC_VER=${GCC_VER:-13.3.0}
  export GCC_VER
  source benchmarks/scaling/slurm/env.sh
}

# flb_setup_transport: apply TRANSPORT (ib|ucx|rc|tcp) UCX/OpenMPI settings.
flb_setup_transport() {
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
      return 1
      ;;
  esac
}

is_pow2() { [ "$1" -gt 0 ] && [ $(( $1 & ($1 - 1) )) -eq 0 ]; }

# flb_describe_raw <exe>: print the binary's --describe line (empty if absent).
flb_describe_raw() {
  if [ -x "$1" ]; then "$1" --describe 2>/dev/null || true; fi
}

# flb_describe_fields <describe-line>: print "scalar cc".
flb_describe_fields() {
  printf '%s\n' "$1" | sed -n 's/.*scalar=\([0-9]*\).*cc=\([^ ]*\).*/\1 \2/p'
}
