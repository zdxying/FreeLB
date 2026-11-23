#!/bin/bash
# Entry point for the SCNet template-submit "command line" field.
#
# Use it as the whole command (the portal allocates nodes/cores separately):
#
#   bash /public/home/hpcuser/FreeLB/benchmarks/scaling/slurm/run_portal.sh
#
# It locates the repository from its own path, so the portal's working
# directory does not have to be the repository root.  The sweep itself is
# run_multinode.sbatch, which refuses to run outside a Slurm allocation.

set -euo pipefail
cd "$(dirname "$0")/../../.."
export FREELB_DIR=$PWD
exec bash benchmarks/scaling/slurm/run_multinode.sbatch
