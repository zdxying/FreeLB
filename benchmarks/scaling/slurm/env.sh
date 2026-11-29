#!/usr/bin/env bash
# cancon (hpccube) toolchain for FreeLB: OpenMPI 4.1.5 + a GCC module.
#
#   source benchmarks/scaling/slurm/env.sh                 # GCC 13.3.0
#   GCC_VER=9.3.0 source benchmarks/scaling/slurm/env.sh   # the 2026-11 runs
#
# The MPI module pulls compiler/gnu/9.3.0 in as its dependency, and that module
# conflicts with compiler/gcc/9.3.0 (same compiler, different module name), so
# 9.3.0 is never loaded explicitly: it is already what the MPI module put in
# PATH.  Loading compiler/gcc/9.3.0 anyway fails part-way through and leaves the
# environment broken, which is why the version is checked at the end.
#
# Newer compilers load on top of the MPI module, after it.  The MPI library
# itself stays the 4.1.5 build made with GCC 9.3.0; this cluster has no GCC
# 12/13 MPI module.  mpicxx is a wrapper that calls whatever g++ is in PATH, so
# only the code compiled here changes.
#
# The login default is GCC 7.3.1, whose libstdc++ has no <filesystem>.

GCC_VER=${GCC_VER:-13.3.0}

module use /public/software/modules
module purge
module load mpi/openmpi/gcc-9.3.0/4.1.5
if [ "$GCC_VER" != "9.3.0" ]; then
  module load "compiler/gcc/${GCC_VER}"
fi

_got=$(g++ -dumpversion 2>/dev/null || echo missing)
if [ "$_got" != "$GCC_VER" ]; then
  echo "env.sh: g++ is ${_got}, wanted ${GCC_VER}" >&2
  unset _got
  return 1
fi
unset _got
