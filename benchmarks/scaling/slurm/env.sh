#!/usr/bin/env bash
# cancon (hpccube) toolchain for FreeLB: GCC 9.3.0 + OpenMPI 4.1.5 over UCX/IB.
# The login nodes default to GCC 7.3.1, whose libstdc++ has no <filesystem>,
# so src/utils/directories.h does not compile without this module pair.
#
#   source benchmarks/scaling/slurm/env.sh

module use /public/software/modules
module purge
module load compiler/gcc/9.3.0
module load mpi/openmpi/gcc-9.3.0/4.1.5
