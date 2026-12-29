
TARGET = checkpoint_decomp.exe

FLAGS += -DThread_Num=1

# MPI: a cross-decomposition restore reads files written by other ranks, and
# the test re-runs itself through mpirun.
# Note: CXXC := mpic++ only swaps the compiler; -DMPI_ENABLED is the switch
# that turns on the MPI code paths
# (without it mpi() is a stub, getSize() is always 1, and both ranks write
# rank0.ck).
FLAGS += -DMPI_ENABLED
CXXC := mpic++

# checkpoint and checksum files the test writes to its own directory; the
# per-rank dumps are removed on success, left behind on failure
OUTPUT += ckpt_decomp child_blocks_*.txt ref_blocks.txt

include ../../test.mk
