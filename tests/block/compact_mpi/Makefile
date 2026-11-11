TARGET = compact_mpi.exe

ROOT := ../../..

FLAGS += -O2
FLAGS += -DFLOAT_TYPE=double
FLAGS += -DMPI_ENABLED
FLAGS += -D_VOX_ENABLED
CXXC := mpic++
MPI_RANKS = 2

include $(ROOT)/make.mk
