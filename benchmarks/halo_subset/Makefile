TARGET = halo_subset.exe

ROOT := ../..

FLAGS += -O2
FLAGS += -D_UNROLLFOR
FLAGS += -DFLOAT_TYPE=double
FLAGS += -DThread_Num=1

# The halo exchange under test is the shared-memory one; MPI_ENABLED is what the
# solver builds with, and at one rank it must be a no-op (no DirRecvs).
FLAGS += -DMPI_ENABLED
CXXC := mpic++

include $(ROOT)/make.mk
