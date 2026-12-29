TARGET = checkpoint_geometry_mpi.exe


FLAGS += -Wall -Wextra -Wno-unused-parameter
FLAGS += -DThread_Num=1
FLAGS += -DMPI_ENABLED
CXXC := mpic++
MPI_RANKS = 2

OUTPUT += ckpt

include ../../test.mk
