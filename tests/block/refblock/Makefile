
TARGET = refblock.exe

# FLAGS += -O3 -march=native
# FLAGS += -O3 -fopenmp
# FLAGS += -O3 -march=native
# FLAGS += -g -DMPI_DEBUG
# FLAGS += -g
# FLAGS += -pg
FLAGS += -DMPI_ENABLED

OUTPUT += vtkoutput

CXXC := mpic++
MPI_RANKS = 2

OPT :=
include ../../test.mk
