TARGET = partition_planner.exe

ROOT := ../../..

FLAGS += -O2
FLAGS += -DFLOAT_TYPE=double
FLAGS += -DMPI_ENABLED
CXXC := mpic++

# run_tests.sh reads this line and runs the target with mpirun -np 4.
MPI_RANKS = 4

include $(ROOT)/make.mk
