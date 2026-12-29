TARGET = partition_planner.exe


FLAGS += -DMPI_ENABLED
CXXC := mpic++

# run_tests.sh reads this line and runs the target with mpirun -np 4.
MPI_RANKS = 4

include ../../test.mk
