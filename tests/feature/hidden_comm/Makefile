
TARGET = hidden_comm.exe

FLAGS += -DThread_Num=1
FLAGS += -DMPI_ENABLED
CXXC := mpic++
MPI_RANKS = 1

# checksum dumps the parent and spawned children write; removed on success,
# left behind on failure
OUTPUT += hidden_*_1rank.txt plain_*_1rank.txt child_hidden_*.txt

include ../../test.mk
