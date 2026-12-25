TARGET = rcb_assign.exe
ROOT := ../../..

FLAGS += -O2
FLAGS += -DFLOAT_TYPE=double
FLAGS += -DThread_Num=1
FLAGS += -DMPI_ENABLED
CXXC := mpic++

MPI_RANKS = 4

include $(ROOT)/make.mk
