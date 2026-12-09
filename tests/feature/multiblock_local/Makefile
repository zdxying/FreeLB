TARGET = multiblock_local.exe
ROOT := ../../..

# No MPI on purpose: this target covers the single-rank multi-block path.
FLAGS += -O2
FLAGS += -DFLOAT_TYPE=double
FLAGS += -DThread_Num=1

include $(ROOT)/make.mk
