TARGET = partition_planner_bench.exe

ROOT := ../..

FLAGS += -O3 -march=native
FLAGS += -D_UNROLLFOR
FLAGS += -DFLOAT_TYPE=double
FLAGS += -DMPI_ENABLED

CXXC := mpic++

include $(ROOT)/make.mk
