# full-loop scaling benchmark, 3D
#
#   make        build scaling_bench3d.exe
#   make clean  remove it
#
# Flags match the examples (-O3 -march=native), so absolute throughput is not
# comparable with benchmarks/hidden_comm, which builds at -O2.

TARGET = scaling_bench3d.exe
ROOT := ../../..

FLAGS += -O3 -march=native -mtune=native
FLAGS += -fopenmp
FLAGS += -DFLOAT_TYPE=double
FLAGS += -DMPI_ENABLED

CXXC := mpic++

include $(ROOT)/make.mk
