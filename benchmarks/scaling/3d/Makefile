# full-loop scaling benchmark, 3D
#
#   make        build scaling_bench3d.exe
#   make clean  remove it
#
# Flags match the examples and benchmarks/hidden_comm (-O3 -march=native), so
# the two engines' absolute throughput is comparable.

TARGET = scaling_bench3d.exe
ROOT := ../../..

# Precision is a knob so the traffic hypothesis can be tested: float halves the
# population array's bytes per cell.  Compiler flags are not tracked as
# dependencies, so switching needs `make clean` first.
FLOAT_TYPE ?= double

FLAGS += -O3 -march=native -mtune=native
FLAGS += -D_UNROLLFOR
FLAGS += -fopenmp
FLAGS += -DFLOAT_TYPE=$(FLOAT_TYPE)
FLAGS += -DMPI_ENABLED

CXXC := mpic++

include $(ROOT)/make.mk
