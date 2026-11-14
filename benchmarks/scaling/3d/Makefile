# full-loop scaling benchmark, 3D
#
#   make        build scaling_bench3d.exe
#   make clean  remove it
#
# Flags match the examples (-O3 -march=native), so absolute throughput is not
# comparable with benchmarks/hidden_comm, which builds at -O2.

TARGET = scaling_bench3d.exe
ROOT := ../../..

# Precision is a knob so the traffic hypothesis can be tested: float stores 168
# B/cell instead of 336.  Compiler flags are not tracked as dependencies, so
# switching needs `make clean` first (AGENTS.md §2, build).
FLOAT_TYPE ?= double

FLAGS += -O3 -march=native -mtune=native
FLAGS += -fopenmp
FLAGS += -DFLOAT_TYPE=$(FLOAT_TYPE)
FLAGS += -DMPI_ENABLED

CXXC := mpic++

include $(ROOT)/make.mk
