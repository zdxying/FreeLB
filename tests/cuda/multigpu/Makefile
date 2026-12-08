TARGET = multigpu.exe
ROOT := ../../..

CXXC := nvcc

# GPU architecture: ARCH=native (default) targets the local GPU.
ARCH ?= native

# CUDA + MPI: nvcc remains the compiler, mpic++ only supplies the include and
# link flags.  -DMPI_ENABLED is the switch that turns on the MPI code paths.
MPI_CXX ?= mpic++
MPI_COMPILE := $(shell $(MPI_CXX) --showme:compile 2>/dev/null)
MPI_LINK := $(shell $(MPI_CXX) --showme:link 2>/dev/null)

FLAGS += -O2
FLAGS += -DFLOAT_TYPE=float
FLAGS += -DThread_Num=1
FLAGS += -arch=$(ARCH)
FLAGS += --expt-relaxed-constexpr
FLAGS += -DMPI_ENABLED $(MPI_COMPILE)

# per-rank checksums the spawned children write; removed on success, but a
# failing run leaves them behind
OUTPUT += child_p0_*.txt

include $(ROOT)/make.mk

LINKFLAGS += $(MPI_LINK)
