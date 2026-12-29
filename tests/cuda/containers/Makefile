TARGET = containers.exe

CXXC := nvcc

# GPU architecture: ARCH=native (default) targets the local GPU.  Override for
# cross-compilation, e.g. make ARCH=sm_89.
# Do not add -rdc=true; nothing in this target needs relocatable device code.
ARCH ?= native

FLOAT_TYPE := float
FLAGS += -arch=$(ARCH)
FLAGS += --expt-relaxed-constexpr

include ../../test.mk
