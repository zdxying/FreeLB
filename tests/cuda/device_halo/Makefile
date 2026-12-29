TARGET = device_halo.exe
ROOT := ../../..

CXXC := nvcc

# GPU architecture: ARCH=native (default) targets the local GPU.
ARCH ?= native

FLAGS += -O2
FLAGS += -D_UNROLLFOR
FLAGS += -DFLOAT_TYPE=float
FLAGS += -DThread_Num=1
FLAGS += -arch=$(ARCH)
FLAGS += --expt-relaxed-constexpr

FP16 ?= 0
ifeq ($(FP16),1)
FLAGS += -DFREELB_POP_FP16
endif

include $(ROOT)/make.mk
