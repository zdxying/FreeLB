TARGET = lazy_pop.exe
ROOT := ../../..

CXXC := nvcc

ARCH ?= native

FLAGS += -O2
FLAGS += -DFLOAT_TYPE=float
FLAGS += -arch=$(ARCH)
FLAGS += --expt-relaxed-constexpr
FLAGS += -DThread_Num=1

# POP storage: default FP32; FP16=1 exercises LazyRegPop with __half storage
FP16 ?= 0
ifeq ($(FP16),1)
FLAGS += -DFREELB_POP_FP16
endif

include $(ROOT)/make.mk
