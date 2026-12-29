TARGET = lazy_pop.exe

CXXC := nvcc

ARCH ?= native

FLOAT_TYPE := float
FLAGS += -arch=$(ARCH)
FLAGS += --expt-relaxed-constexpr
FLAGS += -DThread_Num=1

# POP storage: default FP32; FP16=1 exercises LazyRegPop with __half storage
FP16 ?= 0
ifeq ($(FP16),1)
FLAGS += -DFREELB_POP_FP16
endif

include ../../test.mk
