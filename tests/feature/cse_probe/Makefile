TARGET = cse_probe.exe
ROOT := ../../..

FLAGS += -D_UNROLLFOR
FLAGS += -DFLOAT_TYPE=double

# csegen builds the generated .ur.h headers this test includes.
REQUIRES_CSE = 1

ifeq (,$(wildcard $(ROOT)/tools/cse/csegen))
$(error [cse_probe] csegen not built; run: make -C $(ROOT)/tools/cse)
endif

include $(ROOT)/make.mk
