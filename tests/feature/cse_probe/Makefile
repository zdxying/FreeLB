TARGET = cse_probe.exe

FLAGS += -D_UNROLLFOR

# csegen builds the generated .ur.h headers this test includes.
REQUIRES_CSE = 1

OPT :=
include ../../test.mk

ifeq (,$(wildcard $(ROOT)/tools/cse/csegen))
$(error [cse_probe] csegen not built; run: make -C $(ROOT)/tools/cse)
endif
