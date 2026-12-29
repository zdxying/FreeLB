# tests/test.mk -- defaults shared by the test Makefiles.
#
# Include at the end of a tests/<category>/<name>/Makefile after TARGET and any
# overrides (FLOAT_TYPE, OPT, MPI flags, OUTPUT).  Each target directory keeps
# its own `TARGET = ...` line, which tests/run_tests.sh parses from that file.

ROOT := $(abspath $(dir $(lastword $(MAKEFILE_LIST)))..)

FLOAT_TYPE ?= double
OPT ?= -O2
FLAGS += $(OPT)
FLAGS += -DFLOAT_TYPE=$(FLOAT_TYPE)

include $(ROOT)/make.mk
