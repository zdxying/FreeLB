# 3-D loop scaling benchmark (full and hidden schedules in one binary)
#
#   make                         build MPI binary (both schedules)
#   make PROFILE=1               add _HIDDEN_PROFILE phase split (serializes
#                                interior collision under OpenMP)
#   make MPI=0                   pure OpenMP binary without MPI, run directly
#   make FLOAT_TYPE=float        switch precision; run make clean first
#   make clean                   remove binary and objects

TARGET = scaling_bench3d.exe
ROOT := ../../..

FLOAT_TYPE ?= double
PROFILE ?= 0
MPI ?= 1

FLAGS += -O3 -march=native -mtune=native
FLAGS += -D_UNROLLFOR
FLAGS += -fopenmp
FLAGS += -DFLOAT_TYPE=$(FLOAT_TYPE)

ifeq ($(MPI),0)
CXXC := g++
else
CXXC := mpic++
FLAGS += -DMPI_ENABLED
endif

ifeq ($(PROFILE),1)
FLAGS += -D_HIDDEN_PROFILE
endif

include $(ROOT)/make.mk
