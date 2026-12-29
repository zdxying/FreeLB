TARGET = plain_comm_bench2d.exe
ROOT := ../../..

FLAGS += -O2
FLAGS += -D_UNROLLFOR
FLAGS += -DFLOAT_TYPE=double
FLAGS += -DThread_Num=1
FLAGS += -DMPI_ENABLED
FLAGS += $(EXTRA_FLAGS)
CXXC := mpic++

include $(ROOT)/make.mk
