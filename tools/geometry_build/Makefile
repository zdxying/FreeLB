# geometry_build: compile a .geo recipe into a .flbgeo geometry file, or inspect
# an existing geometry file.
#
#   make
#   ./geometry_build.exe recipe.geo -o out.flbgeo
#   ./geometry_build.exe --info out.flbgeo

TARGET = geometry_build.exe

ROOT := ../..

FLAGS += -O2 -g
FLAGS += -DFLOAT_TYPE=double

include $(ROOT)/make.mk
