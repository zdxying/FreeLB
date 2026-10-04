all: lib tools

lib:
	cd src/xcore/ && make

# build the csegen source-to-source generator (needed by examples built
# with -D_UNROLLFOR; see make.mk)
tools:
	cd tools/cse/ && make

libclean:
	cd src/xcore/ && rm -rf build

tools-clean:
	cd tools/cse/ && make clean

.PHONY: all lib tools libclean tools-clean
