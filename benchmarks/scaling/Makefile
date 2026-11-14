# strong-scaling driver and the full-loop benchmark it drives
#
#   make          build the full-loop benchmark and the bandwidth baseline
#   make sweep    run the default sweep off the full-loop benchmark
#   make clean    remove the engines (results/ is kept)

.PHONY: all sweep clean 3d triad engine

all: 3d triad

3d:
	$(MAKE) -C 3d

# plain C, not the LBM flags: this measures the memory system, not the solver
triad: triad.exe

triad.exe: triad.c
	$(CC) -O3 -march=native triad.c -o $@

engine:
	$(MAKE) -C ../hidden_comm

sweep: all
	./scaling.sh 3d

clean:
	$(MAKE) -C 3d clean
	rm -f triad.exe
	@echo "results/ kept: it holds measurements, not build output"
