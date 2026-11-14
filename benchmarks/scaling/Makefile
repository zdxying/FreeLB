# strong-scaling driver and the full-loop benchmark it drives
#
#   make          build the full-loop benchmark (3d/) and the hidden_comm engine
#   make sweep    run the default sweep off the full-loop benchmark
#   make clean    remove both engines and the local results

.PHONY: all sweep clean 3d engine

all: 3d

3d:
	$(MAKE) -C 3d

engine:
	$(MAKE) -C ../hidden_comm

sweep: all
	./scaling.sh 3d

clean:
	$(MAKE) -C 3d clean
	@echo "results/ kept: it holds measurements, not build output"
