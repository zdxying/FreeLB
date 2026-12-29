// plain communication benchmark, 3D
//
// Same measurement as the 2D benchmark, on a cube: the three lattice exchanges
// (partial / full / all) and the field exchange, each as a complete step and as
// the exchange on its own, with the communicator/message layout.
//
//   ./plain_comm_bench3d.exe [N] [blocksPerSide] [steps] [path] [mode] [measure] [rcb]
//   mpirun -np 2 ./plain_comm_bench3d.exe 64 4 200
//
// path: plan (default) or legacy (benchmark-local per-communicator exchange).
// mode: every (default), partial, full, all, field.
// measure: both (default), comm, step.
// rcb: 0 (default, cell-count greedy LoadBalancing) or 1 (RCB block assignment).
// The block grid is rank independent; LoadBalancing decides which rank owns
// which block, so the same command works for any -np.

#include "../bench_common.h"

int main(int argc, char** argv) {
  return plaincomm::runBench<3>(argc, argv);
}
