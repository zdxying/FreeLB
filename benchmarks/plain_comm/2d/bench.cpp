// plain communication benchmark, 2D
//
// Measures the three lattice exchanges (partial / full / all) and the field
// exchange, each as a complete step and as the exchange on its own.  For every
// path it also prints the message layout: how many communicators the geometry
// produces and how many MPI messages the coalesced plan posts for them.
//
//   ./plain_comm_bench2d.exe [Ni] [blocksPerSide] [steps] [path] [mode] [measure] [rcb]
//   mpirun -np 2 ./plain_comm_bench2d.exe 120 10 2000
//
// path: plan (default) or legacy (benchmark-local per-communicator exchange).
// mode: every (default), partial, full, all, field.
// measure: both (default), comm, step.
// rcb: 0 (default, cell-count greedy LoadBalancing) or 1 (RCB block assignment).
// The block grid is fixed (CreateBlocks is rank independent); LoadBalancing
// decides which rank owns which block, so the same command works for any -np.
// With one rank there is no MPI traffic at all, which makes a useful baseline.

#include "../bench_common.h"

int main(int argc, char** argv) {
  return plaincomm::runBench<2>(argc, argv);
}
