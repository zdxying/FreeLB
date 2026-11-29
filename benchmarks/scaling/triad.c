// memory bandwidth baseline for the scaling results
//
//   make triad
//   ./triad.exe [doubles-per-array] [reps]        default 11e6 and 20
//   mpirun -np 8 ./triad.exe                      aggregate ceiling at 8 ranks
//
// Prints the achieved GB/s of a triad (a = b + 2c) at a footprint far larger
// than the last-level cache, so the number is the memory system's ceiling and
// not a cache measurement.  It is the denominator for the solver's implied
// traffic: "the solver reaches 14 GB/s" only means something against the
// achievable ceiling this reports.

#include <stdio.h>
#include <stdlib.h>
#include <time.h>

int main(int argc, char** argv) {
  const size_t n = argc > 1 ? strtoull(argv[1], 0, 10) : 11000000;
  const int reps = argc > 2 ? atoi(argv[2]) : 20;
  double* a = malloc(n * sizeof(double));
  double* b = malloc(n * sizeof(double));
  double* c = malloc(n * sizeof(double));
  if (!a || !b || !c) {
    fprintf(stderr, "allocation failed: %zu doubles per array\n", n);
    return 1;
  }
  for (size_t i = 0; i < n; ++i) {
    a[i] = 1;
    b[i] = 2;
    c[i] = 3;
  }
  double best = 1e30;
  for (int r = 0; r < reps; ++r) {
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    for (size_t i = 0; i < n; ++i) a[i] = b[i] + 2.0 * c[i];
    clock_gettime(CLOCK_MONOTONIC, &t1);
    const double s = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    if (s < best) best = s;
  }
  // two reads and one write per element
  printf("%.2f GB/s per process (%.0f MB per array, %.3f s)\n", 3.0 * 8 * n / best / 1e9,
         n * 8 / 1e6, best);
  free(a);
  free(b);
  free(c);
  return 0;
}
