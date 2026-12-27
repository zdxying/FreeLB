/* Minimal OpenMP shim for the Emscripten build.
 *
 * Emscripten 3.1.6 does not ship <omp.h>, while src/head.h includes it
 * unconditionally.  The WASM build compiles without -fopenmp (pragmas are
 * ignored), so these inline stubs only satisfy the declarations and link only
 * if an unused helper is ever instantiated.
 */
#pragma once

inline int omp_get_max_threads() { return 1; }
inline int omp_get_num_threads() { return 1; }
inline int omp_get_thread_num() { return 0; }
inline void omp_set_num_threads(int) {}
