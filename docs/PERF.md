# Performance measurements: one-node scaling

Status: current, single node only | Updated: 2026-11-14 | Target: measured answers to "how does this solver scale, and where does the time go"
Exit condition: a multi-node run, a change to the block-to-rank assignment, a change to the hidden-communication step, or a change to the full loop makes one of the tables below wrong.

> Measurements only. One table is one session; points inside a table are comparable, the same
> point across sessions is not (see §0). The committed `benchmarks/scaling/results/*.csv` are
> the rows below.

## 0. Engines and method

| engine | path | step measured | build | use it for |
| --- | --- | --- | --- | --- |
| **hidden** | `benchmarks/hidden_comm/3d` | `Stream` + `ApplyCellDynamicsWithHiddenComm` | `-O2` | exchange cost and its phase split |
| **full** | `benchmarks/scaling/3d` | `ApplyCellDynamics` + `Stream` + `NormalFullCommunicate` | `-O3 -march=native` | the solver's scaling curve |

The full loop applies boundaries inside the collision, through the bounce-back tasks of the
task selector, exactly as `examples/cavity3d` does (its `BM.Apply()` call is commented out);
no separate boundary manager runs. Its build matches the examples, so its absolute MLUPS are
about 2x the microbenchmark's: the engines are not interchangeable.

The full loop is correct under MPI: its `[checksum]` line (block 0, rank 0) is identical
between np=1, np=2 and np=4 on 64^3.

Throughput is **not** read from a benchmark's own `MLUPS=` line: that denominator is rank 0's
allocated block storage including halo. The driver recomputes

```
total throughput = (Base CellNum) * steps / best_wall   (owned cells, whole job)
efficiency       = throughput(np) / (np * throughput(1))
```

from the rank-0 `Base CellNum` line and the wall time.

Machine (all tables):

- Intel i7-11800H, 8 cores / 16 hardware threads, 1 NUMA node, 19 GB, 24 MiB L3
- WSL2, kernel 6.18.54.1-microsoft-standard-WSL2, OpenMPI 4.1.2
- hidden: `mpic++ -O2 -DFLOAT_TYPE=double -DThread_Num=1 -DMPI_ENABLED -D_HIDDEN_PROFILE`
- full: `mpic++ -O3 -march=native -fopenmp -DFLOAT_TYPE=double -DMPI_ENABLED` (`FLOAT_TYPE` is a
  Makefile knob, §3.4)

**Noise.** Repeating a sweep in a later session moved single points by up to 20% (hidden RCB at
np=8: 25.38, then 30.27). Efficiency inside a table is safe because np=1 and the other points
are measured back to back; a gap smaller than ~20% between two tables or two commits is not a
result.

## 1. Hidden microbenchmark: where the exchange cost comes from

Domain 128^3, 50 timed steps, best of 2:

```
cd benchmarks/scaling
ENGINE=hidden N=128 B=4 STEPS=50 RANKS="1 2 4 8" REPS=2 OUT=results/hidden_edge32.csv ./scaling.sh 3d
ENGINE=hidden N=128 B=2 STEPS=50 RANKS="1 2 4 8" REPS=2 OUT=results/hidden_edge64.csv ./scaling.sh 3d
```

| ranks | MLUPS e64 | eff | comm % | MLUPS e32 | eff | comm % |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 9.08 | 100% | 7.1* | 7.37 | 100% | 14.7* |
| 2 | 15.97 | 88.0% | 12.3 | 11.93 | 80.9% | 23.9 |
| 4 | 22.08 | 60.8% | 22.1 | 16.61 | 56.3% | 35.4 |
| 8 | 30.68 | 42.3% | 29.0 | 18.72 | 31.7% | 49.6 |

e64 = 8 blocks of edge 64, e32 = 64 blocks of edge 32. \* at one rank "comm" is only the
same-rank halo copy, which is local work.

The block edge matters more than the rank count (edge 64 is 1.64x edge 32 at 8 ranks), and the
comm share roughly doubles from 4 to 8 ranks. The layout says why:

```
[layout] at np=8, edge 32: local blocks=8  communicators/step=80  cells/comm=273.0
[layout] comm size histogram (cells x count): 1x18 32x42 1024x20
[layout] coalesced messages/step=3  cells/message=7280.7
```

Coalescing works — 80 communicators become 3 messages, one per peer — and the volume is small
(21,842 cells, 8.3% of the owned cells). The fragmentation is not: 18 of the 80 communicators
carry a single cell, 42 carry 32 cells, only 20 carry a full 1024-cell face. The cost is
per-communicator work and latency (pack, unpack, wait), not bytes, which is why a larger block
amortises it and more ranks do not.

`LoadBalancing` explains the fragmentation: greedy longest-processing-time over block sizes
(`BlockGeometryHelper3D<T>::LoadBalancing`), which with equal blocks degenerates to round-robin
over block id. `AABB::divide` emits blocks with x varying fastest
(`basic_geometry.hh:220-248`), so consecutive ids are neighbours in x and each rank receives a
scattered set of blocks. Load is balanced; locality is not considered.

## 2. Full loop: the solver's scaling

Domain 128^3, 50 timed steps, best of 2, boundaries inside the collision:

```
N=128 B=4 STEPS=50 RANKS="1 2 4 8" REPS=2 OUT=results/full_edge32.csv ./scaling.sh 3d
N=128 B=2 STEPS=50 RANKS="1 2 4 8" REPS=2 OUT=results/full_edge64.csv ./scaling.sh 3d
DECOMP=rcb N=128 B=2 STEPS=50 RANKS="1 2 4 8" REPS=2 OUT=results/full_rcb.csv ./scaling.sh 3d
```

**Fixed block grid**

| ranks | MLUPS e64 | eff | comm % | MLUPS e32 | eff | comm % |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 20.87 | 100% | 14.9* | 16.29 | 100% | 28.9* |
| 2 | 34.92 | 83.7% | 25.1 | 23.24 | 71.3% | 44.8 |
| 4 | 40.49 | 48.5% | 35.3 | 25.77 | 39.5% | 57.7 |
| 8 | 41.15 | 24.6% | 37.1 | 26.18 | 20.1% | 58.3 |

**RCB, one compact block per rank**

| ranks | MLUPS | efficiency | comm % | collide % |
| --- | --- | --- | --- | --- |
| 1 | 25.77 | 100% | 0.0 | 100.0 |
| 2 | 44.10 | 85.5% | 6.5 | 93.5 |
| 4 | **52.65** | 51.1% | 18.6 | 81.4 |
| 8 | 40.82 | 19.8% | 36.3 | 63.7 |

\* at one rank "comm" is the same-rank halo copy across blocks; with 64 blocks that is 20% extra
cells and it costs 28.9% of the step, which is why edge 32 starts so much lower.

`RCBOptimization(ProcNum)` splits recursively at the median cell count along the longest axis;
`ProcNum` must be a power of two. Two preconditions are easy to miss: the helper's flag field
must describe the domain first (`getFlagField().Init(geo, ...)`; an uninitialised field is all
void, `total` is 0 and `cobisect` emits zero-length edges), and `LoadBalancing(n)` still has to
run afterwards.

1. **The peak is 52.65 MLUPS at 4 ranks with RCB**, against 41.15 (edge 64) and 26.18 (edge 32)
   for the fixed grid. Going to 8 ranks costs about 22%, and that drop reproduced in two
   sessions.
2. **At equal owned cells per rank RCB wins at every count**: 25.77 vs 20.87 (+23%),
   44.10 vs 34.92 (+26%), 52.65 vs 40.49 (+30%). The hidden engine showed the same ordering
   (+17/+21/+27%), so this is a decomposition effect, not a full-loop artefact.
3. **np=8 RCB and np=8 edge 64 are the same geometry** (eight 64^3 blocks, one per rank) and
   land within 1% (40.82 vs 41.15) — the expected control.
4. **The loss from 4 to 8 ranks is per-cell cost, not only comm.** At np=4 RCB a rank does
   524,288 owned cells in 39.8 ms/step (76 ns/cell); at np=8, 262,144 cells in 51.4 ms/step
   (196 ns/cell). The comm share rises 18.6% -> 36.3%, which covers part of it; §3 measures the
   rest.

## 3. Counters: what the memory system is doing

Per-rank hardware counters, RCB, 128^3, 100 steps; the MLUPS column is that run's, so it differs
from §2's 50-step table by up to 9%. This host exposes only the generic PMU events —
`l1d_pend_miss.*`, `llc-*` and the uncore IMC counters do not exist here, so **L1 fill-buffer
occupancy (the direct MLP measure) cannot be read**; the bandwidth probe in §3.2 is the
substitute.

```
mpirun -np N perf stat -e cycles,instructions,cache-references,cache-misses \
  ./3d/scaling_bench3d.exe 128 2 100 rcb 1 full
```

| ranks | cycles/rank | instr/rank | IPC | cache-miss rate | misses per owned cell | instr per owned cell | MLUPS |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 1.20e11 | 4.28e11 | 3.57 | 29.0% | 2.14 | 2040 | 26.99 |
| 2 | 6.49e10 | 2.20e11 | 3.39 | 30.3% | 2.43 | 2096 | 49.07 |
| 4 | 5.25e10 | 1.20e11 | 2.29 | 46.1% | 4.19 | 2289 | 55.15 |
| 8 | 6.71e10 | 7.98e10 | 1.19 | 68.1% | 8.85 | 3043 | 42.61 |

Rank 0's counters; the other ranks agree with them within 3%.

Three facts are measured here rather than inferred:

- **IPC falls by 3x** (3.57 -> 1.19) while the work per cell is unchanged: the core spends the
  cycles stalled on memory.
- **Misses per owned cell rise 4.2x** even though each rank's working set *shrinks*. The 24 MiB
  L3 is shared, so per-rank reuse collapses as ranks are added.
- **At np=8 a rank burns more cycles than at np=4** (6.72e10 vs 5.25e10) for half the work,
  which is the throughput drop of §2 seen directly.

Instruction count per owned cell rises 51%, and that is the exchange code (pack/unpack), not the
solver.

### 3.2 The bandwidth ceiling

`benchmarks/scaling/triad.c` (`make -C benchmarks/scaling triad`): `a[i] = b[i] + 2c[i]`, 88 MB
per array per process, `-O3 -march=native`, best of 20, run as
`mpirun -np N ./triad.exe 11000000 20`:

| processes | GB/s each | GB/s aggregate |
| --- | --- | --- |
| 1 | 19.74 | 19.74 |
| 2 | 10.91 | 21.82 |
| 4 | 6.60 | 26.40 |
| 8 | 3.24 | **25.92** |

The host tops out at **26-28 GB/s** aggregate (a second run gave 19.17 / 20.00 / 25.20 / 28.16).

### 3.3 The cause, put together

Using the *measured* miss counts (64 B per line) instead of the 336 B/cell traffic model, and
taking 26 GB/s as the ceiling:

| ranks | line traffic per cell | aggregate traffic | share of the ceiling |
| --- | --- | --- | --- |
| 1 | 137 B | 3.7 GB/s | 14% |
| 4 | 268 B | 14.8 GB/s | 57% |
| 8 | 566 B | 24.1 GB/s | **93%** (86% against the 28 GB/s run) |

**The loss is not "the solver is bandwidth-hungry" and not "the fabric is slow".** Adding ranks
destroys per-rank L3 reuse, line traffic per cell quadruples, and at 8 ranks the kernel reaches
86-93% of what this memory system can deliver — with IPC at 1.19, i.e. stalled, not saturating
cleanly. At one rank it uses 14% of the same ceiling, so there is no intrinsic bandwidth wall.

The levers that follow are traffic and reuse — narrower storage (FP16/FP32 for POP), splitting
the 19-population array so a line is not evicted between uses, and locality-aware placement —
not more ranks, and not more OpenMP threads (§4).

### 3.4 The traffic lever, tested in float

`benchmarks/scaling/3d` takes `FLOAT_TYPE` (`make clean` first; flags are not tracked). Same
session, RCB, 128^3, 50 steps for the sweep and 100 for the counters:

| ranks | MLUPS f64 | MLUPS f32 | gain | IPC f64 | IPC f32 | miss/cell f64 | miss/cell f32 | instr/cell f64 | instr/cell f32 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 26.57 | 29.55 | +11% | 3.57 | 3.75 | 2.14 | 1.09 | 2040 | 1950 |
| 4 | 56.23 | 90.95 | +62% | 2.29 | 3.15 | 4.19 | 1.45 | 2289 | 2193 |
| 8 | 42.39 | 66.71 | +57% | 1.19 | 1.80 | 8.85 | 5.52 | 3043 | 2917 |

- **Instruction count per cell is unchanged (-4%)**, so this is not a vectorisation effect: the
  gain comes from the bytes and the misses those bytes cause.
- **The gain scales with where §3.3 put the ceiling**: +11% at one rank (14% of it), +62% at four
  (57%), +57% at eight (93%).
- **Line traffic tracks the miss rate**: 70 / 93 / 354 B per cell, i.e. 8% / 33% / 91% of the same
  26 GB/s ceiling. Halving the stored bytes does not halve the line traffic, because the L3 miss
  rate per cell only falls from 8.85 to 5.52 at eight ranks.
- **f32 is correct under MPI**: the fixed-grid checksum matches at np=1, 2 and 4.

So the prediction was right in direction and too optimistic in size: float moves the peak from
56 to 91 MLUPS at four ranks, but at eight ranks it is still at 91% of the ceiling. The next
levers are FP16 storage (2 B per population) or splitting the population array so a line is used
completely before eviction — not more ranks, and not more OpenMP threads (§4).

### 3.5 Controls that rule out the machine

- **Pure compute scales.** SHA-256 over a 1 MB buffer: 2034 MB/s alone, 1886-1971 MB/s on each
  of 8 concurrent processes, i.e. 93% of the single-process rate.
- **A problem that fits in L3 still scales badly.** 32^3, 8 blocks, ~16 MB: 4.45x on 8 ranks
  (55.7%). 64^3, ~88 MB: 3.12x (39.0%).

## 4. The OpenMP axis on one node

Total hardware threads are fixed at 16, so the question is how to spend them. Measured on the
hidden engine at 128^3, 8 blocks, builds without `_HIDDEN_PROFILE`:

| configuration | total threads | MLUPS | vs np=8 x T=1 |
| --- | --- | --- | --- |
| np=8, T=1 | 8 | 24.92 | 100% |
| np=8, T=2 | 16 (oversubscribed) | 25.79 | 103% |
| np=4, T=2 | 8 | 23.10 | 93% |
| np=2, T=4 | 8 | 20.55 | 83% |
| np=1, T=8 | 8 | 27.23 | 109% |

One rank, threads over blocks: 9.03 / 15.75 / 21.63 / 27.23 MLUPS at T=1/2/4/8, i.e. 3.02x on
8 threads; `OMP_PLACES=cores OMP_PROC_BIND=close` changes nothing (27.28 vs 27.23).

**Adding OpenMP threads inside MPI ranks buys nothing on this host.** MPI at 8 ranks and OpenMP
at 8 threads reach the same ceiling, trading ranks for threads is worse, and the wait for sends
cannot be recovered by a `#pragma`: the wait is a blocking MPI call and `MpiManager::init()`
requests `MPI_THREAD_FUNNELED`, so there is no progress thread. More blocks per rank is the
lever, not threads.

## 5. A measurement trap

`BlockLatticeManager::ApplyCellDynamicsWithHiddenComm` guards the interior collision with

```cpp
#if defined(_OPENMP) && !defined(_HIDDEN_PROFILE) && !defined(SingleBlock_OMP)
```

so a build with `_HIDDEN_PROFILE` — the build that produces the phase split in §1 — **runs the
interior collision serially**. An A/B test of OpenMP against a profiled build is invalid: the
first attempt showed 8 threads giving 1.01x, entirely because the largest phase was not
threaded. The full-loop engine always reports phases and never defines `_HIDDEN_PROFILE`.

## 6. What these numbers do not show

- **No multi-node run.** One host, one MPI world over shared memory. Fabric scaling, weak
  scaling and interconnect cost are unmeasured.
- **No GPU.** The CUDA path is single-block and is not part of this comparison.
- **No direct MLP counter.** This host exposes only the generic PMU events, so L1 fill-buffer
  occupancy cannot be read; §3 bounds the memory path with a bandwidth probe instead.
- **`cache-misses` is the generic event.** It maps to the host's last-level cache, and its
  definition is not documented for this CPU; the misses-per-cell figures are used as a ratio
  between rank counts, not as absolute traffic.
- **WSL2.** Hyper-V virtualises the memory path; bare-metal efficiency is expected to be higher
  and is not measured here.
- **The full loop is not the README's benchmark.** Ranks and a block grid differ from the
  single-block 100^3 table there; the two are not comparable.

## 7. Reproduce

```bash
make -C benchmarks/scaling/3d             # full-loop engine
make -C benchmarks/hidden_comm            # microbenchmark engine
cd benchmarks/scaling
N=128 B=2 STEPS=50 RANKS="1 2 4 8" REPS=2 ./scaling.sh 3d
DECOMP=rcb N=128 B=2 STEPS=50 RANKS="1 2 4 8" REPS=2 ./scaling.sh 3d
ENGINE=hidden N=128 B=4 STEPS=50 RANKS="1 2 4 8" REPS=2 ./scaling.sh 3d
```

The driver writes `results/*.csv`, one row per rank count: ranks, blocks, edge, owned cells per
rank, best wall time, aggregate MLUPS, efficiency, and the phase split. It measures np=1 as the
efficiency baseline even when it is not listed. `DECOMP`, `ENGINE`, `THREADS` and `SCHEDULE` are
the knobs.

## 8. Next measurements

1. **FP16 POP storage on the CPU path, or splitting the population array.** §3.4: float bought
   +57% but left np=8 at 91% of the ceiling, because the L3 miss rate per cell only fell 1.6x.
   Splitting the array (or storing 2 B per population) attacks the line traffic directly; the
   same counter set measures whether it worked.
2. A `hidden`-vs-`full` schedule comparison at fixed geometry: the full loop pays 28.9% at 64
   blocks even on one rank, so the same-rank halo copy is worth attacking.
3. OpenMP over the pack/unpack groups with several blocks per rank, now that §5 is known.
4. np=16 (SMT) to locate the knee, and a bare-metal repeat to quantify the WSL2 share.
5. Multi-node strong and weak scaling, the only way to measure the comm plan's design intent
   (one message per peer) rather than its shared-memory path.
