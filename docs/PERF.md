# Performance measurements: one node and the cancon cluster

Status: current | Updated: 2026-12-29 | Target: measured answers to "how does this solver scale, and where does the time go"

Exit condition: a change to the block-to-rank assignment, to the hidden-communication step, to the
commplan exchange, or to the full loop makes one of the tables below wrong.

> One table is one session: points inside a table are comparable, the same point across sessions is
> not (§0). The cluster curves are a separate set and live in `benchmarks/scaling/results/`.

## 0. Method and engines

| engine | path | step measured | build |
| --- | --- | --- | --- |
| **hidden** | `benchmarks/hidden_comm/3d` | `Stream` + `ApplyCellDynamicsWithHiddenComm` | `-O3 -march=native -D_UNROLLFOR` |
| **full** | `benchmarks/scaling/3d` | `ApplyCellDynamics` + `Stream` + `NormalFullCommunicate` | `-O3 -march=native -D_UNROLLFOR` |

Both loops apply boundaries inside the collision, through the bounce-back tasks of the task
selector; no separate boundary manager runs. With the hidden engine at `-O3` and CSE enabled its
absolute MLUPS are within about 10% of the full loop at the same domain (19.0 vs 20.5 at np=1,
e64); the engines still measure different step boundaries and are not interchangeable. It is
correct under MPI: `[checksum]` on block 0 matches at np=1/2/4 on 64^3.

Throughput is recomputed by the driver, never read from a benchmark's own `MLUPS=` line, whose
denominator is rank 0's allocated storage including halo:

```
total throughput = (Base CellNum) * steps / best_wall   (owned cells, whole job)
efficiency       = throughput(np) / (np * throughput(1))
```

Host: Intel i7-11800H, 8 cores / 16 threads, 1 NUMA node, 19 GB, 24 MiB L3, WSL2, OpenMPI 4.1.2.
Flags: `-O3 -march=native -fopenmp -DFLOAT_TYPE=double -DMPI_ENABLED -D_UNROLLFOR`
(`FLOAT_TYPE` is a Makefile knob, §3.4). Host tables re-measured 2026-12-29 with CSE (15-20 s
cooling per `mpirun`; GPU 30 s, 58-61 C), `perf` sections marked. Noise: repeating a sweep in a
later session moved single points by up to 20%; points inside a table are safe because they are
measured back to back, and a gap below ~20% between two tables is not a result.

## 1. Hidden microbenchmark: where the exchange cost comes from

Domain 128^3, 50 timed steps, best of 2:

| ranks | MLUPS e64 | eff | comm % | MLUPS e32 | eff | comm % |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 19.00 | 100% | 13.6* | 15.00 | 100% | 26.9* |
| 2 | 30.85 | 81.2% | 20.1 | 20.78 | 69.3% | 36.9 |
| 4 | 32.91 | 43.3% | 36.1 | 20.95 | 34.9% | 55.5 |
| 8 | 35.00 | 23.0% | 35.1 | 20.81 | 17.3% | 62.0 |

e64 = 8 blocks of edge 64, e32 = 64 blocks of edge 32. \* at one rank "comm" is only the same-rank
halo copy.

The block edge matters more than the rank count (edge 64 is 1.68x edge 32 at 8 ranks). Coalescing
works: at np=8/e32, 80 communicators become 3 messages, one per peer, the halo is 8.3% of the owned
cells, and §2.4 measures the old per-communicator path against the plan. The fragmentation is not —
18 of the 80 carry a single cell, only 20 a full face — so the cost is per-communicator work and
latency, not bytes. The default greedy `LoadBalancing` balances cell counts, not locality:
consecutive block ids are x-neighbours, and each rank receives a scattered set. `LoadBalancing(np,
true)` assigns the existing blocks by RCB (spatial bisection); §2.4 measures both.

## 2. Full loop: the solver's scaling

Domain 128^3, 50 timed steps, best of 2, boundaries inside the collision.

**Fixed block grid**

| ranks | MLUPS e64 | eff | comm % | MLUPS e32 | eff | comm % |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 20.54 | 100% | 13.2* | 15.82 | 100% | 26.2* |
| 2 | 35.27 | 85.9% | 20.9 | 23.52 | 74.3% | 43.9 |
| 4 | 40.69 | 49.5% | 34.6 | 25.46 | 40.2% | 63.4 |
| 8 | 40.51 | 24.7% | 34.2 | 25.02 | 19.8% | 67.3 |

**RCB, one compact block per rank**

| ranks | MLUPS | efficiency | comm % | collide % |
| --- | --- | --- | --- | --- |
| 1 | 24.53 | 100% | 0.0 | 100.0 |
| 2 | 46.40 | 94.6% | 3.4 | 96.6 |
| 4 | **52.24** | 53.2% | 9.5 | 90.5 |
| 8 | 40.47 | 20.6% | 34.9 | 65.1 |

\* at one rank "comm" is the same-rank copy across blocks; with 64 blocks that is 20% extra cells.

1. The peak is **52.24 MLUPS at 4 ranks with RCB**, against 40.51 (e64) and 25.02 (e32); 8 ranks
   costs about 22%.
2. At equal owned cells per rank RCB wins at np=2/4 (+32/+28%) and ties at np=8 (-0.1%).
3. np=8 RCB and np=8 e64 are the same geometry and land within 1% — the expected control.
4. The 4->8 loss is per-cell cost, not only comm: 77 -> 198 ns/cell while comm rises 9.5 -> 34.9%.

`RCBOptimization(ProcNum)` splits at the median along the longest axis and needs a power of two;
the flag field must be initialised first and `LoadBalancing(n)` still runs afterwards.

**Active-cell planner vs RCB and adaptive greedy** (`np=4`, 128^3, 40 timed steps, best of 4
runs on the host above; command in `benchmarks/scaling/scaling.sh`). MLUPS uses fixed owned
non-void cells; metrics are `MeasurePartition` on the helper:

| geometry | active cells | path | blocks | max active | overlap | cut | Cost | MLUPS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| uniform | 2,097,152 | RCB | 4 | 1.00 | 0.0801 | 0.00525 | 1.2927 | 54.0 |
| uniform | 2,097,152 | planner | 4 | 1.00 | 0.0801 | 0.00525 | 1.2927 | 56.5 |
| corner | 262,144 | RCB | 4 | 1.00 | 0.1642 | 0.01058 | 1.3374 | 63.4 |
| corner | 262,144 | planner | 4 | 1.00 | 0.1642 | 0.01058 | 1.3374 | 64.4 |
| corner | 262,144 | adaptive+greedy | 4 | 4.00 | 0.0801 | 0.00000 | 4.2900 | 18.8 |
| slab | 262,144 | RCB | 4 | 1.00 | 0.1964 | 0.01326 | 1.3548 | 65.6 |
| slab | 262,144 | planner | 4 | 1.00 | 0.1642 | 0.00796 | 1.3361 | 81.7 |
| slab | 262,144 | adaptive+greedy | 4 | 2.00 | 0.0801 | 0.00265 | 2.2914 | 28.5 |

`corner` is fluid in `[0,N/2)^3`; `slab` is fluid in `[0,N/2) x [0,N) x [0,N/4)`. RCB is
`RCBOptimization` + greedy `LoadBalancing`; adaptive is `AdaptiveOptimization` + greedy. Planner
matches RCB on uniform/corner and wins ~25% on slab with lower overlap/cut; adaptive+greedy is
2.3-3.4x slower. `Threads=2` raises slab overlap `0.1642 -> 0.1995` and lowers MLUPS; the `shell`
fixture validates the `Overlap` weight and `CrossRankCut` sweeps left tested layouts unchanged.
The offline `benchmarks/partition_planner` corpus (1200 cases) has `over1.05=0`, `cost=1.5708`,
and `exact-small` GuardedCost gap 0.317% (25/30). Run-to-run noise is 15-25%. Keeping x longest
(tie-break plus `CacheAxisWeight=0.03`) moved np=4 uniform planner from ~36 to ~56 MLUPS and the
cavity3d pilot to ~34.0 vs ~34.0 MLUPS parity.

### 2.1 The same-rank halo tax, with no MPI at all

One rank, 128^3, only the block count changes; `comm` is entirely the same-rank copy:

| blocks per side | block edge | MLUPS | comm % |
| --- | --- | --- | --- |
| 1 | 128 | 25.27 | 0.0 |
| 2 | 64 | 21.15 | 12.6 |
| 4 | 32 | 16.49 | 24.9 |
| 8 | 16 | 12.05 | 33.8 |

Splitting the domain costs **52% of the throughput before a single MPI message**, tracking
`(E+2)^3/E^3 - 1 ≈ 6/E` (9.7% at E=64, 20.5% at E=32, 42.4% at E=16). It is zero when a rank
owns one block.

The tax is not removable under the repository's full loop without changing the numerics. The halo
is collided, and the copy moves all `q` populations while the interior reads only the outward
subset. Poisoning the neighbour-supplied receive cells after the exchange reaches the owned
interior (97.8% of block 0's populations at E=64, 95.7% at E=32): `Stream()` is a pointer
rotation, so the halo collision result is read one cell inward before the copy overwrites it.
Skipping that collision changes step 1 under `collide -> Stream -> copy`; with an uncollided halo
the outward subset also differs (step 3). It is bit-identical only under `Stream -> collide ->
copy`, i.e. the hidden schedule. The control (collide-all + partial copy) is bit-identical in 2D
but differs by 1e-17 at step 23 in 3D, matching the partial-exchange defect.

What landed is the hidden step's receive-cell skip (§2.3). Run-based copies were measured neutral
(comm 15.1 -> 16.5 at 8 blocks; the tax is volume, not copy technique); halo aliasing is rejected
because the mapping must be rebuilt per step and the CUDA mirror assumes one contiguous array per
block. The remaining lever on the full loop is fewer blocks per rank — decomposition, not a halo
optimisation.

### 2.2 The hidden-communication schedule

With both engines at `-O3` in one 4-node allocation (N=512, RCB, 32/64/128 ranks), hidden is
**0.5-1.9% faster** at every count (`benchmarks/scaling/results/cancon_2026-11_gcc13.3/`). At 128
ranks its comm share is 19.9% against 21.4%, split into send 4.8, waitall 10.3 and set 4.8: the
exchange is overlapped with the collision, not removed. An earlier 13-21% deficit was a build-flag
artifact (the hidden engine at `-O2`), not a schedule result. `CommMode::Partial` is experimental
and still carries the partial-exchange defect; the default `Full` does not.

### 2.3 The hidden/Full step skips the receive-cell collision

Under the default `CommMode::Full` the copy and unpack rewrite every population of a
neighbour-supplied ghost cell before the next `Stream`, so colliding those cells is dead work. The
hidden step traverses owned cells directly (owned edge, then owned interior on single-level
blocks); refined blocks also collide unrefreshed ghosts and `Partial` keeps the full remaining set
including ghosts.

Hidden engine, 128^3, 50 steps, base and new interleaved in one session, best of 3: +2.6% at np=1
edge 64, **+10.1%** at np=1 edge 32, +6.0% and +5.2% at np=8. The full-loop engine with
`SCHEDULE=hidden` gains +2.7/+8.6/+4.4% at np=1/e64, np=1/e32 and np=4/e32. The `[checksum]` is
bit-identical across np=1/2/4/8. It does not remove the tax in §2.1. These numbers predate the
owned-cell traversal; a 100^3 / 8-block A/B across that switch moved hidden by ~1%, inside noise.

### 2.4 Coalescing: commplan vs the per-communicator exchange

`benchmarks/plain_comm` compares `NormalFullCommunicate()` against `legacy_comm.h`, a
reconstruction of the pre-plan exchange: per-communicator `Isend`/`Irecv`, fresh buffers and
requests each step, local copy then a barrier, `Waitall` on sends before receive waits. Both
paths share the fixed block grid and local-copy loop. `compare.sh` runs 4 ABBA-interleaved
rounds of independent `mpirun` jobs per case (2 s rest) and checks that all checksums of a
case are bit-identical. Values are medians of the 4 processes (each min of 3 reps after
warmup); each rep times a batch of `steps` calls by world-max rank time (`MPI_Allreduce` after
`t1`). MLUPS uses global owned base cells (§0). Host: i7-11800H (8 cores, WSL2), OpenMPI 4.1.2,
`-O2 -DFLOAT_TYPE=double -DMPI_ENABLED -DThread_Num=1 -D_UNROLLFOR`, 2026-12-29, 8 s rest
between runs. `l/p` below is legacy/plan;
`comms`/`msgs`/`cells` are per-rank maxima; `comm` is exchange-only us/step and `step` is
`Stream` + `ApplyCellDynamics` + `NormalFullCommunicate`.

| grid | np | assignment | comms/msgs | cells | comm us l/p | comm ratio | MLUPS l/p | step ratio |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2D 120^2, 10x10 blocks | 2 | greedy | 226/1 | 1227 | 41.0 / 154.1 | 3.76x | 69.84 / 44.82 | 1.558x |
| 2D 120^2, 10x10 blocks | 4 | greedy | 148/3 | 960 | 39.1 / 90.0 | 2.30x | 125.81 / 80.37 | 1.565x |
| 2D 120^2, 10x10 blocks | 8 | greedy | 87/7 | 560 | 29.4 / 67.8 | 2.31x | 145.21 / 105.23 | 1.380x |
| 2D 240^2, 20x20 blocks | 8 | greedy | 368/7 | 2472 | 138.2 / 399.7 | 2.89x | 142.51 / 84.54 | 1.686x |
| 3D 32^3, 4x4x4 blocks | 8 | greedy | 130/5 | 2356 | 247.9 / 437.9 | 1.77x | 51.02 / 41.22 | 1.238x |
| 3D 64^3, 2x2x2 blocks | 8 | greedy | 7/7 | 3169 | 1602.3 / 1976.2 | 1.23x | 41.38 / 38.20 | 1.084x |
| 3D 64^3, 4x4x4 blocks | 8 | greedy | 130/5 | 8260 | 8875.7 / 8406.5 | 0.95x | 18.85 / 18.92 | 0.997x |
| 2D 120^2, 10x10 blocks | 2 | RCB | 28/1 | 138 | 34.0 / 32.9 | 0.97x | 75.36 / 75.44 | 0.998x |
| 2D 120^2, 10x10 blocks | 4 | RCB | 27/3 | 137 | 32.5 / 30.2 | 0.93x | 140.50 / 128.45 | 1.097x |
| 2D 120^2, 10x10 blocks | 8 | RCB | 36/5 | 190 | 23.3 / 34.3 | 1.47x | 160.46 / 138.38 | 1.159x |
| 2D 240^2, 20x20 blocks | 8 | RCB | 71/5 | 346 | 89.8 / 109.5 | 1.22x | 164.75 / 154.57 | 1.066x |
| 3D 32^3, 4x4x4 blocks | 8 | RCB | 61/7 | 1027 | 182.6 / 269.2 | 1.47x | 58.52 / 51.83 | 1.130x |
| 3D 64^3, 2x2x2 blocks | 8 | RCB | 7/7 | 3169 | 1620.2 / 2051.8 | 1.27x | 41.78 / 38.73 | 1.079x |
| 3D 64^3, 4x4x4 blocks | 8 | RCB | 61/7 | 3571 | 6856.1 / 7153.9 | 1.04x | 22.12 / 21.46 | 1.031x |

CSVs: `benchmarks/plain_comm/results/comm_plan_compare.csv` (greedy, first 7 rows) and
`comm_plan_rcb_compare.csv` in the same directory (RCB, last 7 rows). Median full step favours
commplan on 13 rows (1.031-1.686x) and ties on RCB 120^2 np=2 (0.998x). Exchange-only ratios do
not predict step ratios: comm-only loses on RCB 120^2 np=2 (0.97x, one ~9.9 KB peer message above
this host's 4096 B `btl_vader_eager_limit` vs 28 ~350 B legacy links) and greedy 64^3 4x4x4
(0.95x), yet those steps tie. The `comms == msgs` control (64^3 2x2x2, 7 == 7) still shows
1.23x/1.27x comm speedup, so persistent buffers/requests, overlap and barrier removal — not
coalescing alone — supply much of `comm_us`. Coalescing helps most under greedy, which scatters
links into tiny fragments (226 links / 1227 remote cells vs RCB's 28 / 138 at 120^2 np=2). RCB
plan MLUPS is higher on 6/7 rows across the two CSVs (+3.1% to +16.0%), within §0's cross-table
caution; RCB assignment remains opt-in and does not reduce §2.1's same-rank halo tax.

`plan_runner.h`'s scheduling and `LocalOrder` (local-block pack/unpack order, wire offsets
unchanged) were separately A/B-tested against `dev` `plan_runner.h` (72 MPI jobs, 6 permutation
orders, 32^3/64^3 full step on greedy and RCB, bit-identical checksums): they cut 64^3 median
step time by 5.7% on greedy (6/6 paired blocks) and 3.8% on RCB (32^3 within noise; `LocalOrder`
helped 32^3 greedy ~5.6%, within ±1% elsewhere) and are kept. RCB assignment itself is checked
by `tests/block/rcb_assign`.

## 3. Counters: what the memory system is doing

### 3.1 Cycles, misses and IPC

Per-rank hardware counters, RCB, 128^3, `steps=100`. The benchmark executes `10 + 3*steps` steps
(ten warm-up plus three timed repetitions), so per-cell figures divide by 310 x cells — dividing by
`steps` inflates them 3.1x and flips the conclusion.

This host exposes only generic PMU events, and `cache-misses` was measured to count last-level
**demand** misses (1.2% at 7.2 MB, 76.8% at 264 MB), so misses x 64 B is a lower bound on DRAM
traffic. `perf` was unavailable on the 2026-12-29 retest, so the counters below and the old
identical-instruction-count claim predate the CSE host fix (MLUPS is superseded by §2's RCB table).

| ranks | instr/cell | cycles/cell | LLC demand misses/cell | implied traffic | MLUPS | IPC |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 658 | 184 | 0.69 | 44 B | 26.99 | 3.57 |
| 2 | 676 | 200 | 0.78 | 50 B | 49.07 | 3.39 |
| 4 | 738 | 323 | 1.35 | 86 B | 55.15 | 2.29 |
| 8 | 981 | 826 | 2.85 | 183 B | 42.61 | 1.19 |

Rank 0's counters; the other ranks agree within 3%.

- **Cost per cell rises 4.5x** (184 -> 826 cycles) while instructions rise 49%: the extra cycles are
  stalls, not work (IPC 3.57 -> 1.19).
- **L1 misses sit on the compulsory floor at one rank**: 2.74 against 19/8 = 2.375, so there is no
  capacity miss to remove there (4.17 at eight ranks).
- **Why the demand-miss count rises 4.1x is not established**: the exchange touches about 8% of the
  cells, and block geometry does not correlate with it.
- The accessor path is far from the 19-population ideal (205 loads and 25 stores per cell).

### 3.2 The bandwidth ceiling

`benchmarks/scaling/triad.c`, `a[i] = b[i] + 2c[i]`, 88 MB per array per process, best of 20:

| processes | 1 | 2 | 4 | 8 |
| --- | --- | --- | --- | --- |
| GB/s aggregate | 19.74 | 21.82 | 26.40 | 25.92 |

The host tops out at **26-28 GB/s** aggregate.

### 3.3 The kernel is latency-bound, not bandwidth-bound

At eight ranks the implied traffic is 183 B/cell, 7.8 GB/s, **28-30% of the ceiling**: the cores are
waiting, not queuing. The traffic is a lower bound (demand misses only), which makes the conclusion
safer. Each rank's misses get more expensive as ranks are added even though aggregate traffic stays
far from the peak.

### 3.4 The traffic lever, tested in float

`benchmarks/scaling/3d` takes `FLOAT_TYPE` (`make clean` first; flags are not tracked). Same
session (2026-12-29, CSE), RCB, 128^3: float MLUPS are new; IPC/miss columns and
`full_rcb_f32.csv` predate the CSE host fix and need `perf`:

| ranks | MLUPS f64 | MLUPS f32 | gain | IPC f64 | IPC f32 | LLC miss/cell f64 | LLC miss/cell f32 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 24.53 | 24.33 | -1% | 3.57 | 3.75 | 0.69 | 0.35 |
| 4 | 52.24 | 68.55 | +31% | 2.29 | 3.15 | 1.35 | 0.47 |
| 8 | 40.47 | 70.41 | +74% | 1.19 | 1.80 | 2.85 | 1.78 |

- Instruction count per cell is unchanged (-4%), so this is not vectorisation.
- The old demand-miss and IPC gain (fresh `perf` still required for the CSE build) tracked the
  miss reduction, not aggregate traffic, which stays about 28% of the ceiling in float.
- f32 is correct under MPI: the checksum matches at np=1/2/4.

On the cluster at 1M cells/rank (N=512, 128 ranks) the switch buys 29.8% with the parallel
efficiency unchanged (88.6% double, 88.1% float). The working set there is about 160 MB per rank, so
that regime is DRAM traffic rather than cache residency: the same lever, a different mechanism
(`benchmarks/scaling/results/cancon_2026-11_gcc13.3/`).

### 3.5 Controls that rule out the machine

SHA-256 over 1 MB keeps 93% of the single-process rate on 8 processes, and a domain that fits in L3
still only reaches 4.45x on 8 ranks (55.7%), against 3.12x (39.0%) for 88 MB.

### 3.6 Why spatial tiling is not the lever

At one rank the kernel uses each line once and completely — 19 populations, 8 cells per 64 B line,
floor 19/8 = **2.375 L1 misses per cell**, measured 2.74 — so a tile has nothing to recover.
Making the whole domain L3-resident (0.69 -> 0.03 LLC demand misses per cell) buys **+14%**, and
part of that is the boundary fraction. A tile would need the whole domain resident while one step
must sweep the whole field, so spatial blocking is rejected on measurement. Temporal blocking is the
only structure that would convert the same traffic into 1/k, with that same ~14% as its ceiling.

## 4. The OpenMP axis on one node

Measured on the hidden engine at 128^3, 8 blocks, builds without `_HIDDEN_PROFILE`, `--bind-to none`:

| configuration | total threads | MLUPS | vs np=8 x T=1 |
| --- | --- | --- | --- |
| np=8, T=1 | 8 | 36.72 | 100% |
| np=8, T=2 | 16 (oversubscribed) | 37.14 | 101.1% |
| np=4, T=2 | 8 | 36.90 | 100.5% |
| np=2, T=4 | 8 | 37.30 | 101.6% |
| np=1, T=8 | 8 | 39.23 | 106.8% |

One rank, threads over blocks: 19.22 / 32.35 / 35.89 / 39.10 MLUPS at T=1/2/4/8 (CSE, 2026-12-29, 20 s cooling). **Adding OpenMP threads inside MPI ranks buys little on
this host**: 8 total threads lands within 7% split as 8x1, 4x2, 2x4 or 1x8, pure OpenMP on top
(39.2 vs 36.7 MLUPS), and oversubscribing np=8 adds nothing. The send wait is a blocking MPI call
under `MPI_THREAD_FUNNELED`, so no `#pragma` can recover it. More blocks per rank is the lever.

### 4.1 Pure builds, 100^3, 8 blocks, 2026-12-29 (CSE)

100^3, 2x2x2 blocks of 50^3, owned cells 1,000,000, double, pure builds, 3 runs 20 s apart; OpenMP rows launched directly.

| schedule | build | ranks x threads | steps | MLUPS (3 runs) | median |
| --- | --- | --- | ---: | --- | ---: |
| full | MPI | 8 x 1 | 275 | 39.43, 39.29, 39.24 | 39.29 |
| full | OpenMP | 1 x 8 | 307 | 43.51, 43.40, 43.53 | 43.51 |
| hidden | MPI | 8 x 1 | 227 | 33.64, 33.88, 33.54 | 33.64 |
| hidden | OpenMP | 1 x 8 | 316 | 35.96, 36.25, 36.22 | 36.22 |

### 4.2 Float vs double, pure builds, 100^3, 8 blocks, 2026-12-29 (CSE)

Second session, same setup as §4.1; double is the §4.1 set, float after a float rebuild; 3 runs 20 s apart.

| schedule | build | MLUPS double | MLUPS float | float/double |
| --- | --- | ---: | ---: | ---: |
| full | MPI | 39.29 | 68.39 | 174% |
| full | OpenMP | 43.51 | 71.68 | 165% |
| hidden | MPI | 33.64 | 51.95 | 154% |
| hidden | OpenMP | 36.22 | 56.86 | 157% |

## 5. Measurement traps

`ApplyCellDynamicsWithHiddenComm` guards its interior collision with
`#if defined(_OPENMP) && !defined(_HIDDEN_PROFILE) && !defined(SingleBlock_OMP)`, so the build that
produces the phase split in §1 runs that collision serially. An OpenMP A/B against a profiled build
is invalid — the first attempt showed 1.01x with 8 threads.

`mpirun` pins np=1/2 ranks to one core's SMT pair (`Cpus_allowed_list: 0-1`), capping OpenMP under
`mpirun -np 1` at two hardware threads (33.9 vs 43.5 MLUPS double, 35.1 vs 71.7 float); launch
OpenMP directly or pass `--bind-to none`.

## 6. What these numbers do not show

Every table above is one host, one MPI world over shared memory, so fabric scaling, weak scaling and
interconnect cost are absent. The cluster curves are a separate set
(`benchmarks/scaling/results/cancon_2026-11_gcc9.3/` at GCC 9.3.0 and
`.../cancon_2026-11_gcc13.3/` at GCC 13.3.0, 1/2/4 nodes on InfiniBand) and are not comparable with
these numbers. Neither set covers 3-node points (RCB accepts only power-of-two ranks) or an
MPI+OpenMP hybrid. Also missing: no GPU (this document covers the CPU/MPI path); no DRAM counter and no L1
fill-buffer counter; WSL2, whose virtualised memory path should cost efficiency against bare metal;
and a full loop that is not the README's single-block 100^3 benchmark.

## 7. Reproduce

`make -C benchmarks/scaling` builds both engines, then
`cd benchmarks/scaling && N=128 B=2 STEPS=50 RANKS="1 2 4 8" ./scaling.sh 3d`. The full-loop scaling
tables are the CSVs under `benchmarks/scaling/results/`, whose headers name their knobs (`DECOMP`,
`ENGINE`, `THREADS`, `SCHEDULE`, `FLOAT_TYPE`); the counter, triad and OpenMP tables are
single-session summaries. The driver measures np=1 as the baseline even when it is not listed.
`cd benchmarks/plain_comm && ./compare.sh` writes `results/comm_plan_compare.csv`; adding
`ASSIGN=rcb OUT=results/comm_plan_rcb_compare.csv` writes the RCB table. Knobs (`MEASURE`,
`REPS`, `SLEEP`, `CASES`, `STEPS_FACTOR`, `EXTRA_FLAGS`) are documented at the top of
`compare.sh`; the script exits non-zero on a checksum mismatch.

## 8. Next measurements

1. **The same-rank halo tax.** The copy/subset route is closed (§2.1); the remaining lever on the
   full loop is fewer blocks per rank — decomposition, not a halo optimisation.
2. **The placements RCB cannot express, and threads versus ranks.** The hidden schedule is settled
   (§2.2). Still open: an MPI+OpenMP A/B on the cluster (16 ranks x 2 threads against 32 x 1), and
   any 3-node point, which RCB cannot represent — a second domain (N=384, B=24) would be its own
   curve.
3. **FP16 CPU POP storage is rejected; the GPU path already has it; splitting the population array
   remains.** §3.4 says float bought +57% by halving the demand-miss rate, and 2 B per population
   attacks the same quantity, but the CPU kernel is latency-bound, the MPI layer only specialises
   float/double sends (`parallel/mpi_manager.hh:99-109`), the checkpoint scalar tag rejects
   unlisted element types (`io/checkpoint_detail.hh` `tagOfScalar()`), and the 1e-6 regression tolerance is far
   below FP16's ~5e-4 rounding. The GPU storage-only FP16 path is separate and measured in
   `FP16_RECORD.md`. On CPU, splitting the 19-population array so a line is used completely before
   eviction is the remaining traffic experiment.
4. **Pack/unpack OpenMP is not the remaining lever.** Thresholds are in `plan_runner.h`
   (`useParallelPlan`); phase timing put pack+unpack at 12-32% of exchange-only time behind
   same-rank copies and receive waits, so the remaining lever is volume and decomposition (§2.1).
