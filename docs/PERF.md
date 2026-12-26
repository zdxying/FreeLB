# Performance measurements: one node and the cancon cluster

Status: current | Updated: 2026-12-26 | Target: measured answers to "how does this solver scale, and where does the time go"

Exit condition: a change to the block-to-rank assignment, to the hidden-communication step, to the
commplan exchange, or to the full loop makes one of the tables below wrong.

> One table is one session: points inside a table are comparable, the same point across sessions is
> not (§0). The cluster curves are a separate set and live in `benchmarks/scaling/results/`.

## 0. Method and engines

| engine | path | step measured | build |
| --- | --- | --- | --- |
| **hidden** | `benchmarks/hidden_comm/3d` | `Stream` + `ApplyCellDynamicsWithHiddenComm` | `-O3 -march=native` |
| **full** | `benchmarks/scaling/3d` | `ApplyCellDynamics` + `Stream` + `NormalFullCommunicate` | `-O3 -march=native` |

Both loops apply boundaries inside the collision, through the bounce-back tasks of the task
selector; no separate boundary manager runs. The full loop's absolute MLUPS are about 2x the
microbenchmark's, so the engines are not interchangeable. It is correct under MPI: `[checksum]`
on block 0 matches at np=1/2/4 on 64^3.

Throughput is recomputed by the driver, never read from a benchmark's own `MLUPS=` line, whose
denominator is rank 0's allocated storage including halo:

```
total throughput = (Base CellNum) * steps / best_wall   (owned cells, whole job)
efficiency       = throughput(np) / (np * throughput(1))
```

Host: Intel i7-11800H, 8 cores / 16 threads, 1 NUMA node, 19 GB, 24 MiB L3, WSL2, OpenMPI 4.1.2.
Flags: `-O3 -march=native -fopenmp -DFLOAT_TYPE=double -DMPI_ENABLED` (`FLOAT_TYPE` is a Makefile
knob, §3.4). Noise: repeating a sweep in a later session moved single points by up to 20%; points
inside a table are safe because they are measured back to back, and a gap below ~20% between two
tables is not a result.

## 1. Hidden microbenchmark: where the exchange cost comes from

Domain 128^3, 50 timed steps, best of 2:

| ranks | MLUPS e64 | eff | comm % | MLUPS e32 | eff | comm % |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 9.08 | 100% | 7.1* | 7.37 | 100% | 14.7* |
| 2 | 15.97 | 88.0% | 12.3 | 11.93 | 80.9% | 23.9 |
| 4 | 22.08 | 60.8% | 22.1 | 16.61 | 56.3% | 35.4 |
| 8 | 30.68 | 42.3% | 29.0 | 18.72 | 31.7% | 49.6 |

e64 = 8 blocks of edge 64, e32 = 64 blocks of edge 32. \* at one rank "comm" is only the same-rank
halo copy.

The block edge matters more than the rank count (edge 64 is 1.64x edge 32 at 8 ranks). Coalescing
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

\* at one rank "comm" is the same-rank copy across blocks; with 64 blocks that is 20% extra cells.

1. The peak is **52.65 MLUPS at 4 ranks with RCB**, against 41.15 (e64) and 26.18 (e32); 8 ranks
   costs about 22%, reproduced in two sessions.
2. At equal owned cells per rank RCB wins at every count: +23/+26/+30%.
3. np=8 RCB and np=8 e64 are the same geometry and land within 1% — the expected control.
4. The 4->8 loss is per-cell cost, not only comm: 76 -> 196 ns/cell while comm rises 18.6 -> 36.3%.

`RCBOptimization(ProcNum)` splits at the median along the longest axis and needs a power of two;
the flag field must be initialised first and `LoadBalancing(n)` still runs afterwards.

**Active-cell planner vs RCB and adaptive greedy** (`np=4`, 128^3, 40 timed steps, best of 4
separate `mpirun` runs on the host above; `-O3 -march=native -fopenmp -DFLOAT_TYPE=double
-DMPI_ENABLED`; `mpirun -np 4 benchmarks/scaling/3d/scaling_bench3d.exe 128 4 40
<decomp> 1 full none <geom>` with `decomp` in `rcb|planner|adaptive` and `geom` in
`uniform|corner|slab|shell`). MLUPS uses fixed owned non-void cells, not AABB base cells. Metrics are
`MeasurePartition` on the helper (`max active` is per-rank max/mean, `overlap` and `cut` are
ratios, `Cost` is canonical):

| geometry | active cells | path | blocks | max active | overlap | cut | Cost | MLUPS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| uniform | 2,097,152 | RCB | 4 | 1.00 | 0.0801 | 0.00525 | 1.2927 | 49.9 |
| uniform | 2,097,152 | planner | 4 | 1.00 | 0.0801 | 0.00525 | 1.2927 | 50.7 |
| corner | 262,144 | RCB | 4 | 1.00 | 0.1642 | 0.01058 | 1.3374 | 58.7 |
| corner | 262,144 | planner | 4 | 1.00 | 0.1642 | 0.01058 | 1.3374 | 60.0 |
| corner | 262,144 | adaptive+greedy | 4 | 4.00 | 0.0801 | 0.00000 | 4.2900 | 16.6 |
| slab | 262,144 | RCB | 4 | 1.00 | 0.1964 | 0.01326 | 1.3548 | 57.1 |
| slab | 262,144 | planner | 4 | 1.00 | 0.1642 | 0.00796 | 1.3361 | 64.9 |
| slab | 262,144 | adaptive+greedy | 4 | 2.00 | 0.0801 | 0.00265 | 2.2914 | 22.5 |

`corner` is fluid in `[0,N/2)^3`; `slab` is fluid in `[0,N/2) x [0,N) x [0,N/4)`. RCB is
`RCBOptimization` + greedy `LoadBalancing`; the adaptive column is `AdaptiveOptimization` +
greedy. Planner and RCB share the uniform and corner layout; on the non-cubic slab the planner
trims to active boxes and wins ~14% MLUPS with lower overlap and cut. `Threads=2` (planner blocks
per rank) raises overlap `0.1642 -> 0.1995` and lowers slab MLUPS; planner `CrossRankCut` and
`Overlap` weight sweeps in `{0, 0.25, 0.5, 1}` produced identical layouts on uniform, corner and
slab; `shell` is the weight-calibration fixture (off-centre anisotropic cavity in `[0,N/2)^3`).
With `planBlocks=2`, `Overlap=0` raises shell overlap `0.1995 -> 0.2161` and Cost
`1.4216 -> 1.4334`, while `0.25/0.5/1.0` keep the lower-halo layout, so default `0.5` stays on
the plateau. `CrossRankCut` in `{0, 0.25, 0.5, 1}` (also 2, 5, 20) left the tested layouts
unchanged; cross-rank weight calibration still lacks a fixture where cut-face and halo terms
disagree at rank cuts. Run-to-run noise on this host
is 15-25%: treat the slab gap and the adaptive factor (3.5-4x) as the effects, and planner/RCB
parity on uniform/corner as the expected control. Keeping the x extent longest in the planner
tie-break (`64x32x32` instead of `32x32x64`) moved np=4 uniform planner from ~36 to ~50 MLUPS;
the search-only `CacheAxisWeight=0.03` keeps that preference on asymmetric masks (cavity3d pilot
parity ~34.0 vs ~34.0 MLUPS, `docs/PARTITION_PLANNER_PLAN.md`).

### 2.1 The same-rank halo tax, with no MPI at all

One rank, 128^3, only the block count changes; `comm` is entirely the same-rank copy:

| blocks per side | block edge | MLUPS | comm % |
| --- | --- | --- | --- |
| 1 | 128 | 26.56 | 0.0 |
| 2 | 64 | 21.69 | 15.1 |
| 4 | 32 | 16.33 | 29.0 |
| 8 | 16 | 11.79 | 38.0 |

Splitting the domain costs **56% of the throughput before a single MPI message**, tracking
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
`-O2 -DFLOAT_TYPE=double -DMPI_ENABLED -DThread_Num=1`, 2026-12-25. `l/p` below is legacy/plan;
`comms`/`msgs`/`cells` are per-rank maxima; `comm` is exchange-only us/step and `step` is
`Stream` + `ApplyCellDynamics` + `NormalFullCommunicate`.

| grid | np | assignment | comms/msgs | cells | comm us l/p | comm ratio | MLUPS l/p | step ratio |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2D 120^2, 10x10 blocks | 2 | greedy | 226/1 | 1227 | 159.6 / 43.5 | 3.67x | 32.55 / 44.02 | 1.352x |
| 2D 120^2, 10x10 blocks | 4 | greedy | 148/3 | 960 | 81.6 / 28.4 | 2.87x | 58.33 / 80.82 | 1.388x |
| 2D 120^2, 10x10 blocks | 8 | greedy | 87/7 | 560 | 74.7 / 31.7 | 2.35x | 65.59 / 85.22 | 1.299x |
| 2D 240^2, 20x20 blocks | 8 | greedy | 368/7 | 2472 | 604.0 / 190.6 | 3.17x | 51.99 / 81.25 | 1.563x |
| 3D 32^3, 4x4x4 blocks | 8 | greedy | 130/5 | 2356 | 672.6 / 378.9 | 1.78x | 19.79 / 25.44 | 1.286x |
| 3D 64^3, 2x2x2 blocks | 8 | greedy | 7/7 | 3169 | 2968.2 / 2182.7 | 1.36x | 22.07 / 24.91 | 1.129x |
| 3D 64^3, 4x4x4 blocks | 8 | greedy | 130/5 | 8260 | 12242.8 / 12876.3 | 0.95x | 11.52 / 11.70 | 1.016x |
| 2D 120^2, 10x10 blocks | 2 | RCB | 28/1 | 138 | 34.4 / 36.8 | 0.94x | 45.56 / 45.38 | 0.996x |
| 2D 120^2, 10x10 blocks | 4 | RCB | 27/3 | 137 | 22.3 / 20.2 | 1.10x | 74.52 / 85.39 | 1.158x |
| 2D 120^2, 10x10 blocks | 8 | RCB | 36/5 | 190 | 36.4 / 24.4 | 1.50x | 81.78 / 89.31 | 1.092x |
| 2D 240^2, 20x20 blocks | 8 | RCB | 71/5 | 346 | 122.3 / 98.6 | 1.24x | 81.12 / 87.91 | 1.084x |
| 3D 32^3, 4x4x4 blocks | 8 | RCB | 61/7 | 1027 | 420.0 / 264.8 | 1.59x | 24.44 / 27.26 | 1.116x |
| 3D 64^3, 2x2x2 blocks | 8 | RCB | 7/7 | 3169 | 3162.9 / 2380.8 | 1.33x | 22.01 / 23.96 | 1.089x |
| 3D 64^3, 4x4x4 blocks | 8 | RCB | 61/7 | 3571 | 10840.5 / 9858.7 | 1.10x | 13.10 / 13.83 | 1.056x |

CSVs: `benchmarks/plain_comm/results/comm_plan_compare.csv` (greedy, first 7 rows) and
`comm_plan_rcb_compare.csv` in the same directory (RCB, last 7 rows). Median full step favours
commplan on 13 rows (1.016-1.563x; 10 with non-overlapping process ranges, 4 overlapping) and
ties on RCB 120^2 np=2 (0.996x). Exchange-only ratios do not predict step
ratios: comm-only loses on RCB 120^2 np=2 (0.94x, one ~9.9 KB peer message above this host's
4096 B `btl_vader_eager_limit` vs 28 ~350 B legacy links) and greedy 64^3 4x4x4 (0.95x), yet
those steps tie. The `comms == msgs` control (64^3 2x2x2, 7 == 7) still shows 1.36x/1.33x comm
speedup, so persistent buffers/requests, overlap and barrier removal — not coalescing alone —
supply much of `comm_us`. Coalescing helps most under greedy, which scatters links into tiny
fragments (226 links / 1227 remote cells vs RCB's 28 / 138 at 120^2 np=2). RCB plan MLUPS is
higher on 6/7 rows across the two CSVs (+3.1% to +18.2%), within §0's cross-table caution; RCB
assignment remains opt-in and does not reduce §2.1's same-rank halo tax.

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
traffic.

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
session, RCB, 128^3:

| ranks | MLUPS f64 | MLUPS f32 | gain | IPC f64 | IPC f32 | LLC miss/cell f64 | LLC miss/cell f32 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 26.57 | 29.55 | +11% | 3.57 | 3.75 | 0.69 | 0.35 |
| 4 | 56.23 | 90.95 | +62% | 2.29 | 3.15 | 1.35 | 0.47 |
| 8 | 42.39 | 66.71 | +57% | 1.19 | 1.80 | 2.85 | 1.78 |

- Instruction count per cell is unchanged (-4%), so this is not vectorisation.
- The demand-miss rate roughly halves and IPC recovers with it: the gain tracks the miss reduction,
  not the aggregate traffic, which is still about 28% of the ceiling in float.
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

Measured on the hidden engine at 128^3, 8 blocks, builds without `_HIDDEN_PROFILE`:

| configuration | total threads | MLUPS | vs np=8 x T=1 |
| --- | --- | --- | --- |
| np=8, T=1 | 8 | 24.92 | 100% |
| np=8, T=2 | 16 (oversubscribed) | 25.79 | 103% |
| np=4, T=2 | 8 | 23.10 | 93% |
| np=2, T=4 | 8 | 20.55 | 83% |
| np=1, T=8 | 8 | 27.23 | 109% |

One rank, threads over blocks: 9.03 / 15.75 / 21.63 / 27.23 MLUPS at T=1/2/4/8. **Adding OpenMP
threads inside MPI ranks buys nothing on this host**: MPI at 8 ranks and OpenMP at 8 threads reach
the same ceiling, trading ranks for threads is worse, and the send wait is a blocking MPI call under
`MPI_THREAD_FUNNELED`, so no `#pragma` can recover it. More blocks per rank is the lever.

### 4.1 Pure builds, 100^3, 8 blocks, 2026-12-21

100^3, 2x2x2 blocks of 50^3, owned cells 1,000,000, double, pure builds, 3 runs 15 s apart.

| schedule | build | ranks x threads | steps | MLUPS (3 runs) | median |
| --- | --- | --- | ---: | --- | ---: |
| full | MPI | 8 x 1 | 275 | 43.99, 42.72, 43.04 | 43.04 |
| full | OpenMP | 1 x 8 | 307 | 49.53, 49.60, 48.10 | 49.53 |
| hidden | MPI | 8 x 1 | 227 | 36.35, 36.67, 35.87 | 36.35 |
| hidden | OpenMP | 1 x 8 | 316 | 50.52, 50.54, 49.70 | 50.52 |

### 4.2 Float vs double, pure builds, 100^3, 8 blocks, 2026-12-21

Second session, same setup as §4.1; double re-measured alongside float; 3 runs 15 s apart.

| schedule | build | MLUPS double | MLUPS float | float/double |
| --- | --- | ---: | ---: | ---: |
| full | MPI | 41.35 | 67.83 | 164% |
| full | OpenMP | 46.40 | 76.72 | 165% |
| hidden | MPI | 35.03 | 52.41 | 150% |
| hidden | OpenMP | 47.70 | 78.27 | 164% |

## 5. A measurement trap

`ApplyCellDynamicsWithHiddenComm` guards its interior collision with
`#if defined(_OPENMP) && !defined(_HIDDEN_PROFILE) && !defined(SingleBlock_OMP)`, so the build that
produces the phase split in §1 runs that collision serially. An OpenMP A/B against a profiled build
is invalid — the first attempt showed 1.01x with 8 threads.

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
