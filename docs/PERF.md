# Performance measurements: one node and the cancon cluster

Status: current | Updated: 2026-12-29 | Target: measured answers to "how does this solver scale, and where does the time go"

Exit condition: a change to the block-to-rank assignment, to the hidden-communication step, to the
commplan exchange, or to the full loop makes one of the tables below wrong.

> One table is one session: points inside a table are comparable, the same point across sessions is
> not (§0). The cluster curves are a separate set and live in `benchmarks/scaling/results/`.

## 0. Method and engines

Both schedules now live in one binary, `benchmarks/scaling/3d/scaling_bench3d.exe`, selected by
`scaling.sh` through `ENGINE=full|hidden`:

| engine | step measured | default build |
| --- | --- | --- |
| **hidden** | `Stream` + `ApplyCellDynamicsWithHiddenComm` | `-O3 -march=native -mtune=native -fopenmp -D_UNROLLFOR`, no `_HIDDEN_PROFILE` |
| **full** | `ApplyCellDynamics` + `Stream` + `NormalFullCommunicate` | same as hidden |

Boundaries run inside collision's task selector on both schedules. Their MLUPS are within ~10%
(19.0 vs 20.5 at np=1, e64) but step boundaries differ and are not interchangeable. Hidden under
`CommMode::Full` has bit-matching block-0 checksums across np=1/2/4 on 64^3. `PROFILE=1` adds
`_HIDDEN_PROFILE` phase columns for hidden and serializes interior collision under OpenMP (§5);
throughput runs use `PROFILE=0` (default), where hidden phase columns are `-`.

Throughput is recomputed by `scaling.sh` from the `[metric]` line's `owned_global` (global non-void
owned cells, never `PrintInfo`'s AABB `Base CellNum`):

```
total throughput = owned_global * steps / best_wall
efficiency       = (throughput(np) / np) / (throughput(BASE_RANKS) / BASE_RANKS)
```

`best_wall` is rank 0's minimum batch time over 3 internal reps (barriers between reps; §2.4 uses
world-max batch time instead). `scaling.sh` checks `--describe` `scalar=`/`profile=` against
`FLOAT_TYPE`/`PROFILE` (clean rebuild on mismatch) and exits non-zero without a CSV on failure.

Host: Intel i7-11800H, 8C/16T, 24 MiB L3, 19 GB, WSL2, OpenMPI 4.1.2. Tables re-measured 2026-12-29
with CSE (15-20 s cooling per `mpirun`; GPU 30 s, 58-61 C), `perf` sections marked. Cross-session
points drift by up to 20%; only points measured back to back in one table are comparable.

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

Block edge matters more than rank count (edge 64 is 1.68x edge 32 at np=8). Coalescing turns 80
communicators at np=8/e32 into 3 peer messages, but 18 carry one cell and only 20 a full face, so
cost is per-communicator work/latency, not bytes (§2.4). Greedy `LoadBalancing` balances counts,
not locality; `LoadBalancing(np, true)` assigns blocks by RCB (§2.4).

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

Peak is **52.24 MLUPS at np=4 RCB**; np=8 loses ~22% (77 -> 198 ns/cell, comm 9.5 -> 34.9%, not only
comm). RCB wins at np=2/4 (+32/+28% at equal owned/rank), ties e64 at np=8 (same geometry control).
`RCBOptimization(ProcNum)` needs power-of-two ranks, an initialised flag field, and `LoadBalancing`.

**Active-cell planner vs RCB and adaptive greedy** (`np=4`, 128^3, 40 timed steps, best of 4
outer runs, i.e. `REPS=4` on the host above). MLUPS uses fixed global non-void owned cells;
metrics are `MeasurePartition` on the helper:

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

`corner` leaves `[0,N/2)^3` fluid; `slab` leaves `[0,N/2) x [0,N) x [0,N/4)` fluid. Planner ties RCB
on uniform/corner and wins ~25% on slab; adaptive+greedy is 2.3-3.4x slower than planner/RCB.
`PLAN_THREADS` is the block-budget knob (not OpenMP `THREADS`): adaptive rows use `PLAN_THREADS=2`,
planner rows `1`; `PLAN_THREADS=2` moves slab planner overlap `0.1642 -> 0.1995` and lowers MLUPS.
`CacheAxisWeight` defaults to `0.03`. Offline `partition_planner` (1200 cases): `over1.05=0`,
`cost=1.5708`, GuardedCost gap 0.317% (25/30). Run-to-run noise 15-25%. Exact row reproduction
(partition metrics verified against these settings):

```bash
make -C benchmarks/scaling/3d && cd benchmarks/scaling
for spec in uniform:rcb:1 uniform:planner:1 corner:rcb:1 corner:planner:1 corner:adaptive:2 slab:rcb:1 slab:planner:1 slab:adaptive:2; do
  IFS=: read -r geom dec pt <<<"$spec"; GEOM=$geom DECOMP=$dec PLAN_THREADS=$pt N=128 B=4 STEPS=40 REPS=4 RANKS=4 BASE_RANKS=4 OUT=results/planner_${geom}_${dec}_p${pt}.csv ./scaling.sh 3d
done
```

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

Skipping halo collision changes full-loop numerics: under `collide -> Stream -> copy` a receive
cell's collision result is read one cell inward before copy overwrites it (poison reaches 97.8% of
block-0 POPs at E=64, 95.7% at E=32). Subset collision diverges at step 1 (outward subset at step 3);
it is bit-identical only under `Stream -> collide -> copy` (the hidden schedule). The collide-all +
partial-copy control is bit-identical in 2D but differs by 1e-17 at step 23 in 3D (partial-exchange
defect; its lockstep probe was removed from `benchmarks/` and last lives at commit `148c549`).

Run-based copies were neutral and halo aliasing is rejected (per-step map rebuild; contiguous CUDA
array assumption). What landed is receive-cell skip (§2.3); the full loop's lever is fewer blocks
per rank (decomposition), not copy technique.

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

Pre-traversal A/B (128^3, bit-identical checksums across np=1/2/4/8): hidden gained +2.6/+10.1%
(np=1 e64/e32) and +6.0/+5.2% (np=8); full loop's hidden schedule (now `ENGINE=hidden PROFILE=0`)
gained +2.7/+8.6/+4.4%. Owned-cell traversal itself moved hidden by ~1% (noise); neither removes §2.1.

### 2.4 Coalescing: commplan vs the per-communicator exchange

`benchmarks/plain_comm` compares `NormalFullCommunicate()` against `legacy_comm.h`, a
reconstruction of the pre-plan exchange: per-communicator `Isend`/`Irecv`, fresh buffers and
requests each step, local copy then a barrier, `Waitall` on sends before receive waits. Both
paths share the fixed block grid and local-copy loop. `compare.sh` runs 4 ABBA-interleaved
rounds of independent `mpirun` jobs per case (2 s rest) and checks that all checksums of a
case are bit-identical. Values are medians of the 4 processes (each min of 3 reps after
warmup); each rep times a batch of `steps` calls by world-max rank time (`MPI_Allreduce` after
`t1`). MLUPS uses global owned base cells (not §0's non-void active count; for uniform full
grids they coincide). Host: i7-11800H (8 cores, WSL2), OpenMPI 4.1.2,
`-O2 -DFLOAT_TYPE=double -DMPI_ENABLED -DThread_Num=1 -D_UNROLLFOR`, 2026-12-29, 8 s rest
between runs (`-O2` is specific to `plain_comm` and differs from §0's `-O3` engine).
In the table below `plan/legacy` gives the two raw values in that order; `comm ratio` and
`step ratio` are `legacy_time / plan_time`, so above 1x favours commplan.
`comms`/`msgs`/`cells` are per-rank maxima; `comm` is exchange-only us/step and `step` is
`Stream` + `ApplyCellDynamics` + `NormalFullCommunicate`.

Representative rows (6 of 14; full medians are in the CSVs cited below):

| grid | np | assignment | comms/msgs | cells | comm us plan/legacy | comm ratio | MLUPS plan/legacy | step ratio |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2D 120^2, 10x10 blocks | 2 | greedy | 226/1 | 1227 | 41.0 / 154.1 | 3.76x | 69.84 / 44.82 | 1.558x |
| 3D 64^3, 2x2x2 blocks | 8 | greedy | 7/7 | 3169 | 1602.3 / 1976.2 | 1.23x | 41.38 / 38.20 | 1.084x |
| 3D 64^3, 4x4x4 blocks | 8 | greedy | 130/5 | 8260 | 8875.7 / 8406.5 | 0.95x | 18.85 / 18.92 | 0.997x |
| 2D 120^2, 10x10 blocks | 2 | RCB | 28/1 | 138 | 34.0 / 32.9 | 0.97x | 75.36 / 75.44 | 0.998x |
| 2D 120^2, 10x10 blocks | 8 | RCB | 36/5 | 190 | 23.3 / 34.3 | 1.47x | 160.46 / 138.38 | 1.159x |
| 3D 64^3, 2x2x2 blocks | 8 | RCB | 7/7 | 3169 | 1620.2 / 2051.8 | 1.27x | 41.78 / 38.73 | 1.079x |

CSVs: `benchmarks/plain_comm/results/comm_plan_compare.csv` (greedy, all 7 rows) and
`comm_plan_rcb_compare.csv` in the same directory (RCB, all 7 rows). Across the full 14 rows,
median full step favours commplan on 12 rows (1.031-1.686x) and ties on 2 rows (`0.997x` on
greedy 64^3 4x4x4 and `0.998x` on RCB 120^2 np=2). Exchange-only ratios do
not predict step ratios: comm-only loses on RCB 120^2 np=2 (0.97x, one ~9.9 KB peer message above
this host's 4096 B `btl_vader_eager_limit` vs 28 ~350 B legacy links) and greedy 64^3 4x4x4
(0.95x), yet those steps tie. The `comms == msgs` control (64^3 2x2x2, 7 == 7) still shows
1.23x/1.27x comm speedup, so persistent buffers/requests, overlap and barrier removal — not
coalescing alone — supply much of `comm_us`. Coalescing helps most under greedy, which scatters
links into tiny fragments (226 links / 1227 remote cells vs RCB's 28 / 138 at 120^2 np=2). RCB
plan MLUPS is higher on 6/7 RCB rows (+3.1% to +16.0%), within §0's cross-table
caution; RCB assignment remains opt-in and does not reduce §2.1's same-rank halo tax.

`plan_runner.h`'s scheduling and `LocalOrder` (wire offsets unchanged, bit-identical checksums)
cut 64^3 median step time by 5.7% on greedy and 3.8% on RCB in a 72-job A/B and are kept. Pack/unpack
OpenMP is not the lever (`useParallelPlan` in `plan_runner.h`; pack+unpack was 12-32% of exchange-only
time behind local copies and receive waits). RCB assignment is checked by `tests/block/rcb_assign`.

## 3. Counters: what the memory system is doing

### 3.1 Cycles, misses and IPC

Per-rank hardware counters, RCB, 128^3, `steps=100`. The benchmark executes `10 + 3*steps` steps
(ten warm-up plus three timed repetitions), so per-cell figures divide by 310 x cells — dividing by
`steps` inflates them 3.1x and flips the conclusion.

This host exposes only generic PMU events, and `cache-misses` was measured to count last-level
**demand** misses (1.2% at 7.2 MB, 76.8% at 264 MB), so misses x 64 B is a lower bound on DRAM
traffic. `perf` was unavailable on the 2026-12-29 retest, so these counters predate the CSE host
fix (MLUPS omitted; use §2).

| ranks | instr/cell | cycles/cell | LLC demand misses/cell | implied traffic | IPC |
| --- | --- | --- | --- | --- | --- |
| 1 | 658 | 184 | 0.69 | 44 B | 3.57 |
| 2 | 676 | 200 | 0.78 | 50 B | 3.39 |
| 4 | 738 | 323 | 1.35 | 86 B | 2.29 |
| 8 | 981 | 826 | 2.85 | 183 B | 1.19 |

Rank 0's counters; the other ranks agree within 3%.

- Cost per cell rises 4.5x (184 -> 826 cycles) while instructions rise 49%: stalls, not extra work
  (IPC 3.57 -> 1.19). L1 misses sit at the compulsory floor at np=1 (2.74 vs 19/8 = 2.375; 4.17 at np=8).
- Why LLC demand misses rise 4.1x is not established (exchange touches ~8% of cells, block geometry
  does not correlate). Accessor path: 205 loads and 25 stores per cell vs the 19-POP ideal.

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

`benchmarks/scaling/3d` takes `FLOAT_TYPE` (`scaling.sh` rebuilds automatically on `scalar=`
mismatch). Same session (2026-12-29, CSE), RCB, 128^3, `FLOAT_TYPE=float` vs `double`; MLUPS
uses global non-void owned cells:

| ranks | MLUPS f64 | MLUPS f32 | gain |
| --- | --- | --- | --- |
| 1 | 24.53 | 24.33 | -1% |
| 4 | 52.24 | 68.55 | +31% |
| 8 | 40.47 | 70.41 | +74% |

Pre-CSE counters from the older session (pending a `perf` retest on the CSE build; no fresh f32
CSV is committed alongside the table above):

| ranks | IPC f64 | IPC f32 | LLC miss/cell f64 | LLC miss/cell f32 |
| --- | --- | --- | --- | --- |
| 1 | 3.57 | 3.75 | 0.69 | 0.35 |
| 4 | 2.29 | 3.15 | 1.35 | 0.47 |
| 8 | 1.19 | 1.80 | 2.85 | 1.78 |

- In those pre-CSE counters instruction count per cell was unchanged (-4%), so the lever is
  memory traffic rather than vectorisation.
- The old demand-miss and IPC gain tracked the miss reduction, not aggregate traffic, which
  stays about 28% of the ceiling in float.
- f32 is correct under MPI: the checksum matches at np=1/2/4.

On the cluster at 1M cells/rank (N=512, 128 ranks) the switch buys 29.8% with the parallel
efficiency unchanged (88.6% double, 88.1% float). The working set there is about 160 MB per rank, so
that regime is DRAM traffic rather than cache residency: the same lever, a different mechanism
(`benchmarks/scaling/results/cancon_2026-11_gcc13.3/`).

### 3.5 Controls that rule out the machine

SHA-256 over 1 MB keeps 93% of the single-process rate on 8 processes, and a domain that fits in L3
still only reaches 4.45x on 8 ranks (55.7%), against 3.12x (39.0%) for 88 MB.

### 3.6 Why spatial tiling is not the lever

L1 misses already sit near the 2.375 floor (§3.1), and making the domain L3-resident (0.69 -> 0.03
LLC misses/cell) buys only **+14%**, partly from boundary fraction. Spatial tiling has nothing to
recover; temporal blocking (unmeasured ceiling ~14% from the L3-resident bound) is the only remaining
traffic-structure idea, and its prototype lost 17% at P8 (`STORAGE_RECORD.md`).

## 4. The OpenMP axis on one node

Measured on the hidden engine at 128^3, 8 blocks, builds without `_HIDDEN_PROFILE`, `--bind-to none`:

| configuration | total threads | MLUPS | vs np=8 x T=1 |
| --- | --- | --- | --- |
| np=8, T=1 | 8 | 36.72 | 100% |
| np=8, T=2 | 16 (oversubscribed) | 37.14 | 101.1% |
| np=4, T=2 | 8 | 36.90 | 100.5% |
| np=2, T=4 | 8 | 37.30 | 101.6% |
| np=1, T=8 | 8 | 39.23 | 106.8% |

One rank, threads over blocks: 19.22 / 32.35 / 35.89 / 39.10 MLUPS at T=1/2/4/8 (20 s cooling).
Reproduce with `ENGINE=hidden PROFILE=0 N=128 B=2 STEPS=50 RANKS=<np> BASE_RANKS=<np> THREADS=<T>
MPIRUN_ARGS="--bind-to none" ./scaling.sh 3d` for `(np,T)` in `(8,1) (8,2) (4,2) (2,4) (1,8)`.

**OpenMP inside MPI ranks buys little**: 8 threads land within 7% across splits, pure OpenMP is
39.2 vs 36.7 MLUPS, and send wait is a blocking MPI call under `MPI_THREAD_FUNNELED`.

### 4.1 Pure builds, 100^3, 8 blocks, 2026-12-29 (CSE)

100^3, 2x2x2 blocks of 50^3 (1,000,000 owned cells), double, 3 runs 20 s apart; OpenMP run directly.

| schedule | build | ranks x threads | steps | MLUPS (3 runs) | median |
| --- | --- | --- | ---: | --- | ---: |
| full | MPI | 8 x 1 | 275 | 39.43, 39.29, 39.24 | 39.29 |
| full | OpenMP | 1 x 8 | 307 | 43.51, 43.40, 43.53 | 43.51 |
| hidden | MPI | 8 x 1 | 227 | 33.64, 33.88, 33.54 | 33.64 |
| hidden | OpenMP | 1 x 8 | 316 | 35.96, 36.25, 36.22 | 36.22 |

### 4.2 Float vs double, pure builds, 100^3, 8 blocks, 2026-12-29 (CSE)

Second session, same setup as §4.1 (same step counts); double repeats §4.1, float after a rebuild.

| schedule | build | MLUPS double | MLUPS float | float/double |
| --- | --- | ---: | ---: | ---: |
| full | MPI | 39.29 | 68.39 | 174% |
| full | OpenMP | 43.51 | 71.68 | 165% |
| hidden | MPI | 33.64 | 51.95 | 154% |
| hidden | OpenMP | 36.22 | 56.86 | 157% |

Reproduce §4.1/4.2 from `benchmarks/scaling/3d` (each run prints min of 3 internal reps in `[metric]`).
`make MPI=0` builds a non-MPI OpenMP binary run directly; for float add `FLOAT_TYPE=float` to `make`:

```bash
make clean && make
for p in full:275 hidden:227; do IFS=: read -r s st <<<"$p"; for r in 1 2 3; do mpirun --bind-to none -np 8 ./scaling_bench3d.exe 100 2 $st blocks 1 $s; sleep 20; done; done
make clean && make MPI=0
for p in full:307 hidden:316; do IFS=: read -r s st <<<"$p"; for r in 1 2 3; do ./scaling_bench3d.exe 100 2 $st blocks 8 $s; sleep 20; done; done
```

## 5. Measurement traps

`ApplyCellDynamicsWithHiddenComm` guards interior OpenMP with `defined(_OPENMP) &&
!defined(_HIDDEN_PROFILE) && !defined(SingleBlock_OMP)`, so `PROFILE=1` builds collide interior
cells serially (an 8-thread A/B against one showed a false 1.01x). `mpirun` also pins np=1/2 ranks
to one core's SMT pair (`Cpus_allowed_list: 0-1`), capping OpenMP at two hardware threads (33.9 vs
43.5 MLUPS double); launch OpenMP directly (`MPI=0`) or pass `MPIRUN_ARGS="--bind-to none"`.

## 6. What these numbers do not show

Local tables use shared memory on one WSL2 host. Cluster curves (InfiniBand, 1/2/4 nodes) live with
CSVs in `benchmarks/scaling/results/cancon_2026-11_gcc9.3/README.md` and
`benchmarks/scaling/results/cancon_2026-11_gcc13.3/README.md` (not comparable to local numbers);
neither cluster set
covers 3-node points (RCB needs power-of-two ranks) or a cluster MPI+OpenMP hybrid. Absent here: GPU
(see `GPU_PERF.md`), DRAM/L1-fill-buffer counters, bare-metal runs, and the README's single-block 100^3
cavity setup (whose MPI full loop differs from `cavity3d`).

## 7. Reproduce

`make -C benchmarks/scaling` builds `scaling_bench3d.exe` (both schedules) and `triad.exe`:

```bash
make -C benchmarks/scaling && cd benchmarks/scaling
N=128 B=2 STEPS=50 RANKS="1 2 4 8" REPS=2 OUT=results/full_edge64.csv ./scaling.sh 3d  # §2 e64 (B=4 for e32)
ENGINE=hidden PROFILE=1 N=128 B=2 STEPS=50 RANKS="1 2 4 8" OUT=results/hidden_edge64.csv ./scaling.sh 3d  # §1
DECOMP=rcb N=128 B=2 STEPS=50 RANKS="1 2 4 8" OUT=results/full_rcb.csv ./scaling.sh 3d    # §2 RCB
for p in 1 2 4 8; do mpirun -np $p ./triad.exe; done   # §3.2 aggregate GB/s
```

`BASE_RANKS` (default 1) must be in `RANKS`. Old `DECOMP=blocks`+non-uniform `GEOM` or
`DECOMP=adaptive` CSVs had AABB-based MLUPS—rerun them before comparing to §2.

`cd benchmarks/plain_comm && ./compare.sh` writes `results/comm_plan_compare.csv`; with
`ASSIGN=rcb OUT=results/comm_plan_rcb_compare.csv` it writes the RCB table (knobs documented at the
top of `compare.sh`). It exits non-zero on checksum mismatch or a failed run.

## 8. Next measurements

1. **Placements RCB cannot express and cluster threads-vs-ranks**: a cluster MPI+OpenMP A/B (16x2
   against 32x1) and a 3-node curve on a separate domain (N=384, B=24) that non-power-of-two RCB or
   another decomposition can represent.
2. **CPU population-array split** (FP16 CPU storage itself is rejected): §3.4's float gain points to
   traffic, but FP16 collides with latency-bound execution, MPI `send` specialisations limited to
   float/double (`src/parallel/mpi_manager.hh:95-111`), the CPU checkpoint scalar tag
   (`io/checkpoint_detail.hh` `tagOfScalar()`), and the 1e-6 regression tolerance vs ~5e-4 rounding.
   Splitting the 19-POP array so a cache line is consumed before eviction avoids element-type changes
   (GPU storage-only FP16 is separate, `FP16_RECORD.md`).
