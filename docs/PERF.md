# Performance measurements: one-node scaling

Status: current, one-node tables | Updated: 2026-11-23 | Target: measured answers to "how does this solver scale, and where does the time go"
Exit condition: a change to the block-to-rank assignment, a change to the hidden-communication step, or a change to the full loop makes one of the tables below wrong.

> Measurements only. One table is one session; points inside a table are comparable, the same
> point across sessions is not (see §0). The committed `benchmarks/scaling/results/*.csv` are
> the rows below; the multi-node curves are a separate set in
> `benchmarks/scaling/results/cancon_2026-11/`.


## 0. Engines and method

| engine | path | step measured | build | use it for |
| --- | --- | --- | --- | --- |
| **hidden** | `benchmarks/hidden_comm/3d` | `Stream` + `ApplyCellDynamicsWithHiddenComm` | `-O3 -march=native` | exchange cost and its phase split |
| **full** | `benchmarks/scaling/3d` | `ApplyCellDynamics` + `Stream` + `NormalFullCommunicate` | `-O3 -march=native` | the solver's scaling curve |

The hidden engine built at `-O2` until 2026-11-23. The §2 tables below predate that change, so their
absolute MLUPS are not comparable with a current build; the full/hidden comparison is only valid
when both come from one session.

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

### 2.1 The same-rank halo tax, with no MPI at all

One rank, 128^3, 50 steps, only the block count changes. `comm` here is entirely the same-rank
halo copy, so this is pure decomposition overhead:

| blocks per side | blocks | block edge | MLUPS | comm % |
| --- | --- | --- | --- | --- |
| 1 | 1 | 128 | 26.56 | 0.0 |
| 2 | 8 | 64 | 21.69 | 15.1 |
| 4 | 64 | 32 | 16.33 | 29.0 |
| 8 | 512 | 16 | 11.79 | 38.0 |

Splitting the domain costs **56% of the throughput** before a single MPI message is sent. That is
the whole explanation for the block-size ordering in §1 and §2: edge 64 beats edge 32 not through
caching but because it pays a smaller halo tax. It also sets the bar any "locality-aware
decomposition" has to beat: the win from RCB (+23-30%) is smaller than the tax it avoids.

**Tried and reverted: run-based copying.** The pair loop moves 8 B of payload per 16 B of index,
so replacing it with contiguous runs looked like an easy win. A standalone microbenchmark of the
same pattern (155 MB working set, so the pair list lives in DRAM) gives 2.0 GB/s for the scalar
pair loop, 2.2 with 32-bit indices, and 10-12 GB/s for a run-based memcpy — a 5x headroom. The
in-situ version sorted each shared communicator's pairs by send index, compressed them into
`(sendStart, recvStart, count)` runs, and copied each run with a split at the cyclic array's wrap
point. It changed nothing:

| blocks | comm % before | comm % with runs |
| --- | --- | --- |
| 8 | 15.1 | 16.5 |
| 64 | 29.0 | 30.4 |
| 512 | 38.0 | 39.4 |

Two reasons, both measured: only four of the six faces are contiguous along a row (16 cells at
edge 16) — the two x-normal faces are strided and stay at length-one runs — and in situ the pair
list is cache-resident (~100 KB per block), so the scalar loop is not paying the index traffic the
DRAM-resident microbenchmark charged it for. The per-run overhead then cancels the gain. Reverted.

So the tax is **volume and indirection**, not copy technique: removing it needs fewer blocks or a
halo that is aliased instead of copied, and neither is a local change.

### 2.2 The hidden-communication schedule on one node

Same geometry, same build, only the schedule changes — `full` is
`ApplyCellDynamics -> Stream -> NormalFullCommunicate`, `hidden` is
`Stream -> ApplyCellDynamicsWithHiddenComm` (the full-exchange schedule the 2-D/3-D examples use;
the default `CommMode` is `Full`):

| ranks | blocks | full MLUPS | hidden MLUPS | hidden vs full |
| --- | --- | --- | --- | --- |
| 1 | 8 | 21.65 | 18.83 | -13% |
| 1 | 64 | 16.51 | 13.84 | -16% |
| 8 | 8 | 35.58 | 29.15 | -18% |
| 8 | 64 | 21.95 | 17.33 | -21% |

The schedule that exists to hide MPI latency is **13-21% slower everywhere on this host**, and the
gap widens with rank count. Two reasons are visible in §3 and in the code: the partial exchange
packs a selected subset of populations with a strided access pattern, which costs instructions,
and the overlap it relies on does not happen — messages are about 290 KB, far above the 32 KB
rendezvous limit (`btl_vader_rndv_eager_limit`), so `Isend` completes only when the peer enters
MPI, and `MPI_THREAD_FUNNELED` leaves no progress thread.

Caveat: the schedule is designed for a **fabric**, where an exchange costs orders of magnitude
more than a shared-memory copy. The cluster run answers it: with both engines built at `-O3` in
one 4-node allocation (32/64/128 ranks, N=512, RCB), hidden is 0.5-1.9% faster than the full loop
at every rank count (`benchmarks/scaling/results/matrix_2026-11/`). The 13-21% penalty above is
the `-O2` hidden build, not the schedule — read the table as a `-O2` versus `-O3` comparison. The
`CommMode::Partial` variant of the schedule still carries the documented partial-exchange defect
(README, "MPI communication"); the default `Full` exchange does not.

### 2.3 The hidden/Full step skips the receive-cell collision

The hidden schedule collides in two halves around the exchange. Under the default `CommMode::Full`
the full copy and unpack rewrite every population of a neighbour-supplied cell before the next
`Stream`, so colliding those cells is dead work. The step now selects a `_collideLastFull` list
that omits them (same-rank `Comm.Comms` and remote `MPIComm.Recvs`); `Partial` and `All` keep the
old set. The skip is a list choice, not a per-cell test.

Hidden engine, 128^3, 50 steps, base and new binaries interleaved in one session, best of 3;
per-rank allocated-cell MLUPS (the engine's own denominator, identical for both binaries):

| ranks | edge | base | new | gain |
| --- | --- | --- | --- | --- |
| 1 | 64 | 10.17 | 10.43 | +2.6% |
| 1 | 32 | 9.29 | 10.23 | **+10.1%** |
| 8 | 64 | 3.83 | 4.06 | +6.0% |
| 8 | 32 | 2.71 | 2.85 | +5.2% |

The full-loop engine's hidden schedule (owned-cell MLUPS) gives 19.18 -> 19.69 at np=1/e64
(+2.7%), 14.35 -> 15.59 at np=1/e32 (+8.6%) and 19.53 -> 20.39 at np=4/e32 (+4.4%).

A complete sweep uses `STEPS=20` and driver `REPS=1` (the engine still keeps its internal best of
three), base and new back to back; owned-cell aggregate MLUPS:

**Hidden engine**

| ranks | e64 | e32 | RCB |
| --- | --- | --- | --- |
| 1 | 9.47 -> 9.70 | 7.66 -> 8.40 | 10.77 -> 10.61 |
| 2 | 16.82 -> 17.44 | 12.58 -> 13.53 | 20.59 -> 20.77 |
| 4 | 24.36 -> 25.00* | 16.26 -> 16.70 | 32.70 -> 32.92 |
| 8 | 26.49 -> 28.20 | 16.72 -> 17.94 | 25.99 -> 27.25* |

**Full-loop engine, `SCHEDULE=hidden`**

| ranks | e64 | e32 | RCB |
| --- | --- | --- | --- |
| 1 | 18.88 -> 19.38 | 13.97 -> 15.26 | 24.51 -> 25.04 |
| 2 | 27.04 -> 29.75 | 18.53 -> 19.73 | 41.58 -> 42.71 |
| 4 | 30.77 -> 31.37 | 18.06 -> 19.28 | 40.03 -> 40.78 |
| 8 | 30.71 -> 32.12 | 18.08 -> 18.83 | 30.81 -> 31.82 |

\* The driver's single-rep pair at these two points was a session outlier (h_b2/np=4 read
25.06 -> 22.37; h_rcb/np=8 read 27.19 -> 26.81); the star is an interleaved recheck at the same
`STEPS`. RCB is one block per rank, so its receive-cell share is small; np=1 RCB has no receive
cells and its difference is noise.

The hidden `[checksum]` is bit-identical at np=1/2/4/8 for e64 and e32 (8/8 at `STEPS=20`), and
at np=1/2/4 at `STEPS=50` (6/6).

The gain tracks the receive-cell share and the collision share. It does not remove the tax in
§2.1: that is the full loop's same-rank copy, and skipping its halo collision changes the
numerics (`docs/HALO_TAX_PLAN.md` §7). The hidden numbers in §2.2 predate this skip; the hidden
vs full ranking was not re-measured in one session, so that table is not directly comparable.

## 3. Counters: what the memory system is doing

Per-rank hardware counters, RCB, 128^3, `steps=100`. **The benchmark executes `10 + 3*steps`
steps** (ten warm-up plus three timed repetitions), so every per-cell figure below divides by
310 x cells, not by 100 x cells. Dividing by `steps` inflates all of them by 3.1x and flips the
conclusion — that mistake was made once here and is the reason this paragraph exists.

This host exposes only the generic PMU events: `l1d_pend_miss.*` and the uncore IMC counters do
not exist, so L1 fill-buffer occupancy (the direct MLP measure) cannot be read. What the generic
`cache-misses` counts **was measured, not assumed**: with a 7.2 MB working set — inside the
24 MiB L3, outside the 1.25 MB L2 — it reports a 1.2% miss rate, and at 264 MB it reports 76.8%.
It therefore counts last-level misses, and only **demand** ones: a line the prefetcher brought in
early does not count, so misses x 64 B is a lower bound on DRAM traffic, not the traffic itself.

```
mpirun -np N perf stat -e cycles,instructions,cache-references,cache-misses \
  ./3d/scaling_bench3d.exe 128 2 100 rcb 1 full
```

| ranks | instr/cell | cycles/cell | LLC demand misses/cell | implied traffic | MLUPS | IPC |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 658 | 184 | 0.69 | 44 B | 26.99 | 3.57 |
| 2 | 676 | 200 | 0.78 | 50 B | 49.07 | 3.39 |
| 4 | 738 | 323 | 1.35 | 86 B | 55.15 | 2.29 |
| 8 | 981 | 826 | 2.85 | 183 B | 42.61 | 1.19 |

Rank 0's counters; the other ranks agree within 3%. A second run (60 steps, 190 executed) adds the
L1 breakdown:

| ranks | L1 loads/cell | L1 stores/cell | L1 misses/cell | LLC demand misses/cell |
| --- | --- | --- | --- | --- |
| 1 | 205 | 25 | 2.74 | 0.74 |
| 8 | 302 | 53 | 4.17 | 3.17 |

Three facts are measured:

- **The cost per cell rises 4.5x** (184 -> 826 cycles) while the instruction count rises only 49%
  (658 -> 981). The extra cycles are stalls, not work: IPC falls 3.57 -> 1.19.
- **L1 misses sit on the compulsory floor at one rank**: 2.74 against 19/8 = 2.375, so the
  streaming model holds at L1 and there is no capacity miss to remove there.
- **Only a fraction of those reaches DRAM**: 0.69 demand misses per cell at one rank and 2.85 at
  eight (4.1x). The rest is absorbed by L2/L3 or by the prefetcher.

Two things are **not** established:

- **Why the demand-miss count rises 4.1x.** The exchange touches about 8% of the cells, which
  explains a few tenths of a miss per cell at most, and block geometry does not correlate with the
  count: edge 32 and RCB, measured the same way, agree within noise. The mechanism is left open.
- **How close the kernel is to the 19-population ideal.** It is not close: 205 loads and 25 stores
  per cell against 19 + 19, and 658 instructions against a few hundred expected. The accessor path
  does not keep populations in registers.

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

### 3.3 What the miss counts imply

Misses x 64 B gives an implied DRAM traffic, and it is small:

| ranks | implied traffic/cell | aggregate | against the 26-28 GB/s ceiling |
| --- | --- | --- | --- |
| 1 | 44 B | 1.2 GB/s | 4-5% |
| 4 | 86 B | 4.8 GB/s | 17-18% |
| 8 | 183 B | 7.8 GB/s | **28-30%** |

**The kernel is not near the bandwidth ceiling.** At eight ranks it uses about 30% of what a triad
can pull, so it cannot be bandwidth-saturated: the cores are waiting, not queuing. The traffic is
a lower bound (demand misses only), which makes the conclusion safer, not weaker.

The loss is **latency**, and the counters say where: cycles per cell rise 4.5x while instructions
per cell rise 1.5x, and the demand-miss count rises 4.1x. Each rank's misses get more expensive as
ranks are added, even though the aggregate traffic stays far from the peak.

### 3.4 The traffic lever, tested in float

`benchmarks/scaling/3d` takes `FLOAT_TYPE` (`make clean` first; flags are not tracked). Same
session, RCB, 128^3, 50 steps for the sweep and 100 for the counters:

| ranks | MLUPS f64 | MLUPS f32 | gain | IPC f64 | IPC f32 | LLC miss/cell f64 | LLC miss/cell f32 | instr/cell f64 | instr/cell f32 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 26.57 | 29.55 | +11% | 3.57 | 3.75 | 0.69 | 0.35 | 658 | 629 |
| 4 | 56.23 | 90.95 | +62% | 2.29 | 3.15 | 1.35 | 0.47 | 738 | 703 |
| 8 | 42.39 | 66.71 | +57% | 1.19 | 1.80 | 2.85 | 1.78 | 981 | 940 |

- **Instruction count per cell is unchanged (-4%)**, so this is not a vectorisation effect.
- **The demand-miss rate roughly halves**, and IPC recovers in step with it: 1.19 -> 1.80 at eight
  ranks. The gain tracks the miss reduction, not the aggregate traffic, which is still only about
  28% of the ceiling in float. That is the latency story again.
- **f32 is correct under MPI**: the fixed-grid checksum matches at np=1, 2 and 4.

On the cluster at 1M cells/rank (N=512, 128 ranks) the same switch buys 29.8% and leaves the
parallel efficiency where it was (88.6% double, 88.1% float). The working set there is about
160 MB per rank, so that gain is DRAM traffic rather than the cache residency that explains the
table above; the two are different regimes of the same lever
(`benchmarks/scaling/results/matrix_2026-11/`).

### 3.5 Controls that rule out the machine

SHA-256 over a 1 MB buffer keeps 93% of the single-process rate on 8 concurrent processes, so the
host scales fine; and a domain that fits in L3 still only reaches 4.45x on 8 ranks (55.7%),
against 3.12x (39.0%) for 88 MB.

### 3.6 Why spatial tiling is not the lever

A tile can only pay when a line is used more than once per step. At one rank this kernel uses each
line once and completely — 19 populations, 8 cells per 64 B line, floor 19/8 = **2.375 L1 misses
per cell**, measured 2.74 — so a tile has nothing to recover there.

Single block (RCB, np=1), 100 steps (see the note in §3.1 on the denominator):

| domain | working set | LLC demand misses/cell | MLUPS |
| --- | --- | --- | --- |
| 16^3 | 1.4 MB (L2) | 0.05 | 35.48 |
| 32^3 | 11 MB (L3) | **0.03** | 31.01 |
| 64^3 | 88 MB (DRAM) | 0.56 | 27.47 |
| 128^3 | 705 MB (DRAM) | **0.69** | 27.08 |

- Eliminating more than 95% of the DRAM demand misses (0.69 -> 0.03) buys **+14%** throughput,
  and part of that is the boundary fraction (18.75% of cells at 32^3 are bounce-back, 4.7% at
  128^3; instructions per cell differ by 10%).
- A tile cannot produce that condition anyway: it would need the **whole domain** resident in L3,
  and one step must sweep the whole field.
- At eight ranks the kernel already fetches 4x more than the floor demands, but that excess is
  spread across ranks; blocking inside one block does not address it.

So spatial blocking is rejected on measurement, not on principle. **Temporal blocking** (advance a
tile k steps before moving on, keeping k halo layers) is the only structure that would convert the
same traffic into 1/k, and its upper bound on this machine is that same ~14%, before the cost of
restructuring the driver around a tile-by-k-step loop, the MPI halo exchange, AMR sub-cycling and
step-boundary checkpoints.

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

`ApplyCellDynamicsWithHiddenComm` guards its interior collision with
`#if defined(_OPENMP) && !defined(_HIDDEN_PROFILE) && !defined(SingleBlock_OMP)`, so the build that
produces the phase split in §1 **runs that collision serially**. An OpenMP A/B against a profiled
build is invalid — the first attempt showed 1.01x with 8 threads. The full-loop engine reports
phases unconditionally and never defines `_HIDDEN_PROFILE`.

## 6. What these numbers do not show

Every table above is one host, one MPI world over shared memory, so fabric scaling, weak scaling
and interconnect cost are absent. The multi-node curves are a separate set
(`benchmarks/scaling/results/cancon_2026-11/` at GCC 9.3.0 and `.../matrix_2026-11/` at GCC
13.3.0, 1/2/4 nodes on InfiniBand) and are not comparable with these numbers. Neither set covers
3-node points (RCB accepts only power-of-two rank counts) or an MPI+OpenMP hybrid. Also missing: no
GPU (the CUDA path is single-block); no DRAM counter and no L1 fill-buffer counter (the traffic
figures are demand misses x 64 B, a lower bound); WSL2, whose virtualised memory path should cost
efficiency against bare metal; and a full loop that is not the README's single-block 100^3
benchmark, so the two are not comparable.

## 7. Reproduce

`make -C benchmarks/scaling` builds both engines, then
`cd benchmarks/scaling && N=128 B=2 STEPS=50 RANKS="1 2 4 8" ./scaling.sh 3d`; every table above
names its own knobs (`DECOMP`, `ENGINE`, `THREADS`, `SCHEDULE`) and the CSV it writes. The driver
measures np=1 as the baseline even when it is not listed.

## 8. Next measurements

1. **The same-rank halo tax (§2.1).** The copy/subset route is closed: under the full loop both
   skipping the halo collision and copying only the outward populations change the numerics
   (`docs/HALO_TAX_PLAN.md` §7). The hidden/Full schedule now skips the receive-cell collision and
   gains 10% at e32 (§2.3). The remaining lever on the full loop is fewer blocks per rank —
   decomposition, not a halo optimisation; any locality-aware assignment is still judged against
   the 56% number.
2. **The placements RCB cannot express, and threads versus ranks.** The hidden schedule is
   settled: at matched `-O3` flags it is 0.5-1.9% faster than the full loop at 32/64/128 ranks
   (`benchmarks/scaling/results/matrix_2026-11/`). Still open: an MPI+OpenMP A/B (16 ranks x 2
   threads against 32 x 1, which needs `run_multinode.sbatch` to export `THREADS` instead of
   pinning `OMP_NUM_THREADS=1`), and any 3-node point, which RCB cannot represent — a second
   domain (N=384, B=24) would be its own curve.
3. **FP16 POP storage on the CPU path is rejected; splitting the population array remains.**
   §3.4 says float bought +57% by halving the demand-miss rate, and 2 B per population attacks
   the same quantity, but the kernel is latency-bound, the MPI layer only specialises float/double
   sends (`parallel/mpi_manager.hh:99-109`), the checkpoint scalar tag rejects unlisted element
   types (`io/checkpoint.hh:126-143`), and the 1e-6 regression tolerance is far below FP16's
   ~5e-4 rounding. Splitting the 19-population array so a line is used completely before eviction
   is the remaining CPU traffic experiment.
4. **Pack/unpack OpenMP is landed, not measured.** The group-parallel pack/unpack and its serial
   threshold are in `parallel/plan_runner.h` (`4430d78`, whose verification records no benchmark
   comparison); a measured A/B at several blocks per rank against the serial threshold remains.
5. np=16 (SMT) to locate the knee, and a bare-metal repeat to quantify the WSL2 share.
