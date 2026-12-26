# Rank-first block partition: current plan

Status: planner, metrics, cache-axis preference, MPI-safe apply and MLUPS evidence landed; old decomposition call sites remain default; default switch pending | Updated: 2026-12-26 | Target: choose the decomposition path and its acceptance gate

Exit condition: the default-switch decision replaces this plan; the MLUPS baseline and
`docs/PERF.md` §2 are the evidence, and `tests/block/partition_planner` is the gate.

## 0. Decision

- **Go** for rank-first recursive axis-aligned boxes over active cells as the candidate default:
  prefix sums give O(1) box weights and binary-search active-box trim; rank cuts minimise local
  estimates of the canonical cost terms (active, allocated volume, halo from `Overlap`, cross-rank
  cut) with a global per-rank soft load cap, then each rank is cut into `Threads` blocks by a local
  block cut (no cross-rank term).
- **One yardstick, separate search knobs**: `Metrics.Cost` and `MeasurePartition` use default
  `ComputePartitionCost` weights (`PartitionCostWeights`). `PartitionParams::Weights`, the
  cache-axis preference (`CacheAxisWeight`), candidate caps (`MaxCutCandidates`, `CutRefineTop`)
  and the load cap (`ActiveBalanceCap`, `ActiveBalancePenalty`) steer search only, so layouts
  from different settings stay comparable.  The cache-axis term penalises child boxes whose
  contiguous x extent is not their longest axis, keeping x-long blocks on asymmetric masks;
  when that term pushes `MaxActiveRatio` above the 1.05 G2 ceiling and the zero-term plan has a
  lower ratio, `PlanPartition` retries without it and keeps the balanced layout.
  Tie-breaks form a total order, so results are deterministic and independent of candidate order;
  equal-score cuts prefer the higher axis index, and trimmed-box volumes use integer products so
  axis permutations are bit-identical. Cross-rank cut weights use the exact active-active face
  count across the cut plane.
- **Offline preview vs MPI apply**: helper `PlanPartition` is offline and non-mutating (`Ranks < 1`
  resolves to `mpi().getSize()`). `ApplyPartitionPlan`/`RankFirstDecomposition` install into a live
  helper only when `RankBlocks` has one row per MPI process and every block id is assigned once;
  they rebuild the block pointers and `SetupMPINbrs()` neighbour table.
- **Old paths unchanged, not default yet**: `AdaptiveOptimization`/`LoadBalancing`,
  `RCBOptimization` and `FillAwareDecomposition` still own all current call sites and goldens.

## 1. Current state and evaluation standard

Planner code lives in `src/geometry/partition_types.h` and `partition_planner.hh`, with helper
methods on `BlockGeometryHelper3D`/`2D`. Scope is level-0 base blocks only; 2-D treats all base
cells as active. Rank-dependent block tables are only for restart on the same block set (`README.md`
restart section, `CHECKPOINT_RECORD.md`).

Surrogate screening uses six gates, not a single score: (G1) disjoint in-base boxes, one owner per
active cell, deterministic repeat; (G2) `MaxActiveRatio <= 1.05` on non-degenerate masks and mean
near baseline; (G3) mean `OverlapRatio`, `MaxAllocatedRatio` and `MaxBaseRatio` (owned base AABB
ratio) below baseline; (G4) small absolute change in `CrossRankCutRatio`; (G5) planning time of
the same order; (G6) small-instance gap against exact guillotine enumeration reported under both
canonical `Cost` and load-guarded `GuardedCost = Cost + 100*max(0, MaxActiveRatio - 1.03)^2`.
G2 is a gate because a synchronous solver step runs at its slowest rank's speed and linear
`Cost` can otherwise trade rank overload for halo savings.

## 2. Evidence

`tests/block/partition_planner` (4-rank MPI): **201 checks, 0 failures**; also passes with 1, 3
and 6 ranks. It covers real 2-D/3-D geometry and halo exchanges (including a gap-slab
`Overlap=1/2` cross-rank fixture), coverage, validation rejection, exact small-instance gap
`< 5%`, exact cut-face counts and a 16-case corpus smoke subset.
`make test-cpu`: `PASS: 52 FAIL: 0 SKIP: 9`. `tools/check_headers.sh`: only the recorded
`src/utils/cuda_device.h` baseline fails.

`benchmarks/scaling` full-loop comparison on fixed active work (np=4, 128^3, 40 timed steps,
best of 4 runs; host and commands in `docs/PERF.md` §2): the planner matches RCB on uniform
(~50 vs ~50 MLUPS) and `corner` (~60 vs ~59), and beats RCB on the non-cubic `slab` (~64.9 vs
~57.1, +14%, cost 1.336 vs 1.355, overlap 0.164 vs 0.196). `AdaptiveOptimization` + greedy is
3.5-4x slower on `corner`/`slab` (active ratio 4.0/2.0). Planner `Threads=1` beats `Threads=2`
on `slab` (overlap 0.164 -> 0.199). On the `shell` fixture with `planBlocks=2`,
`Weights.Overlap=0` raises overlap `0.1995 -> 0.2161` and Cost `1.4216 -> 1.4334` while
`0.25/0.5/1.0` keep the same layout; `Weights.CrossRankCut` in {0, 0.25, 0.5, 1} (also 2, 5, 20)
left the tested layouts unchanged. Default weights stay; cross-rank cut calibration still needs
a fixture where cut-face and halo terms disagree at rank cuts.

Uniform case is 60^3 and corner case is a 32^3 domain with active cells only in the 16^3 corner;
default metrics match RCB on both (table from `MeasurePartition(1)`):

| Case | Path | Blocks | Max active/mean | Overlap | Cut | Cost |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform | Planner, T=1 | 4 | 1.000 | 0.1757 | 0.01130 | 1.3435 |
| Uniform | RCB | 4 | 1.000 | 0.1757 | 0.01130 | 1.3435 |
| Uniform | Planner, T=2 | 8 | 1.000 | 0.2136 | 0.01130 | 1.4125 |
| Corner | Planner | 4 | 1.000 | 0.7578 | 0.04444 | 1.6511 |
| Corner | Greedy (`CreateBlocks(2,2,2)` + `LoadBalancing(4)`) | 8 | 4.000 | 0.4238 | 0 | 4.5119 |
| Corner | `AdaptiveOptimization(4)` + greedy | 4 | 4.000 | 0.3447 | 0 | 4.4224 |
| Corner | RCB | 4 | 1.000 | 0.7578 | 0.04444 | 1.6511 |

Offline serial corpus from `benchmarks/partition_planner` (`bench.cpp`): 8 synthetic active
families (box union, tube, shell, L, periodic slabs, sparse speckles, U, thin slab) × 5 seeds ×
`R ∈ {3,4,5,6,7}` × `T ∈ {1,2,4}` × `Overlap ∈ {1,2}` = 1200 cases (600 per `Overlap`).
The baseline column is the pre-tuning planner of `145bd85`, measured offline on the identical
masks and canonical `Cost`; commands run from `benchmarks/partition_planner/` after `make`.  The
current columns predate the cache-axis term; see the full-corpus line below for the present
default:

| Metric | `ov=1` baseline → current | `ov=2` baseline → current |
| --- | --- | --- |
| `MaxActiveRatio > 1.05` cases (of 600) | 0 → **0** (current max 1.0494) | 0 → **0** (current max 1.0494) |
| Mean `OverlapRatio` | 0.2918 → **0.2656** (-9.0%) | 0.6196 → **0.5487** (-11.4%) |
| Mean `MaxBaseRatio` | 1.2398 → **1.1303** (-8.8%) | 1.2398 → **1.1506** (-7.2%) |
| Mean `MaxAllocatedRatio` | 1.2108 → **1.1236** (-7.2%) | 1.1918 → **1.1352** (-4.7%) |
| Mean canonical `Cost` change | **-1.86%** (227 better / 71 worse by >1%) | **-2.31%** (276 better / 82 worse by >1%) |
| Mean `CrossRankCutRatio` | 0.00796 → 0.01008 | 0.00796 → 0.01030 |

Other measured facts on the same corpus and `exact-small` (`./partition_planner_bench.exe ...`):
- Default coarse-to-fine search matches exhaustive all-cut search (`MaxCutCandidates=0`) within
  0.004% mean final Cost with 0 cases worse by >1%, and beats coarse-only (`CutRefineTop=0`) by >1%
  on 50 (`ov=1`) and 42 (`ov=2`) cases.
- Full-corpus default rerun after the exact cut-plane and tie-break changes: 1200 cases,
  `invalid=0 detFail=0 over1.05=0`, means `overlap=0.4071`, `cut=0.01018`, `cost=1.5680`,
  planMsAvg `15.98`.
- `exact-small` (30 exact guillotine optima on `10×8×8` masks): `GuardedCost` mean gap **0.307%**
  with **26/30** exact hits (baseline: 2.23% mean gap, 14/30 exact hits); canonical `Cost` mean gap
  **2.27%** (baseline 3.43%, tail cases differ intentionally under the load cap).
- Serial planning time is ~16 ms per ~2.4M-cell case on the test host (full-corpus
  `planMsAvg=15.98`): a one-time offline cost, not a solver-step cost. Surrogate gains trade a
  small global cross-rank cut increase for lower halo/volume overhead.
- Layouts fail G1 nowhere and `default` fails G2 nowhere; the full-loop MLUPS check is in
  `docs/PERF.md` §2.

## 3. Open work

- **Default switch (cavity3d pilot now passes)**: the pilot uses a temporary
  `Decomposition`/`PlannerThreads` switch, reverted after measurement.  With `CacheAxisWeight=0.03`
  the planner keeps the contiguous x extent longest (`100x50x51/49` blocks instead of
  `50x50x100`).  `cavity3d` (np=4 hybrid, `thread_num=4`, 40 steps, 7 runs) is at parity with
  `AdaptiveOptimization`: ~34.0 MLUPS both (`Threads=1`, allocated `1,103,232`).  At 4 blocks per
  rank the fair old-path control `AdaptiveOptimization(16)` also gives `50x50x25` blocks and
  ~27.2 MLUPS, vs planner `Threads=4` ~28.2 MLUPS (`allocated 1,168,128`, 3 runs each); the
  ~25-28 MLUPS group is the 16-block layout cost, not a planner regression.  Earlier pilot checks
  also matched pure-fluid (`AABBFlag`) checksums across adaptive/planner and np=1/4 and resumed a
  planner checkpoint at step 10 to step 20 with the same `Res` (`247.314`).
  `dambreak3d` (omp, `overlap=2`, np=1, 20 steps, 3 runs) has the same single-block
  `200x50x50` layout at old default and planner `Threads=1` (`allocated 594864`), so
  ~8.69 vs ~9.00 MLUPS is run noise (an earlier pilot measured ~8.55 vs ~8.35).  At 4 blocks
  (same `50x50x50` shape, `allocated 629856`) old `AdaptiveOptimization(4)` is ~11.0 MLUPS and
  planner `Threads=4` ~10.9 MLUPS, with identical mass/rho; an `MPI_ENABLED` build of dambreak3d
  still fails on `MpiDatatype<olbfs::FSFlag>`, so its cross-rank path is untested.  Remaining
  before switching default call sites or updating goldens: make dambreak3d MPI-buildable (or
  pilot another `overlap=2` MPI example) and rerun the physics/checkpoint checks on the final
  block tables.
- **Cross-rank cut weight calibration**: `Weights.Overlap` is validated on the `shell` fixture
  (`Threads > 1`, see §2), but no fixture yet makes `Weights.CrossRankCut` change a rank-cut
  layout; a mask where cut-face and halo terms disagree at rank cuts is still needed.
- **AMR and large `Overlap`**: refined levels and AMR footprint weights need a separate design.
  For `params.Overlap > 1` on sparse masks, add a dedicated cross-rank link test; `SetupMPINbrs()`
  now queries up to `getOverlap()`, so the remaining risk is sparse-mask link coverage.

## 4. Rejected (measured or justified)

- **AABB-based greedy decomposition/assignment** (`AdaptiveOptimization` + `LoadBalancing`, or
  `getN()` std-dev alone): corner fixture leaves active ratio 4.0; RCB wins by +23/+26/+30% MLUPS at
  equal owned cells (`PERF.md` §2). Restricting the planner to reshuffling those blocks inherits
  their fixed cut shapes.
- **Pure linear active weights or uncapped local load ratio**: local estimates without child-box
  trimming left up to a 37.8% exact-cost gap on separated clusters; dropping the soft cap after
  aligning footprint terms let `MaxActiveRatio` reach **1.136** (21/1200 cases >1.05).
- **Large linear `ActiveBalance` weight (e.g. 5) instead of a soft cap**: reached the 1.05 ceiling
  but over-penalised balance everywhere, dropping small exact `GuardedCost` hits from 26/30 to 18/30.
- **Searching `leftParts` around `lround` (`±2`) alone**: 0/192 `T=1` cases improved Cost by >1%
  (max gain 0.73%), so `leftParts` stays `lround`.
- **Immediate default replacement**: changes block tables, goldens and numerics before MLUPS
  evidence; deferred to the default-switch step.
