# Rank-first block partition: current plan

Status: planner, metrics, cache-axis preference, MPI-safe apply and MLUPS evidence landed; old decomposition call sites remain default; default switch pending | Updated: 2026-12-26 | Target: choose the decomposition path and its acceptance gate

Exit condition: the default-switch decision replaces this plan; `tests/block/partition_planner` is
the gate and `docs/PERF.md` §2 holds the MLUPS baseline.

## 0. Decision

- **Go** for rank-first recursive axis-aligned boxes over active cells: prefix sums give O(1) box
  weights and binary-search active-box trim; rank cuts minimise local estimates of canonical cost
  terms (active, allocated volume, halo from `Overlap`, cross-rank cut) with a global per-rank
  soft load cap, then each rank is cut into `Threads` blocks by a local block cut.
- **One yardstick, separate search knobs**: `Metrics.Cost` and `MeasurePartition` use the default
  `ComputePartitionCost` weights. `PartitionParams::Weights`, `CacheAxisWeight`,
  `MaxCutCandidates`, `CutRefineTop` and `ActiveBalanceCap`/`ActiveBalancePenalty` steer search
  only, so layouts stay comparable. The cache-axis term penalises child boxes whose contiguous x
  extent is not their longest axis; `PlanPartition` retries without it when `MaxActiveRatio`
  exceeds 1.05 and the zero-term plan has lower rank load. Tie-breaks form a total order
  (higher axis index on equal score), trimmed volumes use integer products, and cross-rank cut
  weights use exact active-active face counts.
- **Offline preview vs MPI apply**: helper `PlanPartition` is offline and non-mutating (`Ranks < 1`
  resolves to `mpi().getSize()`). `ApplyPartitionPlan`/`RankFirstDecomposition` validate one
  `RankBlocks` row per process and every block assigned once, then rebuild pointers and the
  `SetupMPINbrs()` neighbour table.
- **Old paths unchanged, not default yet**: `AdaptiveOptimization`/`LoadBalancing`,
  `RCBOptimization` and `FillAwareDecomposition` still own all current call sites and goldens.

## 1. Scope and gates

Planner code lives in `src/geometry/partition_types.h` and `partition_planner.hh`, with helper
methods on `BlockGeometryHelper3D`/`2D`. Scope is level-0 base blocks only; 2-D treats all base
cells as active. Rank-dependent block tables are only for restart on the same block set (`README.md`,
`CHECKPOINT_RECORD.md`).

Surrogate screening uses six gates: (G1) disjoint in-base boxes, one owner per active cell,
deterministic repeat; (G2) `MaxActiveRatio <= 1.05` on non-degenerate masks; (G3) lower
`OverlapRatio`/`MaxAllocatedRatio`/`MaxBaseRatio`; (G4) small `CrossRankCutRatio` change;
(G5) planning time of the same order; (G6) small gap against exact guillotine enumeration under
canonical `Cost` and `GuardedCost = Cost + 100*max(0, MaxActiveRatio - 1.03)^2`. G2 is a gate
because a synchronous step runs at its slowest rank's speed.

## 2. Evidence

`tests/block/partition_planner` (4-rank MPI): **201 checks, 0 failures**; also passes with 1, 3
and 6 ranks. It covers 2-D/3-D geometry and halo exchanges (including an `Overlap=1/2` gap-slab
cross-rank fixture), coverage, validation rejection, exact small-instance gap `< 5%`, exact
cut-face counts and a 16-case corpus smoke subset. `make test-cpu`: `PASS: 52 FAIL: 0 SKIP: 9`.
`tools/check_headers.sh`: only the recorded `src/utils/cuda_device.h` baseline fails.

`benchmarks/partition_planner` (8 active-mask families × 5 seeds × `R` in {3..7} × `T` in
{1,2,4} × `Overlap` in {1,2} = 1200 cases): default `invalid=0 detFail=0 over1.05=0`,
`actMax=1.0494`, means `overlap=0.4125`, `cut=0.01079`, `cost=1.5708`, plan time ~16 ms per
~2.4M-cell case. `exact-small` (30 exact 10×8×8 optima): `GuardedCost` mean gap 0.317%
(25/30 exact), canonical `Cost` gap 2.28%. Coarse-to-fine search matches exhaustive all-cut
search within 0.004% mean `Cost`; coarse-only is >1% worse on 50 (`ov=1`) / 42 (`ov=2`) cases.

`benchmarks/scaling` (`docs/PERF.md` §2): planner matches RCB on uniform/corner and beats RCB on
`slab` (64.9 vs 57.1 MLUPS, +14%); `AdaptiveOptimization` + greedy is 3.5-4x slower. `Threads=2`
raises slab overlap `0.1642 -> 0.1995` and lowers MLUPS; the `shell` fixture validates the
`Overlap` weight, while a `CrossRankCut` sweep still left layouts unchanged (calibration open).

Pilots (temporary `Decomposition`/`PlannerThreads` switch, reverted): `cavity3d` (np=4 hybrid,
40 steps, 7 runs) planner `Threads=1` ~34.0 MLUPS vs old `AdaptiveOptimization` ~34.0
(x-long `100x50x51/49`, same allocated `1,103,232`); at 4 blocks/rank old
`AdaptiveOptimization(16)` gives `50x50x25` at ~27.2 vs planner `Threads=4` ~28.2, so the
~25-28 MLUPS group is the 16-block layout cost. Earlier checks matched pure-fluid `AABBFlag`
checksums across adaptive/planner and np=1/4, and resumed a step-10 checkpoint to step 20 with
the same `Res` (`247.314`). `dambreak3d` (omp, `overlap=2`, 20 steps) planner `Threads=1` has the
same single-block layout as old default, so 8.69 vs 9.00 MLUPS is noise; old
`AdaptiveOptimization(4)` ~11.0 vs planner `Threads=4` ~10.9 with identical mass/rho. Its
`MPI_ENABLED` build still fails on `MpiDatatype<olbfs::FSFlag>`, so cross-rank is untested.

## 3. Open work

- **Default switch**: cavity3d and dambreak3d show parity at equal block count, with gains on
  non-cubic active-cell geometry (`slab`). Before switching call sites, make dambreak3d
  MPI-buildable (or pilot another `overlap=2` MPI example) and rerun physics/checkpoint checks
  on the final block tables; goldens and numerics/checkpoint docs follow the same change.
- **Cross-rank cut weight calibration**: `Weights.Overlap` is validated on `shell`, but no
  fixture yet makes `Weights.CrossRankCut` change a rank-cut layout.
- **AMR and large `Overlap`**: refined levels and AMR footprint weights need a separate design;
  a dedicated sparse-mask cross-rank link test is still missing (neighbour lookup now uses
  `getOverlap()`).

## 4. Rejected (measured or justified)

- **AABB-based greedy decomposition/assignment**: corner fixture leaves active ratio 4.0; RCB
  wins by +23/+26/+30% MLUPS at equal owned cells (`PERF.md` §2), and reshuffling fixed blocks
  inherits their cut shapes.
- **Pure linear active weights, uncapped local load, large linear `ActiveBalance` (5) or
  `leftParts` search around `lround`**: uncapped mode reached `MaxActiveRatio=1.136`; weight 5
  dropped exact hits 26/30 -> 18/30; `leftParts` search improved 0/192 cases by >1%.
- **Immediate default replacement**: changes block tables, goldens and numerics before MLUPS
  evidence; deferred to the default-switch step.
