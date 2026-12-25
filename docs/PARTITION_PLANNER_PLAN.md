# Rank-first block partition: current plan

Status: planner and metrics landed; old decomposition call sites remain default; MLUPS and default switch pending | Updated: 2026-12-25 | Target: choose the decomposition path and its acceptance gate

Exit condition: a `benchmarks/scaling` MLUPS run and the default-switch decision replace this
plan; until then this file is the reference for the planner and `tests/block/partition_planner`
is its gate.

## 0. Decision

- **Go** for a rank-first recursive axis-aligned partition over active cells as the candidate
  default: active-cell prefix sums give O(1) box weights; each cut balances active work across
  `PartitionParams::Ranks` while charging the cut plane, and each rank is split into
  `PartitionParams::Threads` blocks.
- **Keep the old paths as candidates**: `AdaptiveOptimization`/`LoadBalancing`,
  `RCBOptimization`, and `FillAwareDecomposition` are unchanged, so existing block tables and
  goldens stay bit-identical while `MeasurePartition` compares them under one cost.
- **Not default yet**: switching call sites changes block tables and therefore goldens
  (`block/geo_pipeline`, `block/refblock`, `io/stlreader`) and numerics; that is a separate
  author decision.

## 1. Current state

The planner lives in `geometry/partition_types.h` and `geometry/partition_planner.hh`, with
helper entry points on `BlockGeometryHelper3D`/`2D`; `ARCHITECTURE.md` §2–§3 holds the boundary
and module map. Scope is level-0 base blocks only; the 2-D helper has no flag field, so all base
cells are active. The gate is `tests/block/partition_planner` (4-rank MPI).

## 2. Evidence

Surrogate cost from `MeasurePartition` with `PartitionCostWeights`; uniform case is 60^3, corner
case is a 32^3 domain with active cells only in the 16^3 corner:

| Case | Path | Blocks | Max active/mean | Overlap | Cut | Cost |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform | Planner, T=1 | 4 | 1.000 | 0.1757 | 0.01130 | 1.3435 |
| Uniform | RCB | 4 | 1.000 | 0.1757 | 0.01130 | 1.3435 |
| Uniform | Planner, T=2 | 8 | 1.000 | 0.2136 | 0.01130 | 1.4125 |
| Corner | Planner | 4 | 1.000 | 0.7578 | 0.04444 | 1.6511 |
| Corner | Greedy (`CreateBlocks(2,2,2)` + `LoadBalancing(4)`) | 8 | 4.000 | 0.4238 | 0 | 4.5119 |
| Corner | `AdaptiveOptimization(4)` + greedy | 4 | 4.000 | 0.3447 | 0 | 4.4224 |
| Corner | RCB | 4 | 1.000 | 0.7578 | 0.04444 | 1.6511 |

`tests/block/partition_planner`: 35 checks, 0 failures. `make test-cpu`:
`PASS: 52 FAIL: 0 SKIP: 9`. `tools/check_headers.sh`: only the recorded
`src/utils/cuda_device.h` baseline fails.

## 3. Open work

- **MLUPS**: run `benchmarks/scaling/3d` with the planner block tables and record the curves in
  `PERF.md`; the surrogate cost is not a throughput claim.
- **Default switch**: decide whether examples/tests move to `RankFirstDecomposition`, and update
  the geometry goldens and checkpoint guidance in the same change.
- **AMR and fill-aware cost**: the planner treats only level-0 active cells; refined levels and
  dense-footprint weights need a separate design.

## 4. Rejected

- **Optimizing block `getN()` standard deviation** (`AdaptiveOptimization`'s objective): it
  measures AABB cells, not active work, halo or cross-rank cuts; the asymmetric fixture leaves
  all active work on one rank (ratio 4.0).
- **Greedy LPT assignment by block size** (`LoadBalancing`): balances allocated cells only and
  scatters adjacent blocks; the existing MLUPS gap is +23/+26/+30% for RCB at equal owned cells
  (`PERF.md` §2).
- **Restricting the planner to `AdaptiveOptimization + LoadBalancing`**: the old block table is
  already committed to a cut shape and goldens, and cannot see the active-cell cut cost; a
  separate path allows candidate comparison without changing old results.
- **Immediate default replacement in the same change**: changes block tables, goldens and
  numerics before an MLUPS comparison; deferred to the default-switch step above.
