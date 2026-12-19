# Communication defects and open boundaries

Status: experimental partial refresh and hidden-path gaps are unfixed | Updated: 2026-12-19 | Target: keep only unfixed defects and the invariants that prevent regressions

> Exit condition: the partial path is fixed or deleted, and the hidden-path boundaries are closed.
> Fixed items are deleted; git carries their history.

## 1. Unfixed defects

| Defect | Scope | Guard |
| --- | --- | --- |
| Same-level partial refreshes only the `getCommPopDir()` set | experimental `CommMode::Partial` only; 2D/3D same level; 2D magnitude depends on loop order; 3D untested; AMR forbidden | `tests/block/normal_comm_correctness` (reports by default) |
| Hidden-path boundaries: no count/level filter; non-MPI falls back to the serial plain path | hidden schedule | `tests/feature/hidden_comm`, `tests/feature/multiblock_local` |

## 2. Same-level partial communication

`NormalCommunicate()` (`block_lattice.hh`) refreshes, for every halo cell, only the direction set
`D` from `flbexperimental::getCommPopDir()`. `NormalFullCommunicate()` refreshes all `q`. They
differ only in the unrefreshed slots `D̄`. The defect reproduces at np=1 in 2D and 3D. The path is
explicit-only experimental: `Communicate()` uses the full exchange, and direction tables are
materialized lazily only when Partial is used.

**Why only the full set closes.** `D` is the deduplicated union of `c(i)[axis] > 0` per axis: D2Q9
face 3 / corner 5, D3Q19 face 5 / edge 9 / corner 12. `opp(D) != D`, while a pure bounce-back
ghost needs `opp(D) ⊆ D`; BGK also mixes all `q` into every output through rho/u. No proper
subset closes. Bit-identical equality therefore requires that every operation reading `D̄`
(collision, BC, statistics, hidden packing) is insensitive to it and nothing else moves it.

**Usable range** (check each new case; hitting one forbids partial):

- single block: both versions are no-ops;
- 2D, same level, one ghost layer, overlap 1, no AMR, and `Collide → Stream → Communicate`;
  measured bit-identical for 2×2 over 200 steps and 3×3 over 40;
- loop order sets the magnitude: with `Stream → Collide → Communicate` the paths diverge at
  step 3–5, and `Collide → Communicate → Stream` is of the same magnitude;
- forbidden if the ghost is read after collision: `anti_pressure` reads neighbour VELOCITY,
  residual statistics walk ghosts, AMR Intp reads the coarse halo, CUDA has no cell list;
- hidden communication is consistent only with `CommMode::Full`; partial's `D̄` falls in the
  hidden overlap window;
- 3D has no bit-identical evidence; AMR is forbidden.

Main examples use `Full`/`All`: `cazsAref2d` uses `AllCommunicate`, `openboundary2d` uses
`FullCommunicate`, `cavity2d`/`cavity3d` default to `CommMode::Full`; legacy `cavblock*mpi`
examples remain partial; `cazsblock2d`'s field path is unaffected. Rejected subsets:
patching corners, patching only edges/faces, enlarging `D`. Cost of full (np=2, one node, median
of 3–5): 2D 120²/10×10 +5.4%, 3D 48³/4×4×4 +37.3%.

## 3. Runtime AMR and CA flux exchange

`examples/cazsAref2d` covers runtime refinement. A rebuild reads old fields in the old full-block
frame and gathers remote old blocks before the swap (`BlockFieldManager::FieldDataTransfer`);
`PopFieldInit` converts over the global old block set. Same-level CA `EXCESSC` crosses block
faces by ghost-to-owner addition (`NormalScatterAddCommunicate`), clearing the consumed halo so
repeated calls are no-ops (`tests/block/field_scatter`).

CA fields are physical values, so they need no population rescaling, but the active region
(`Solid | Interface`) and one cell-block ring are kept at the level limit
(`TagRefineLayer`, `HasInterfaceNearBlockBoundary`; `tests/block/geo_pipeline`). Cross-level CA
fields, cross-level `EXCESSC` and a face-flux formulation remain out of scope;
`CA.Apply_SimpleCapture()` is not level-filtered.

## 4. Hidden-path boundaries

- `ApplyCellDynamicsWithHiddenComm` has only one overload, with no `count`/level filter, so
  sub-cycled AMR steps cannot use it: the first step differs from the level-filtered plain path
  (`ndiff = 116901`, `maxdiff = 0.0667`).
- In non-MPI builds there is no hidden schedule: the step falls back to `ApplyCellDynamics`
  followed by a local halo exchange, so collision and exchange are serialized.

## 5. Maintenance notes

- `BasicCommSet`/`LatticeCommSet` still live in `parallel/communicator.h` beside the plan stack
  and serve the periodic boundary (`boundary/periodic_boundary.h`), a local-only path with no MPI
  exchange. Fold them into the plan structures or mark them explicitly legacy/local-only.
  `block/refblock` pins legacy block construction only, not an exchange.

## 6. Invariants (do not regress)

- Intp and Aver each have one enumeration function (`intp::BuildStencil`,
  `aver::BuildAverStencil`); local and MPI, 2D and 3D all come from it, so
  `send == recv × SrcNum` holds by construction. A new cross-level path must reuse it.
- Clamping is to the full block (including halo); a fine source slot landing in the fine halo is
  normal, not a defect.
- Overlap is this block's real `getOverlap()`, never a level rule.
- Field rebuilds use the old full-block frame and gather remote old blocks before the swap;
  additive flux exchanges accumulate into owner base cells and clear the consumed halo.
- Active CA cells (`Solid | Interface`) keep one cell-block ring at the level limit.
- Same-level Dir links come from `flbgeo::BuildSameLevelLinks` with each block's real overlap, so
  their indices stay inside the block; `tests/block/comm_index` scans `DirRecvs/DirSends` too.
- `flbcomm::checkCellIndex()` aborts on an out-of-bounds index; silently skipping it would hide
  the bug in the numbers.
- Changing an enumeration is a numerical change: take a per-configuration checksum, not one
  aggregate.
- `getPrevious()` reads this cell's pre-stream value, not a neighbour's; a BC must not treat it
  as a ghost read.
- Level filtering has one predicate (`flbcomm::isActive` over `activeDepth`); plan selection and
  per-block local work share it.
- Free-surface neighbour-of-neighbour reads require overlap ≥ 2 and the `All` exchange
  (`dambreak2d`/`dambreak3d` construct overlap 2).

Guards: `tests/block/comm_index`, `tests/block/amr_comm` (`intp-count`, `aver-count`),
`tests/block/normal_comm_correctness` (`--strict` is the pass condition),
`tests/block/field_scatter`, `tests/block/geo_pipeline`, `tests/feature/hidden_comm`,
`tests/feature/multiblock_local` (non-MPI hidden vs plain).
