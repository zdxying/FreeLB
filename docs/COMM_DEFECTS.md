# Communication defects and open boundaries

Status: no unfixed communication defects; out-of-scope boundaries and maintenance notes remain | Updated: 2026-12-19 | Target: keep only the invariants that prevent regressions

> Fixed items are deleted; git carries their history.

## 1. Runtime AMR and CA flux exchange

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

## 2. Maintenance notes

- `BasicCommSet`/`LatticeCommSet` still live in `parallel/communicator.h` beside the plan stack
  and serve the periodic boundary (`boundary/periodic_boundary.h`), a local-only path with no MPI
  exchange. Fold them into the plan structures or mark them explicitly legacy/local-only.
  `block/refblock` pins legacy block construction only, not an exchange.

## 3. Invariants (do not regress)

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
- The hidden step shares its local halo refresh and level filter across MPI and non-MPI: with
  MPI, phase 1 collides the overlap-wide send slab before packing and phase 2 the rest; without
  MPI, one collision pass skips the Full receive cells. `ApplyCellDynamicsWithHiddenComm(count, ...)`
  and the field split forms filter with `flbcomm::isActive`.
- Free-surface neighbour-of-neighbour reads require overlap ≥ 2 and the `All` exchange
  (`dambreak2d`/`dambreak3d` construct overlap 2).

Guards: `tests/block/comm_index`, `tests/block/amr_comm` (`intp-count`, `aver-count`,
`hidden-full-count`, `split-field-count`), `tests/block/field_scatter`,
`tests/block/geo_pipeline`, `tests/feature/hidden_comm`, `tests/feature/multiblock_local`
(non-MPI hidden vs plain, overlap 2).
