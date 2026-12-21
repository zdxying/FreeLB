# Communication defects and open boundaries

Status: no unfixed communication defects; out-of-scope boundaries and maintenance notes remain | Updated: 2026-12-21 | Target: keep only the invariants that prevent regressions

> Fixed items are deleted; git carries their history.

## 1. Out-of-scope boundaries and maintenance

- Cross-level CA fields, cross-level `EXCESSC` and a face-flux formulation remain out of scope;
  `CA.Apply_SimpleCapture()` is not level-filtered. Active CA cells (`Solid | Interface`) keep
  one cell-block ring at the level limit (`TagRefineLayer`, `HasInterfaceNearBlockBoundary`;
  `tests/block/geo_pipeline`).
- `BasicCommSet`/`LatticeCommSet` in `parallel/communicator.h` serve only the local periodic
  boundary (`boundary/periodic_boundary.h`); fold them into the plan structures or mark them
  explicitly legacy/local-only. `block/refblock` pins legacy block construction, not an exchange.

## 2. Invariants (do not regress)

- Intp and Aver each have one enumeration function (`intp::BuildStencil`,
  `aver::BuildAverStencil`); `send == recv × SrcNum` holds by construction and new cross-level
  paths must reuse it.
- Clamping is to the full block (halo included); a fine source slot landing in the fine halo is
  normal. Overlap is this block's real `getOverlap()`, never a level rule.
- Same-level Dir links come from `flbgeo::BuildSameLevelLinks` with the block's real overlap, so
  their indices stay inside the block (`tests/block/comm_index`).
- `flbcomm::checkCellIndex()` aborts on an out-of-bounds index rather than skipping it.
- Level filtering has one predicate (`flbcomm::isActive` over `activeDepth`); the hidden step,
  its count overload and the field split forms all use it. `getPrevious()` reads this cell's
  pre-stream value, not a neighbour's.
- Free-surface neighbour-of-neighbour reads require overlap ≥ 2 and the `All` exchange
  (`dambreak2d`/`dambreak3d` construct overlap 2).

Guards: `tests/block/comm_index`, `tests/block/amr_comm` (`intp-count`, `aver-count`,
`hidden-full-count`, `split-field-count`), `tests/block/field_scatter`,
`tests/block/geo_pipeline`, `tests/feature/hidden_comm`, `tests/feature/multiblock_local`
(non-MPI hidden vs plain, overlap 2).
