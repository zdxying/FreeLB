# Communication defects and open boundaries

Status: same-level partial refresh, AMR `Dir*` bounds, `cazsAref2d` MPI/refinement and hidden-path gaps are unfixed | Updated: 2026-12-11 | Target: keep only unfixed defects and the invariants that prevent regressions

> Exit condition: the partial path is fixed or deleted, the AMR `Dir*` index defect closes, and
> `examples/cazsAref2d` is either fixed or retired as a gate. Fixed items are deleted; git carries
> their history.

## 1. Unfixed defects

| Defect | Scope | Guard |
| --- | --- | --- |
| Same-level partial refreshes only the `getCommPopDir()` set | 2D/3D same level; 2D magnitude depends on loop order; 3D untested; AMR forbidden | `tests/block/normal_comm_correctness` (reports by default) |
| AMR partial's `DirSends/DirRecvs` indices out of bounds | refined geometry; counts vary with the geometry | `tests/block/comm_index` at np=4 |
| `MPI_ERR_TRUNCATE` after the `cazsAref2d` MPI output step | MPI + AMR + field exchange | none |
| Runtime-refinement failures in `cazsAref2d` | example-owned, not communication | none |
| Hidden-path boundaries: no level filter, no exchange in non-MPI, wrong `_VOX` indices | hidden schedule | `tests/feature/hidden_comm` (plain vs hidden only) |

## 2. Same-level partial communication

`NormalCommunicate()` (`block_lattice.hh`) refreshes, for every halo cell, only the direction set
`D` from `getCommPopDir()`. `NormalFullCommunicate()` refreshes all `q`. They differ only in the
unrefreshed slots `D̄`. The defect reproduces at np=1 in 2D and 3D.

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
- 3D has no bit-identical evidence; AMR is forbidden (and has its own `Dir*` defect).

Affected: `cazsAref2d` and `openboundary2d`. `cavity2d`/`cavity3d` default to `CommMode::Full`;
`couette2d`/`cavref2d` use full; `cazsblock2d`'s field path is unaffected. Rejected subsets:
patching corners, patching only edges/faces, enlarging `D`. Cost of full (np=2, one node, median
of 3–5): 2D 120²/10×10 +5.4%, 3D 48³/4×4×4 +37.3%.

## 3. AMR partial `Dir*` out of bounds

On refined geometry, partial's indices are built in the helper's `overlap = (level != 0) ? 2 : 1`
frame (`block_geometry2d.hh`), while the running block uses `overlap = helper.getOverlap()` = 1.
Measured on the 8 `comm_index` geometries at np=4 (`N` = block cell count):

| Configuration | send ≥ N | recv ≥ N | packed cells outside `_collideFirst` |
| --- | --- | --- | --- |
| lv2 inset | 39 | 70 | 148 |
| lv2 at corner | 6 | 6 | 55 |
| lv3 inset | 41 | 69 | 145 |
| uniform / ring refined | 0 | 0 | 0 |

`packNormalSend` reads these indices and `unpackNormalRecv` writes them; the packed cells are not
in `_collideFirst`, so the value sent is pre-collision. Rebuilding with `useHelperOlap = false`
makes both sides agree, pinning the cause on the overlap frame. It is the same class as the
Intp/Aver mismatch: the two sides must enumerate the same set in the same frame.

## 4. `cazsAref2d`: MPI truncate and runtime refinement

- **Truncate.** Two-rank MPI gets through the output step, but the field-level Aver/Intp
  exchange (`BlockFieldManager::runCrossPlan`) reports `MPI_ERR_TRUNCATE`. All 20 block pairs
  satisfy the send/recv count identity; the truncate comes from one link between the active
  subsets and the posted requests under the `activeDepth` filter, not yet localized.
- **16 threads, nondeterministic.** Failures are always after refinement: `UpdateDeltaFs()`
  reports `deltaf > 1` or `Ceq > 1`, and two runs of the same binary take different branches.
  `Apply_SimpleCapture` is an OpenMP loop over `BlockZS`; with `RefineCheckStep = 1e9` (dynamic
  refinement off) 3/3 pass, so the main loop and initial cross-level communication are clean.
- **≤8 threads, deterministic failure.** `DynamicBlockLatticeHelper2D::PopFieldInit()` indexes
  the old block list with new block numbers (`getAllOldBasicBlock(iblock)`), giving
  `AABB: min > max`; measured `n_old = 12`, `n_new = 22`. At 16 threads the two refinements
  happen to have equal block counts and sidestep it.

The owner is `examples/cazsAref2d`, not the communication layer; the example therefore cannot
serve as a gate for AMR communication.

## 5. Hidden-path boundaries

- `ApplyCellDynamicsWithHiddenComm` has only one overload, with no `count`/level filter, so
  sub-cycled AMR steps cannot use it: the first step differs from the level-filtered plain path
  (`ndiff = 116901`, `maxdiff = 0.0667`).
- In non-MPI builds a hidden step does no halo exchange; `block_lattice.hh` falls straight back
  to `ApplyCellDynamics`.
- Under `_VOX_ENABLED` both half-passes use the raw `id` and `flagarr[id]`, whereas
  `ApplyCellDynamics` uses `map[id]`/`getVoxNum()`.
- `getPrevious()` reads this cell's pre-stream value, not the neighbour. A BC must not treat it
  as a ghost read; the comment at `block_lattice.hh:74-76` says otherwise and is stale.

## 6. Maintenance notes

- The sub-cycling level test is still inline as
  `count % static_cast<int>(std::pow(2, deLevel))` at each call site
  (`data_struct/block_lattice.hh`), while plans are selected through `flbcomm::activeDepth()`.
  There is no single `isActive(level, count, role)`; changing the filter touches every site.
- `BasicCommSet`/`LatticeCommSet` still live in `parallel/communicator.h` beside the plan stack
  and serve the periodic boundary (`boundary/periodic_boundary.h`), a local-only path with no MPI
  exchange. Fold them into the plan structures or mark them explicitly legacy/local-only.
  `block/refblock` pins legacy block construction only, not an exchange.

## 7. Invariants (do not regress)

- Intp and Aver each have one enumeration function (`intp::BuildStencil`,
  `aver::BuildAverStencil`); local and MPI, 2D and 3D all come from it, so
  `send == recv × SrcNum` holds by construction. A new cross-level path must reuse it.
- Clamping is to the full block (including halo); a fine source slot landing in the fine halo is
  normal, not a defect.
- Overlap is this block's real `getOverlap()`, never a level rule.
- `flbcomm::checkCellIndex()` aborts on an out-of-bounds index; silently skipping it would hide
  the bug in the numbers.
- Changing an enumeration is a numerical change: take a per-configuration checksum, not one
  aggregate.

Guards: `tests/block/comm_index`, `tests/block/amr_comm` (`intp-count`, `aver-count`),
`tests/block/normal_comm_correctness` (`--strict` is the pass condition), `tests/feature/hidden_comm`.
