# Complex geometry: decision record

Status: B0–B5, B7a, patch binding and boundary table lifecycle landed; B6a–c and B7b deferred | Updated: 2026-12-15 | Target: record what complex geometry supports and why sparse storage is deferred

> Exit condition: a production case is measured memory-bound, or the thin fixture must meet its
> 0.25 owned-fill floor. Either reopens B6; until then this file is the decision record.

## Current supported path

`flbgeo::VoxelGeometry` is an immutable, domain-sized record of role (Domain/Solid/Outside),
entity, material, boundary patches and a narrow surface band. `VoxelGeometryBuilder` rasterises
STL meshes and box/sphere primitives; `io/geometry_file` persists the record as FLBGEO v1. A
`.geo` recipe is the tracked source, compiled by `tools/geometry_build` into `.flbgeo`.
`flbbc::bindPatches` maps a patch kind to a task flag and paints the boundary layer; the
`PatchBinding` rule table adds per-entity rules and duplicate/flag-conflict stats, and
`BoundaryTableStamp` gives the surface-link table an explicit geometry-generation lifecycle.
`tools/casegen` emits `[geometry.patch.<name>]` as a `.geo` `[patch.<name>]` and generates the
`bindPatches` call; `examples/cavity3d` and `examples/couette3d` consume a geometry file. The 2-D
path is unchanged (AABB flag boxes), and the CUDA mirror is not done.

Complex geometry is four separable concerns:

1. **Geometry/entities** — a domain-sized record owns role, entity, material and a narrow band.
2. **Active ownership** — decomposition and load balance use owned active cells, not AABB cells.
3. **Boundary physics** — a surface-link table carries distance, wall velocity and entity;
   interpolated bounce-back replaces staircase reflection.
4. **Storage/execution** — dense AABB remains the default; active-cell storage is a policy.

## Evidence

The fixture is a closed square helical duct (`tests/feature/geo_stl`); owned fill is owned active
/ allocated.

| Resolution | Blocks | Allocated | Owned | Owned fill | Active fill |
| --- | --- | --- | --- | --- | --- |
| h = 1.0 | 11 | 12540 | 1294 | 0.103 | 0.143 |
| h = 0.5 | 22 | 51510 | 10588 | 0.206 | 0.262 |

- **B3 fill-aware split** cuts a block only when the whole split subtree lowers the dense
  footprint. The bulk fixture reaches 0.453 (16 blocks) and 0.511 (24) against 0.406 at 8, so the
  bulk target is met; `geo_thick` stays at 0.658 because no cut lowers its footprint. The thin
  duct reaches only 0.210 (32 blocks) / 0.126 (24) against the 0.25/0.14 floors. RCB on the same
  field is worse (0.074–0.081), so the thin limit is the dense AABB shape, not the cut order. The
  gate stays red; a merge pass measured no gain, so it is waived as a block-shape limit.
- **B5 storage comparison** kept dense (details and tables in `STORAGE_RECORD.md`): active-slot
  is 0.875× dense on the deciding thin fixture, only marginally inside the 0.90 target and
  excluding flag/boundary metadata; brick saves 30–49% but adds 1.4–3.3× seam traffic. The
  compact iteration is 0.98–1.06× dense MLUPS, within noise.
- **B4 surface links** measure fractional-wall L2 1.15% (threshold 6%), flat moving Couette
  0.9% at 6k steps and 1.7% at 150k, curved Taylor–Couette 2.8% (inner 4.2%, outer 1.2%); the
  8-block/2-rank seam reproduces 7160 links and mass 1294.
- **B7a** stores the geometry identity in checkpoint v2 and validates it on restart; a digest
  mismatch is a hard error, and any rank assignment of the same block table resumes.
- **Patch binding** replaces the domain bit on boundary-layer cells; a per-entity override
  splits two patches of the same kind, and `skipFlag` keeps a periodic face intact.
  `tests/feature/patch_bc` covers two Wall patches (246 and 116 band cells) and an unmapped kind.

## Deferred

- **B6a active-slot storage** (fields by slots/bricks), **B6b physics consumers**, **B6c CUDA
  mirror**, **B7b active mask/policy tag**. Reopen only when a production case is memory-bound or
  the thin fixture must meet 0.25; start from `benchmarks/geo_storage` and `STORAGE_RECORD.md`.
- `.vti` export, minimum wall-thickness validation, and 2-D parity.
- B3's `MaxBlocks` and `TargetOwnedFill` are helper parameters; the `.ini`/casegen keys are not
  wired.
- B4 follow-ups: moving-wall mass at periodic strips (+1.7% at 150k), `couette3d` corner pairs,
  925/7160 no-cross fallbacks, and the host-only apply path.

## Rejected

- **Unstructured mesh.** LBM needs a regular lattice; constant offsets and rotation are the
  performance model.
- **The current compaction map as the end state.** It compacts iteration and part of
  communication, not storage, streaming, free surface, CUDA or IO.
- **Solid-cell elision for a fluid-domain STL.** The fixture's STL encloses the fluid domain.
- **Widening the flag byte only.** More bits add no entity semantics, surface distance or
  persistence.
- **A full sparse neighbour table as the first storage step.** Its index memory rivals the
  populations and worsens locality.
- **Brick-sparse without an upstream halo.** Rotation would move values across a brick face
  without the upstream data.
- **Cell-level compact set with one global cyclic shift.** The stencil translations generate the
  full lattice; a rectangular brick is the finest unit that keeps the rotation.
- **Per-cell pointer redirect as the first storage scheme.** Slower than a structured seam copy.
- **Unbounded block splitting.** Overlap cost and block count grow; B3 stops at a measured
  fill/overhead optimum.
- **`.vti` as the primary geometry format, or HDF5/JSON plus raw arrays.** No VTK ImageData
  reader; HDF5 adds a dependency; split files lose the self-contained record and digest.

## Gates

`make test`, `make test-casegen`, `tools/check_headers.sh`; `tests/feature/geo_stl`,
`feature/voxel_geometry`, `feature/casegen_geo_box3d`, `feature/patch_bc`,
`feature/checkpoint_geometry`, `block/checkpoint_geometry_mpi`, `block/decompose_coverage`.
