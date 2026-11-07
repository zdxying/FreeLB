# Link boundary conditions (B4): stage 1

Status: stage 1 (surface links + static IBB + mass/seam) on `feat/link-bc` (2026-11-07); curved-wall
accuracy, moving wall, entity-to-BC binding, 2-rank seam and CUDA scope still open | Updated:
2026-11-07 | Target: replace staircase reflection with a surface-link boundary

> Exit condition: a curved-wall accuracy baseline, thin-wall mass conservation, a seam fixture, and
> the CUDA scope are all recorded. Delete this plan when B4 merges.

## 1. Decision

- The link table is **derived**, block-local data built from `VoxelGeometry` and the flag field.
  It reads the void flag in the block halo, so a wall that lies in a neighbouring block is still
  owned by the cell that sees it; no new field and no extra communication are introduced.
- Static interpolated bounce-back uses the narrow-band signed distance/normal. For a link with
  fraction `q`:
  - `q < 1/2`: two-point Bouzidi formula using the fluid node behind the boundary cell;
  - `q >= 1/2` (and the thin/fallback case): one-sided formula using the opposite population.
  `q` is clamped to `1/2` when the node behind is outside the block or void, or when the band
  normal does not define a crossing. `Fallback` and `Thin` stay on the link for diagnostics.
- The manager runs after `Stream()` and cell dynamics, on the host. The CUDA path keeps the
  existing staircase bounce-back; B4 does not add a device link table.
- Moving walls and entity/BC binding are not in stage 1: `SurfaceLink::WallVelocity` is zero.

## 2. Results

Helical duct (`tests/feature/link_bc`, 20 steps, one rank):

| Item | Value |
| --- | --- |
| Links | 7160 |
| Fractional (`q != 0.5`) | 5190 |
| Fallback (`q = 0.5`, normal did not cross) | 1596 |
| Thin (node behind outside/void) | 374 |
| Links with an entity | 7160 |
| Mass, one block | 1294 -> 1294 (drift 0) |
| Mass, 8 blocks | 1294 -> 1294 (drift 0) |
| Links, 8 blocks | 7160 (same as one block) |

The 8-block run is the seam fixture: the link table sees the same owned links through the halo,
and `NormalFullCommunicate()` keeps the multi-block mass unchanged. The duct is curved and thin;
this is the thin-wall mass check, not a curved-wall accuracy benchmark.

Gates: `make test-cpu` PASS 37 / FAIL 0 / SKIP 4 (includes `feature/link_bc`);
`tools/check_headers.sh` exits 0 (the one baseline `utils/cuda_device.h` entry remains).

## 3. Open items

- **Curved-wall accuracy baseline.** The duct is curved but has no analytic profile. A pipe or
  cylinder benchmark with a known velocity field is still needed; this is the B4 exit's accuracy
  clause and is not met yet.
- **Moving wall.** The link stores `WallVelocity`, but no entity/patch map fills it and the apply
  path does not add the wall term. A moving-wall test is not written.
- **Entity/patch to BC binding.** Patches still do not drive tasks or boundary conditions; stage 1
  only records the entity on each link.
- **2-rank seam.** The seam fixture is one rank with eight blocks. A `mpirun -np 2` link test is
  still needed; `InitVoxelMap`/plan-stamp pruning is not exercised by this test.
- **Fallback rate.** 1596/7160 links fall back to the half-way position because the nearest band
  normal does not cross the link. This is a visible accuracy loss; consider rejecting or
  improving the intersection before claiming curved-wall accuracy.
- **CUDA scope.** Host only. The device mirror would need a per-cell link table and a device
  apply path; B4 does not promise it.
