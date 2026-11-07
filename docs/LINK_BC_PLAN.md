# Link boundary conditions (B4): stage 1

Status: stage 1 (surface links + static IBB + mass/seam + fractional-wall and moving-wall
baselines) on `feat/link-bc` (2026-11-07); true curved-wall analytics, full entity/BC binding,
2-rank seam and CUDA scope still open | Updated: 2026-11-07 | Target: replace staircase
reflection with a surface-link boundary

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
  A boundary cell with no band sample (a domain-edge wall) gets a half-way link instead of being
  skipped. A cell on a periodic face is skipped by the link table; the periodic manager refreshes
  it, so the face is not treated as a wall.
- The manager runs after `Stream()` and cell dynamics, on the host. The CUDA path keeps the
  existing staircase bounce-back; B4 does not add a device link table.
- Moving walls use a per-entity wall-velocity map: the builder copies the entity velocity into
  the link, and the apply path adds the moving-wall term to the same Bouzidi branches.  Patches
  still do not drive tasks or boundary conditions beyond this entity velocity.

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
this is the thin-wall mass check.

Fractional-wall accuracy (`tests/feature/link_bc_accuracy`): a 16 x 16 x 8 channel periodic in
x/y, with STL walls at q=0.25 (bottom) and q=0.75 (top) and a constant body force along x.
The centreline u_x(z) compared with the normalised parabola has L2 = 0.0118 (threshold 0.06);
the test also checks the two wall fractions and entities. This is an IBB wall-position baseline,
not a curved-surface analytic.

Moving-wall Couette (`tests/feature/link_bc_moving`): bottom entity 2 is static, top entity 3
moves along x with Uw = 0.01.  The measured u_x(z) against the linear Couette profile has
L2 = 0.0948 (threshold 0.10); the top q=0.75 one-sided branch is the weak part of the moving term.

Gates: `make test-cpu` PASS 39 / FAIL 0 / SKIP 4 (includes `feature/link_bc`,
`feature/link_bc_accuracy` and `feature/link_bc_moving`); `tools/check_headers.sh` exits 0 (the
one baseline `utils/cuda_device.h` entry remains).

## 3. Open items

- **True curved-wall accuracy.** The fractional-wall Poiseuille is 1.18% L2 and validates the
  q = 0.25/0.75 branches, but a pipe / Taylor-Couette analytic profile is still needed for the
  B4 exit's "curved-wall accuracy" clause.
- **Moving-wall accuracy.** The per-entity map and wall term are implemented; the Couette L2 is
  9.5%, with the q=0.75 one-sided branch the main error. Refine the diagonal-link/wall-term
  interpolation before using it for production moving walls.
- **Entity/patch to BC binding.** Entity -> wall velocity is wired; patches still do not drive
  tasks or other boundary conditions.
- **2-rank seam.** The seam fixture is one rank with eight blocks. A `mpirun -np 2` link test is
  still needed; `InitVoxelMap`/plan-stamp pruning is not exercised by this test.
- **Fallback rate.** 1596/7160 duct links fall back to the half-way position because the nearest
  band normal does not cross the link. The channel test has periodic faces skipped and no
  fallback in the measured profile; the duct fallback remains a visible risk for curved walls.
- **CUDA scope.** Host only. The device mirror would need a per-cell link table and a device
  apply path; B4 does not promise it.
