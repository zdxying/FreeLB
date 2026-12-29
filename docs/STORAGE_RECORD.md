# POP and geometry storage: decision record

Status: dense SoA + rotation kept; active-slot and brick-sparse deferred | Updated: 2026-12-29 | Target: record why the population layout and the dense geometry storage stay

> Exit condition: a layout or streaming change improves total MLUPS at P1 or P8 with an unchanged
> checksum (or an author-approved numerical change), or a measurement invalidates the
> n = allocated reading.

## Decision

- **n = allocated cells** (the block mesh including overlap), not owned active cells. The cap is
  `1.5·n·q`; the current dense POP is exactly `1.0·n·q`, i.e. 0.667 of the cap, on every geometry.
- **Keep the layout**: q independent `CyclicArray<T>` per block, `Stream()` = 18 O(1) rotations,
  collision at the same flat cell id. It is zero-copy, `1.0·n·q`, and the collision L1 miss rate
  is at the compulsory floor on the real block shapes.
- **Dense AABB remains the geometry storage default.** A sparse policy is an opt-in
  absolute-memory optimization for a measured memory-bound case, not a cap requirement.
- FP16 is a separate GPU storage choice (see `FP16_RECORD.md`); mixed precision on CPU is
  deferred.

## Evidence

Allocated / owned for a nominal E³ block with overlap 1: E=64 1.0967, E=32 1.1995, E=16 1.4238,
E=8 1.9531 (over the cap). With overlap 2: E=64/32/16 = 1.198/1.424/1.953, so the cap holds for
overlap 1 at E≥14 and overlap 2 at E≥25.

Same-session paired measurements on Intel i7-11800H (WSL2, the `PERF.md` host); P8 is 8
independent processes on one 64³ block each (no MPI), so it measures shared-memory contention.
The host's cross-session drift is ~20%, so only ratios inside a row are usable. The tile-SoA,
AoS, rolling-plane and temporal prototypes are standalone benchmarks on the unmerged branch
`research/tile-soa-p8` (see commit `fd7b04a`), not in this tree; only the B5 rows below rerun
from a current-tree directory (`benchmarks/geo_storage`).

| Variant | POP storage | P1 double / float | P8 double / float | Decision |
| --- | --- | --- | --- | --- |
| Current SoA + rotate | 1.000·n·q | baseline 20.74 / 21.24 | 62.4 / 108.1 | **keep** |
| Owned-only tile-SoA + patch (T=block) | E³ owned (0.912·N_alloc at E=64) + patch | **24.32 / 28.86** | 61.6 / **126.9** | prototype only |
| AoS fused pull, double buffer (C2) | 2.000 (over cap) | 21.87 / 29.01 | 41.0 / 115.3 | reject |
| AoS rolling planes (C3/C4) | 1.047 | 15.90–16.97 / 18.59–19.13 | 38.8–52.8 / 98.7–104.1 | reject |
| Padding / arena / huge pages | 1.000 | L1 −24%, LLC unchanged, wall neutral | no reproducible gain | reject |
| Ghost tile halo (T=16..64) | 1.097–1.424 | no win | no win | reject |
| SFC tile order (Morton/Hilbert) | 1.000 | ±2% null control | no effect | reject |
| Temporal blocking | 1.2–1.424 | +11% at 2 steps | −17% | reject |
| AA single-buffer AoS | 1.000 + shadow | unmeasured; ceiling is C2 | below current | reject/defer |

The owned-only tile variant allocates E³ instead of (E+2)³ and collides only owned cells; its
boundary patch costs 2.5/4.9/9.6% of the field at E=64/32/16. Its advantage is a
standalone-benchmark upper bound: no boundary tasks, flag dispatch, MPI or CSE build.

The current layout is at the L1 compulsory floor: 2.51 misses/cell for the CSE build at 100³
(floor 19/8 = 2.375) and 2.96 at 128³ RCB np=1; LLC demand misses are 0.72–0.74/cell. **These
figures predate the 2026-12-27 CSE host fix; `perf` was unavailable for a 2026-12-29 retest.** The
standalone SoA probe's 29.6 misses/cell came from page-congruent arrays without `rotate()`; with
the solver's rotation the view is staggered.

## Geometry storage (B5)

`benchmarks/geo_storage` compares dense, compact iteration, active-slot and brick models on the
bulk/thick/thin fixtures. Dense and compact share the B3 fill-aware table; compact prunes loops
after `InitVoxelMap` but keeps dense storage.

- Compact is 0.98–1.06× dense MLUPS, within noise: it does not justify a storage rewrite.
- Active-slot is 0.875× dense on the thin fixture (only marginally inside the 0.90 target) and
  excludes the flag field, boundary metadata and block objects, so the true ratio is worse.
- Brick 4³ saves 30–49% of field bytes but pays 1.4–3.3× seam traffic; brick 8³ is cheaper to
  communicate but loses fill on the bulk shell.
- Reopen active-slot only when a production case is memory-bound or the thin fixture must meet
  its 0.25 floor; start from `benchmarks/geo_storage`.

## Rejected

- **AoS double buffer**: 2.0·n·q exceeds the cap; P8 double is 34% below the current layout.
- **AoS single-buffer rolling planes**: 1.047·n·q but P1 is 18–25% slower and P8 is not better.
- **Padding, arena placement, huge pages, SFC order**: lower L1 misses or change set mapping but
  leave LLC demand misses and wall time unchanged.
- **Temporal blocking**: the probe never chains `k`; the P4/P8 result is a loss.
- **AA / esoteric twist**: literature-only; the P1 ceiling is the measured C2 AoS result.
- **Brick as the default**: seam traffic and the `(T+2)³` halo erase the storage win.
- **Mixed precision now**: changes every stored value and the checkpoint tag; requires author
  approval.

## Open

1. **Owned-only tile + patch prototype** (the only measured speed+halo candidate): single block
   with boundary tasks, then a 2-rank seam, then checkpoint/CUDA. Gates: bit-identical
   populations with `-ffp-contract=off`, `regression/cavity2d`, the comm and checkpoint suites,
   `tools/check_headers.sh`. Stop if P8 double does not beat the current layout by ≥5% and P1
   regresses.
2. **Sparse tile allocation**: add a tile table to the same prototype, T=16/32, count patch/index
   bytes, compare against the closure-slot model on the helical duct. Keep dense otherwise.
3. **Mixed precision** (float POP, double collision): earlier estimates of 0–+11% (P1) and
   +20–45% (P8) were projections, not measurements. Reopen with a same-session RCB 128³ np1/4/8
   A/B; author approval before any code change.
4. **Multi-node** is unmeasured; the tile probe is not on `dev`.
