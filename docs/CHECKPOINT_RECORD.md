# Checkpoint/restart: decision record

Status: P1–P3 landed; GPU multi-block verified; P4 (CA / runtime AMR) deferred | Updated: 2026-12-25 | Target: record the restart guarantees and the deferred scope

> Exit condition: a change to one of the guarantees below, or P4 landing. Until then this file is
> the reference for checkpoint semantics.

## Guarantees

- **Bitwise restart.** With the same parameters and the same block set, a restarted trajectory is
  bit-identical to an uninterrupted run. POP is written through logical addresses; the file holds
  no rotation state, so the load `normalize()`s before laying data down.
- **Rank-count change.** The read path picks its blocks out of all rank files by global `blockid`,
  so a different rank count or block-to-process assignment works when the block set does not
  depend on the rank count. `AdaptiveOptimization(mpi().getSize())` re-splits by rank count and is
  rejected on a change; use `GeoHelper.CreateBlocks(bx, by[, bz])` + `LoadBalancing(np)`.
  `RankFirstDecomposition` is also rank-dependent (`PartitionParams::Ranks`, with `< 1` resolving
  to `mpi().getSize()`), so it is only valid when the restart keeps the same block table and
  rank count.
- **Geometry identity (format v2).** A snapshot optionally stores grid, origin, voxel size,
  per-cell entity, boundary patches and a digest. `readWithGeometry` verifies the digest and grid;
  a mismatch is a hard error. A snapshot carrying an identity cannot be resumed through the
  record-less `read`, so the old "trust the replay" path cannot load a different geometry.
- **Quiescent point.** Write only after communication has finished and before the next `Stream()`;
  never inside an AMR refine/coarsen step.
- **Atomicity.** Each rank writes `rank<r>.ck.tmp`, renames, then rank0 writes `latest` via
  `tmp + rename`; a crash never leaves a half snapshot taken as complete. Old snapshots are not
  cleaned up automatically.
- **Hard errors.** A geometry digest/grid/domain mismatch, a block-table mismatch (total count,
  duplicate or missing block id, cell count or mesh) or a field element-type/size mismatch reports
  the reason and exits; the message names the offending block where the check has one.

## Wiring

Three optional keys in `[Simulation_Settings]`; absent means off:

```ini
Restart = 0            ; 0 = new run, 1 = restart from the latest snapshot
CheckpointStep = 0     ; > 0 writes every N steps (0 = write only on exit)
RestartDir = ./ckpt    ; snapshot directory
```

`cavity2d`, `cavity3d` (CPU, geometry identity) and `cavity2d_cu` (GPU example) are wired.
The checkpoint path is per-block: checkpoint/restart works for same-rank multi-block on one GPU
and is covered by `tests/cuda/checkpoint_multi` (2x2 blocks through `CuDevMultiBlockStep`, FP32
and FP16). `copyToHost()` before writing, `copyToDevice()` after reading, plus
`CyclicArray::refreshDeviceObject()` per block. Cross-rank GPU transport and multi-GPU remain
unsupported.

## Not supported

- CA / runtime-AMR restart (P4 below).
- Cross-rank GPU transport and multi-GPU checkpoint files.
- Cross-architecture or cross-byte-order files (raw host byte order).
- Cross FP16/FP32 builds: the element type is checked and rejected, not converted.
- Multi-version format compatibility: a `format_version` bump means a rewrite.
- Persisting the `UOld/RhoOld` tolerance history: the example calls `EnableToleranceU()` after
  loading to reseed.

## P4: CA and runtime AMR (deferred)

- **CA `Interface` table.** Each block's vector is seeded by `Setup()` and rebuilt by
  `UpdateInterface()`; the boundary manager holds a pointer to it. On restore, `assign` in place
  (never replace the vector) and do not replay `CA.Setup()`. Acceptance: `cazsblock2d`
  interrupted-and-restarted is bit-identical.
- **Runtime AMR geometry.** `cazsAref2d` changes its block set at `RefineCheckStep`; `BlockReader`
  has no writer. Record the complete block table (blockid / level / mesh / overlap / parent /
  child) and rebuild from it, skipping `CheckRefine()/CreateBlocks()/AdaptiveOptimization()` and
  `CA.Setup()`. Refinement must keep blockids stable. Acceptance: a snapshot before and after a
  refinement restarts bit-identically.

Guards: `tests/feature/checkpoint`, `tests/feature/checkpoint_geometry`,
`tests/cuda/checkpoint`, `tests/cuda/checkpoint_multi`, `tests/block/checkpoint_decomp`,
`tests/block/checkpoint_geometry_mpi`.
