# GPU multi-block support: current plan

Status: same-rank API landed 2026-12-08 (`CuDevMultiBlockStep`); legacy entry points still single-block; switch and full rebuild gate pending | Updated: 2026-12-10 | Target: block ownership and the per-GPU unit for AMR/multi-GPU, not a uniform-grid speedup | Exit condition: the legacy switch lands, the rebuild gate passes, and `docs/GPU_PERF.md` is the performance record.

## 0. Decision

- **Go** for same-rank, same-resolution, static block set, one process. `CuDevMultiBlockStep`
  advances every local block and runs one fused halo launch.
- **No-Go** for "multi-block beats one large block on a uniform dense grid". The measured order
  is one block > 2 blocks > 4 blocks; use multi-block for capability and block ownership.
- **Deferred**: cross-rank device transport, multi-GPU, AMR-on-GPU, field-manager halos.
  Active-index compaction is a separate lever and not a gate for this work.
- Performance numbers live in `docs/GPU_PERF.md`; do not duplicate curves here.

## 1. Current state

| Location | Fact |
|---|---|
| `BlockLatticeManager::CuDevMultiBlockStep` | Every local block collides, then one launch rotates all blocks and one `CuDevCopyHaloPairKernel` launch covers every same-rank link |
| `CuDevLocalFullCommunicate` | Fused halo only, for callers that drive collision/stream themselves |
| `DevHaloPair` and block-handle tables | Built together from `BlockLats` and `Comm.Comms`; generation-stamped, invalidated in `Init()` and the manager destructor |
| `CuDevHostStagedStep` | Host-staged correctness reference; not a performance path |
| Legacy `CuDevStream` / `CuDevApplyCellDynamics` | Still advance `BlockLats[0]` and keep `RequireSingleCudaBlock`; switching them is the next commit |
| `tests/cuda/device_halo` | One-process 2/4-block FP32 and FP16; local + lifetime; negative skip-halo control |
| `README.md` / `docs/ARCHITECTURE.md` | Same-rank API documented; multi-rank and multi-GPU still unsupported |

## 2. Remaining work

1. **Switch the legacy entry points** to the multi-block loop and remove the guard. The
   single-block path must stay bit-identical; this is a separate commit.
2. **Full rebuild gate**: rebuild every block and field manager, then rebuild the halo table.
   The current test covers manager/table lifetime, not a full `Lattice::Init()` with an external
   `FlagFM`; that sequence must be defined and tested before the legacy switch.
3. **Optional**: run the GPU benchmark with `block_num > 1`; it already drives
   `CuDevMultiBlockStep`, and `docs/GPU_PERF.md` §1.1 is its block-count curve.

## 3. Risks

- **Stale halo table** (highest): the table stores `cudev::BlockLattice*` and cell ids. A block
  or field rebuild that does not invalidate it reads stale pointers. The generation stamp and
  `Init()` invalidation are in place; the full rebuild test is still missing.
- **POP only**: the fused table covers the POP lattice, same rank, same resolution. It does not
  cover field managers, free-surface, CA or AMR.
- **Static block set**: no cross-rank transport and no dynamic refinement; callers must not
  rebuild blocks while using the table without the full rebuild sequence.

## 4. Verification

- `make test`: 52 PASS / 0 FAIL / 0 SKIP (last full run; `cuda/device_halo` included).
- `tests/cuda/device_halo`: 30 checks FP32, 30 checks FP16; `FLB_DEVICE_HALO_SKIP=1` fails.
- `tools/check_headers.sh`: 104/104, only the baseline `cuda_device.h` entry fails, exit 0.
- Performance: `docs/GPU_PERF.md`.
- Missing gate: full block+field rebuild, as in §2; and the pair-loop halo mapping
  (`docs/GPU_PERF.md` §1.1) runs only in `benchmarks/cavity3d_cu` with `block_num > 1` -- every
  test grid is far below the pair count that selects it.

## 5. Deferred and rejected

- **AMR cross-resolution**: interface interpolation, local time stepping and rotation streaming
  still unsupported; a separate phase.
- **Multi-GPU / cross-rank**: one process per device is the target; the same-rank step is the
  per-GPU unit. Host-staged multi-rank remains a reference, not a path.
- **Multiple streams**: rejected; one stream per block measured slower than the single stream at
  eight blocks (`docs/GPU_PERF.md` §1.1).
- **Fused collision kernel**: deferred; one launch for every block saves about 3% of the step and
  needs equal-sized blocks (`docs/GPU_PERF.md` §1.1).
- **CUDA Graph**: not needed for the same-rank step; the fused halo already meets the cost line.
- **Active-index compaction**: separate optimisation; it does not gate multi-block.
- **Uniform-grid speedup**: rejected; see §0.
