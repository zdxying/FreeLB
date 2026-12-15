# GPU multi-block support: current plan

Status: same-rank API landed 2026-12-08 (`CuDevMultiBlockStep`); legacy entry points still single-block; the switch and full rebuild gate are pending | Updated: 2026-12-15 | Target: block ownership and the per-GPU unit for AMR/multi-GPU

Exit condition: the legacy switch lands, the rebuild gate passes, and `GPU_PERF.md` is the
performance record.

## 0. Decision

- **Go** for same-rank, same-resolution, static block set, one process. `CuDevMultiBlockStep`
  advances every local block and runs one fused halo launch.
- **No-Go** for "multi-block beats one large block on a uniform dense grid". The measured order
  is one block > 2 blocks > 4 blocks; use multi-block for capability and block ownership.
- **Deferred**: cross-rank device transport, multi-GPU, AMR-on-GPU, field-manager halos.
  Active-index compaction is a separate lever and not a gate.

## 1. Current state

| Location | Fact |
|---|---|
| `BlockLatticeManager::CuDevMultiBlockStep` | Every local block collides, then one launch rotates all blocks and one `CuDevCopyHaloPairKernel` launch covers every same-rank link |
| `BlockLatticeManager::CuDevMultiBlockApplyCellDynamics` | Applies an output pass (rho/U) to every local block without streaming; used by generated CUDA cases |
| `CuDevLocalFullCommunicate` | Fused halo only, for callers that drive collision/stream themselves |
| `DevHaloPair` and block-handle tables | Built together from `BlockLats` and `Comm.Comms`; generation-stamped, invalidated in `Init()` and the manager destructor |
| `CuDevHostStagedStep` | Host-staged correctness reference, not a performance path |
| Legacy `CuDevStream` / `CuDevApplyCellDynamics` | Still advance `BlockLats[0]` and keep `RequireSingleCudaBlock` |
| `tests/cuda/device_halo` | One-process 2/4-block FP32 and FP16; local + lifetime; negative skip-halo control |
| `tests/cuda/checkpoint_multi` | 2x2-block checkpoint/restart, FP32 and FP16, via `CuDevMultiBlockStep` |

## 2. Remaining work

1. **Switch the legacy entry points** to the multi-block loop and remove the guard. The
   single-block path must stay bit-identical; separate commit.
2. **Full rebuild gate**: rebuild every block and field manager, then rebuild the halo table. The
   current test covers manager/table lifetime, not a full `Lattice::Init()` with an external
   `FlagFM`; that sequence must be defined and tested before the legacy switch.
3. **Optional**: run the GPU benchmark with `block_num > 1`; it already drives
   `CuDevMultiBlockStep`, and `GPU_PERF.md` §1.1 is its block-count curve.

## 3. Risks

- **Stale halo table** (highest): the table stores `cudev::BlockLattice*` and cell ids. A block or
  field rebuild that does not invalidate it reads stale pointers. The generation stamp and `Init()`
  invalidation are in place; the full rebuild test is missing.
- **POP only**: the fused table covers the POP lattice, same rank, same resolution. It does not
  cover field managers, free-surface, CA or AMR.
- **Static block set**: no cross-rank transport and no dynamic refinement; callers must not rebuild
  blocks while using the table without the full rebuild sequence.

## 4. Verification

`make test` green with `cuda/device_halo` included; `tests/cuda/device_halo` 30 checks FP32 and 30
FP16, with `FLB_DEVICE_HALO_SKIP=1` failing as the negative control, and
`tests/cuda/checkpoint_multi` covers per-block checkpoint/restart; `tools/check_headers.sh`
exits 0 with only its recorded baseline. Missing gate: full block+field rebuild. The pair-loop halo
mapping runs only in `benchmarks/cavity3d_cu` with `block_num > 1`; every test grid is far below the
pair count that selects it.

## 5. Deferred and rejected

- **AMR cross-resolution**: interface interpolation, local time stepping and rotation streaming
  remain unsupported; a separate phase.
- **Multi-GPU / cross-rank**: one process per device is the target; host-staged multi-rank remains
  a reference, not a path.
- **Multiple streams**: rejected; one stream per block measured slower than the single stream at
  eight blocks.
- **Fused collision kernel**: deferred; one launch for every block saves about 3% of the step and
  needs equal-sized blocks.
- **CUDA Graph**: not needed; the fused halo already meets the cost line.
- **Active-index compaction**: separate optimisation, not a gate for multi-block.
- **Uniform-grid speedup**: rejected; see §0.
