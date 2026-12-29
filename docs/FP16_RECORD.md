# FP16 POP storage: decision record

Status: implemented; FP16 off by default, `RegPop` is the default of `benchmarks/cavity3d_cu` (`--lazy` selects `LazyRegPop`) | Updated: 2026-12-29 | Target: record the storage-only FP16 decision and its limits

> Exit condition: FP16C (half2 packing) lands and is re-measured, FP16 becomes the default, or
> the POP storage format changes.

## Decision

- **Only the POP storage element type changes.** `PopStorage<T>` (`src/utils/alias.h`) defaults to
  `T`; with `FREELB_POP_FP16` and `T = float` it is `__half`. RHO/VELOCITY/flag and every
  macroscopic field stay float.
- **FP16 is off by default**; `benchmarks/cavity3d_cu/Makefile` has `FP16 ?= 0`, and `make FP16=1`
  enables it. The FP32 path stays bit-identical while FP16 is off.
- **The policy is the 4th template parameter of `cudev::Cell`.** `DirectPop` recomputes the address
  per access; `RegPop` resolves the q addresses once; `LazyRegPop` uses the same register cache as
  `RegPop` but loads it only after the task selector matches a cell. One CSE artifact covers all
  three policies; a policy-specific artifact would grow `moment.ur.h` by about 200 KB.
- **`RegPop` is the useful default.** Resolving the addresses once is a performance precondition;
  under `DirectPop` FP16 gains almost nothing. `--lazy` selects `LazyRegPop` for void-heavy
  geometries where skipping POP traffic on unmatched cells pays for the selector check.

## Performance

D3Q19 / `CyclicArray` / RTX 3060 Laptop (sm_86) / 100³ lid-driven cavity / 1000 steps, 3 runs per
cell, re-measured 2026-12-29 with CSE (`-O3 -D_UNROLLFOR`; 58–61 °C, 30 s cooldown). Unit MLUPS.
Reproduce from `benchmarks/cavity3d_cu` (default is `--reg`, DirectPop is `--base`): FP32 via
`make clean && make FP16=0`, then `./cavity3d.exe --reg` and `./cavity3d.exe --base`; FP16 via
`make clean && make FP16=1`, same flags. Add `--dump-profile` only when a full velocity dump is
wanted (default runs do not write `profile_gpu.txt`).

| | RegPop (register-resident) | DirectPop (streaming) |
| --- | --- | --- |
| **FP32** | 2049 / 2049 / 2049 | 1393 / 1387 / 1389 |
| **FP16** | 3937 / 3937 / 3937 | 1449 / 1453 / 1451 |

RegPop + FP16 is the fastest combination: +92% over FP32 + RegPop and 2.7× FP16 + DirectPop.
On FP32 the CSE arithmetic gain does not show (the path is memory-bound); FP16 halves the traffic,
so its gain depends on RegPop. Effective FP32 bandwidth is ~311 GB/s, already at the card's
nominal peak; the minimum traffic is 152 B/cell/step (19 reads + 19 writes × 4 B).
Absolute MLUPS are ~5% below the 2026-12-17 session (GPU clock/temperature); policy ratios held.

## Precision and verification

- 10-bit mantissa, ~5e-4 relative rounding per write-back. At 1000 steps: sum relative difference
  8.8e-5, sumsq +1.1e-2, maxabs 33.0 vs 33.7224 (boundary-layer extreme). At 3000 steps: no
  NaN/blow-up, mass conservation 1.4e-4, sumsq −5.3%. At 10k steps: mass conservation 1.2e-3,
  sumsq −17%, maxabs −23%; `RegPop` MLUPS FP32 1998 / FP16 3421.
- FP32 GPU vs CPU: sum relative difference 2.3e-7; field max velocity difference 1e-6 (compare
  `profile_gpu.txt` and `profile_cpu.txt` produced by passing `--dump-profile` to `cavity3d_cu`
  and `benchmarks/cavity3d` respectively).
- `--reg` and `--base` checksums are bit-identical under FP32; under FP16 they agree within
  quantization noise. `--lazy` is bit-identical to `--reg` under FP32 and FP16 on the test
  geometry (`tests/cuda/lazy_pop`).
- `tests/run_tests.sh` builds `tests/cuda/lazy_pop` and `make test-casegen` builds
  `tests/casegen/cavity2d_cu_fp16` when CUDA is available; the `tests/cuda/checkpoint`,
  `tests/cuda/checkpoint_multi`, and `tests/cuda/lazy_pop` FP16 variants still need a manual
  `make FP16=1` run.

## Limits and open items

1. **Long-run precision.** FP16 rounding amplifies with steps and gradients; beyond 10k steps is
   not characterized. Quantitative fine studies use FP32.
2. **`DirectPop` + FP16 is CSE-path only.** The loop version of `latset::c(...) * cell[i]` has no
   `Vector<int,D> * PopRef` overload, so without `-D_UNROLLFOR` it does not compile. `RegPop`
   compiles on both paths.
3. **`PopRef` must be assignment-transparent.** `collision::BounceBack` writes
   `cell[i] = cell[iopp]`; without a write-through `operator=(const PopRef&)` the write lands in a
   discarded temporary and wall reflection never reaches memory (95% NaN within 100 steps).
4. **Multi-rank MPI × FP16 is unverified.** The single-GPU multi-block halo and checkpoint × FP16
   paths are covered by `tests/cuda/device_halo` and `tests/cuda/checkpoint_multi`; refblock remains
   compile-checked only.
5. **Per-direction address recomputation** is on par for FP32 and 1.75× slower for FP16
   (2400 vs 4000 MLUPS); keep the `p[Q]` array.
6. **CSE coverage is asymmetric.** `src/lbm/collision_unroll.h` and `src/lbm/collisionMRT_unroll.h`
   are hand-written
   resident headers and still use the 3-parameter `Cell` (`DirectPop`), so `BounceBack<RegCell>`
   falls back to the loop version. Confined to wall cells.
7. **FP16C** (half2 packing + 2 cells/thread) is the next step; it closes the ~12% gap to
   FluidX3D's FP16S.
