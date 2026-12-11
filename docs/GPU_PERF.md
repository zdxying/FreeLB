# GPU same-rank multi-block performance

Status: measured 2026-12-08 (2-D) and 2026-12-10 (3-D block-count curve, its launch split, and the
before/after of the halo mapping) | Updated: 2026-12-10 | Target: the fused same-rank halo through
`BlockLatticeManager::CuDevMultiBlockStep` | Exit condition: a change to that step or to the block
ownership makes the table wrong.

> `no-comm` is timed only. With multiple blocks it leaves every block halo stale and is not a
> correct solution; the correctness reference is the host-staged exchange.

## 0. Machine and method

- Host: Intel i7-11800H, 16 threads, WSL2 (`6.18.54.1-microsoft-standard-WSL2`).
- GPU: NVIDIA RTX 3060 Laptop, 6 GB, sm_86, driver 621.24, CUDA 12.5.
- Case: 2-D D2Q9, FP32, one process. 128 x 128 with a 2 x 2 block grid and 512 x 256 with
  2 x 1 / 2 x 2 / 4 x 1.
- The 3-D block-count study is separate: D3Q19, FP32, 128^3 owned, `block_num = 1/2/4/8`;
  method and result are in §1.1.
- Build: `nvcc -O2 -arch=native`, `-DFLOAT_TYPE=float`; no MPI.
- Timing: 10 warm-up steps, 100 timed steps, `steady_clock`; one `cudaDeviceSynchronize` before
  and after the timed loop, no per-step host copy. MLUPS = inner cells x steps / time / 1e6.
- `host-staged` is the P0 reference: full POP copied to the host, `NormalFullCommunicate()`,
  copied back. `device-local` is `CuDevMultiBlockStep`: all blocks collide, then one launch
  rotates every block and one fused `CuDevCopyHaloPairKernel` covers every same-rank link.
- Absolute MLUPS on this laptop drift with GPU temperature (a hot GPU loses 10-20%), so a
  before/after comparison is only meaningful inside one session, with the two builds alternating.

## 1. Results

One session:

| grid | blocks | no-comm | device-local | ratio |
| --- | --- | ---: | ---: | ---: |
| 128 x 128 | 4, 2 x 2 | 246.4 | 314.5 | 128% |
| 512 x 256 | 2, 2 x 1 | 1946.1 | 1864.3 | 96% |
| 512 x 256 | 4, 2 x 2 | 1295.1 | 1408.8 | 109% |
| 512 x 256 | 4, 4 x 1 | 1325.4 | 1402.8 | 106% |

All values are MLUPS. The ratio is no longer a halo-cost measure: `no-comm` still rotates block by
block (two launches per block), while `device-local` rotates every block in one launch and adds one
halo launch. At 2 blocks both patterns are four launches and the halo shows (96%); at 4 blocks
`device-local` is two launches ahead and wins outright. Host-staged is kept only as the correctness
reference and is no longer timed.

- 2 blocks is faster than 4 (1864 vs 1403-1409): fewer/larger blocks. If the decomposition
  allows it, prefer 2 blocks for throughput.
- For 4 blocks, 4 x 1 and 2 x 2 are within 1%; the decomposition choice is free once the halo
  is fused.

FP16 (`make FP16=1`, `RegPop`, separate session):

| grid | blocks | no-comm | device-local | ratio |
| --- | --- | ---: | ---: | ---: |
| 128 x 128 | 4, 2 x 2 | 310.2 | 398.9 | 129% |
| 512 x 256 | 2, 2 x 1 | 4017.2 | 3430.4 | 85% |
| 512 x 256 | 4, 2 x 2 | 2040.7 | 2553.4 | 125% |
| 512 x 256 | 4, 4 x 1 | 2041.5 | 2669.9 | 131% |

FP16 is not a pure precision A/B against the FP32 rows above: FP16 uses `RegPop`, FP32 uses
`DirectPop`. The 2-block row is the only one where the halo is not hidden by the launch saving, and
it is also the noisiest point of the table (three runs spanned 3285-3430 MLUPS).

### 1.1 3-D block-count curve (128^3)

Case: D3Q19, FP32, one process, 128^3 owned (2,097,152 cells), `block_num = 1/2/4/8`.
The automatic split is 2 x 1 x 1, 2 x 2 x 1 and 2 x 2 x 2, so 4 -> 8 changes both block count
and topology. `Kine_Visc = 0.02`; no output in the timed loop. Build:
`benchmarks/cavity3d_cu`, `nvcc -O3 -arch=native -DFLOAT_TYPE=float -D_UNROLLFOR`; no MPI.

Timing: 10 warm-up steps; 10000 / 9400 / 8700 / 6700 timed steps so that one run lasts about
10 s; three runs per point, 10 s rest between runs, best kept. One `cudaDeviceSynchronize`
before and after the timed loop; MLUPS uses owned cells. ms/step = owned cells / MLUPS.

| blocks | split | MLUPS | vs 1 block | ms/step | ghost ratio | allocated |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 x 1 x 1 | 2102.4 | 100% | 0.997 | 4.76% | 2,197,000 |
| 2 | 2 x 1 x 1 | 1985.2 | 94.4% | 1.056 | 6.37% | 2,230,800 |
| 4 | 2 x 2 x 1 | 1874.2 | 89.1% | 1.119 | 8.01% | 2,265,120 |
| 8 | 2 x 2 x 2 | 1515.9 | 72.1% | 1.383 | 9.67% | 2,299,968 |

The ratio is against the 1-block run, not `no-comm`, so it includes the extra per-block
collision launches, the rotation launch and the fused halo. It is not comparable with the 2-D
`device-local / no-comm` ratio above. The 1-block ghost ratio is the boundary layer, not an
inter-block exchange.

Before and after the 2026-12-10 change to the step (same session, the two builds alternating,
best of three):

| blocks | before | after | change |
| ---: | ---: | ---: | ---: |
| 1 | 2104.3 | 2102.4 | -0.1% |
| 2 | 1956.3 | 1985.2 | +1.5% |
| 4 | 1811.5 | 1874.2 | +3.5% |
| 8 | 1367.5 | 1515.9 | +10.9% |

Where the step goes at 8 blocks. The three launches were timed separately in a throwaway harness
(not in the repository; see §2), same case; "before" is the step as it was before the 2026-12-10
change:

| launch | before | after |
|---|---:|---:|
| collision, one launch per block | 1.09 | not re-timed (unchanged code) |
| rotation | 0.054, one launch per block | 0.007, one launch for every block |
| halo | 0.41, one direction per thread | 0.29, all q directions per thread |

- The fused halo, not the collision launches, is what the block count costs: of the 0.53 ms that
  8 blocks added to the 1-block step, 0.41 was the halo. Collision alone is 1.09 ms against
  0.996 ms for the whole 1-block step, about the 9.7% of extra ghost cells.
- Two candidates for the remaining gap were measured and not taken. One collision launch for all
  blocks saves 0.045 ms (3%) and needs equal-sized blocks; one stream per block is slower than the
  single stream (1.58 vs 1.52 ms/step for the whole step).
- The halo mapping is chosen by pair count, because neither direction count wins everywhere: at
  1,536 pairs (2-D 512 x 256, 4 blocks) one direction per thread is faster (1402 vs 1312 MLUPS),
  at 32,768 pairs (3-D 128^3, 2 blocks) and above all q per thread is (1983.8 vs 1960.3, 1874.2 vs
  1831.3, 1515.9 vs 1392.1 MLUPS). The switch sits at 8,192 pairs; nothing between 1,536 and
  32,768 was measured.
- For throughput, one block is best; 2-4 blocks cost 6-11%; 8 blocks cost 28%.

## 2. Not measured

- No second GPU and no multi-rank transport; no MPI in this path.
- No AMR, free-surface or CA multi-block halo: the fused table covers the POP lattice only.
- The 3-D curve covers 1/2/4/8 blocks only; no 16/32/64 and no FP16 3-D point. The 4-block
  split is 2 x 2 x 1 and the 8-block 2 x 2 x 2, so 4 -> 8 changes block count and topology
  together.
- The launch split in §1.1 comes from a scratch harness that times the collision, rotation and
  halo launches of the step separately. It is not in the repository, so those three rows cannot
  be reproduced from this tree; the whole-step rows can.
- The halo-mapping crossover is bracketed, not located (§1.1).
- No hardware counters: `ncu` fails with `ERR_NVGPUCTRPERM` on this host; `nsys` reports no CUDA
  kernel data under this WSL2 setup. The numbers are wall-clock only.
- Static block set only. A block/field rebuild needs the full manager rebuild gate; the halo
  table is generation-stamped and invalidated in `Init()`, but that sequence is not benchmarked.

## 3. Reproduce

```bash
cd tests/cuda/device_halo
make
./device_halo.exe all                  # local + lifetime correctness
./device_halo.exe bench                # 128 x 128 and 512 x 256
FLB_DEVICE_HALO_SKIP=1 ./device_halo.exe local   # must fail
make clean && make FP16=1 && ./device_halo.exe all
```

### 3-D block-count curve

```bash
cd benchmarks/cavity3d_cu
make
# cavity3d.ini:
#   Ni = Nj = Nk = 128, Kine_Visc = 0.02
#   block_num = 1 / 2 / 4 / 8
#   TotalStep = 10000 / 9400 / 8700 / 6700
#   OutputStep = 200000
./cavity3d.exe
```

The program does the 10 warm-up steps. Run each point three times with 10 s between runs and
keep the best. The final `profile_gpu.txt` write is outside the timed loop.
