# cancon scaling results, 2026-11 (GCC 9.3.0)

Snapshot of the 1/2/4-node strong-scaling curves and the ~1M-cells/rank weak-scaling curve. Raw
job outputs are in this directory; the tables are derived from the CSVs. No numeric code changed
for these runs. This directory is the GCC 9.3.0 baseline; the GCC 13.3.0 campaign is separate and
not comparable point for point.

## Hardware and toolchain

- `cancon.hpccube.com`, Slurm 22.05.8, partition `kshctest`; Hygon C86 7185, 32 cores per node,
  SMT off, 126,500 MB RAM. InfiniBand `mlx5_0`, forced with `UCX_NET_DEVICES=mlx5_0:1`.
- GCC 9.3.0, OpenMPI 4.1.5 (HPC-X 2.11.0, UCX 1.13.0). Modules: `compiler/gcc/9.3.0` then
  `mpi/openmpi/gcc-9.3.0/4.1.5` (the login default GCC 7.3.1 has no `<filesystem>`).
- Build flags (`benchmarks/scaling/3d`): `-O3 -march=native -mtune=native -fopenmp
  -DFLOAT_TYPE=double -DMPI_ENABLED -std=c++17 -flto -DXCORE_ENABLED`.
- The cluster default lists four `mlx5` devices, which triggers a UCX UD endpoint timeout in
  `MPI_Reduce` during `BlockGeometry3D` construction on multi-node runs. `TRANSPORT=ib` pins
  `mlx5_0:1`; TCP and single-device IB reproduce the checksums. Job `128289046` is excluded.

## Method

- Engine: `benchmarks/scaling/3d`, full loop `ApplyCellDynamics -> Stream ->
  NormalFullCommunicate`, built `-O3`.
- One run = 10 warm-up steps + 3 timed repetitions; `[result] best=` is the best repetition, and
  `scaling.sh` repeats the executable `REPS` times and keeps the best.
- MLUPS = `owned_global * steps / best_s / 1e6` (global non-void owned cells, aggregate, from the binary's `[metric]` line). Efficiency is
  relative to the 1-node point (`BASE_RANKS=32`), not `np=1`.
- Strong: `N=256` with 20 steps / `REPS=2`; `N=512` with 10 steps / `REPS=1`. Weak: RCB only,
  `N = cbrt(ranks * 1e6)`; 10 steps / `REPS=1`.
- 3 nodes is not run: `RCBOptimization` requires a power-of-two rank count and the block grid
  cannot split 96 evenly.

| Job | Run | Nodes | Elapsed |
|---|---|---|---|
| `128381930` | strong N=256 | 4 | 3:42 |
| `128463906` | strong N=512 | 4 | 3:48 |
| `128539398` | weak 1M/rank | 4 | 1:16 |

All used `--exclusive`, 32 ranks/node.

## Strong scaling, N=256

RCB (one compact block per rank):

| nodes | ranks | cells/rank | MLUPS | eff | comm% | collide% |
|---|---|---|---|---|---|---|
| 1 | 32 | 524,288 | 156.41 | 100.0 | 19.2 | 80.8 |
| 2 | 64 | 262,144 | 284.26 | 90.9 | 26.5 | 73.5 |
| 4 | 128 | 131,072 | 550.71 | 88.0 | 34.5 | 65.5 |

Blocks (8^3 = 512 blocks, edge 32):

| nodes | ranks | cells/rank | MLUPS | eff | comm% | collide% |
|---|---|---|---|---|---|---|
| 1 | 32 | 524,288 | 105.21 | 100.0 | 40.7 | 59.3 |
| 2 | 64 | 262,144 | 218.23 | 103.7 | 42.1 | 57.9 |
| 4 | 128 | 131,072 | 430.79 | 102.4 | 42.7 | 57.3 |

The `>100%` blocks efficiency is a small-size/cache effect; compare with N=512.

## Strong scaling, N=512

RCB:

| nodes | ranks | cells/rank | MLUPS | eff | comm% | collide% |
|---|---|---|---|---|---|---|
| 1 | 32 | 4,194,304 | 177.64 | 100.0 | 9.8 | 90.2 |
| 2 | 64 | 2,097,152 | 331.67 | 93.4 | 14.0 | 86.0 |
| 4 | 128 | 1,048,576 | 633.13 | 89.1 | 19.9 | 80.1 |

Blocks (edge 64):

| nodes | ranks | cells/rank | MLUPS | eff | comm% | collide% |
|---|---|---|---|---|---|---|
| 1 | 32 | 4,194,304 | 140.95 | 100.0 | 25.9 | 74.1 |
| 2 | 64 | 2,097,152 | 278.19 | 98.7 | 15.4 | 84.6 |
| 4 | 128 | 1,048,576 | 548.12 | 97.2 | 27.1 | 72.9 |

At 128 ranks, N=256 -> N=512 raises RCB throughput by 15.0% and lowers its comm share from 34.5%
to 19.9%; blocks rises 27.2% and comm falls 42.7% to 27.1%. RCB is faster in absolute terms at
every point, but blocks has the higher relative efficiency because its 1-node baseline is slower.

## Weak scaling, ~1M cells/rank

RCB, `N=317/400/504`:

| nodes | ranks | N | cells/rank | MLUPS | weak eff | MLUPS/rank | comm% |
|---|---|---|---|---|---|---|---|
| 1 | 32 | 317 | 995,469 | 163.48 | 100.0 | 5.109 | 13.9 |
| 2 | 64 | 400 | 1,000,000 | 303.75 | 92.9 | 4.746 | 19.1 |
| 4 | 128 | 504 | 1,000,188 | 637.67 | 97.5 | 4.982 | 17.7 |

`weak eff = (MLUPS(np) / MLUPS(32)) / (np/32)`. The 64-rank point is ~7% low, but the GCC 13.3.0
campaign repeated this curve three times and read 96.2/97.6/96.3% there, so the dip does not
reproduce. The 128-rank per-rank throughput (4.982) agrees with the N=512 strong run
(633.13/128 = 4.946).

## Caveats

- N=256 at 128 ranks is too small for an asymptotic curve (131k cells/rank, comm 35–43%); use
  N=512 for the load-appropriate curve.
- Efficiency is relative to each decomposition's own 1-node point. Blocks looks more efficient
  while RCB is faster in absolute MLUPS; report both.
- N=512 and weak use one external repeat (`REPS=1`); the executable still takes the best of 3
  internal repetitions. N=256 uses `REPS=2`.
- Only 1/2/4 nodes are representable at this domain; 3/5/6/7 nodes are blocked by the
  power-of-two RCB requirement and the 512/96 split. 8 nodes is representable if the CPU quota is
  raised.
- The weak CSV uses the corrected driver formula in `benchmarks/scaling/slurm/run_weak.sbatch`;
  the original job stdout remains under `logs/` for audit.
- No MPI+OpenMP measurements.

## Files and reproduce

CSVs: `strong_N256_j128381930_{rcb,blocks}.csv`,
`strong_N512_j128463906_{rcb,blocks}.csv`, `weak_j128539398_corrected.csv`; `logs/` holds
the job stdout. Drivers: `benchmarks/scaling/scaling.sh` (`BASE_RANKS` overrides the 100% point),
`benchmarks/scaling/slurm/{env.sh,run_scaling.sbatch,run_weak.sbatch,run_matrix.sbatch}`.

Reproduce on cancon (`run_scaling.sbatch` now defaults to `#SBATCH -N 1` and an `np=1`
start via `START_RANK=1`; `-N 4 --ntasks-per-node=32` plus `START_RANK=32` restores the old 4-node
`run_multinode.sbatch` 32/64/128-rank points, and `DECOMP=both` writes separate RCB and
blocks CSVs):

```bash
cd ~/FreeLB
export GCC_VER=9.3.0
source benchmarks/scaling/slurm/env.sh
DECOMP=both N=256 B=8 STEPS=20 REPS=2 START_RANK=32 \
  sbatch -N 4 --ntasks-per-node=32 benchmarks/scaling/slurm/run_scaling.sbatch
DECOMP=both N=512 B=8 STEPS=10 REPS=1 START_RANK=32 \
  sbatch -N 4 --ntasks-per-node=32 benchmarks/scaling/slurm/run_scaling.sbatch
sbatch benchmarks/scaling/slurm/run_weak.sbatch
```

Both `run_scaling.sbatch` (for RCB) and `run_weak.sbatch` skip points whose rank count is
not a power of two; `run_weak.sbatch` pins `#SBATCH -N 4` and 32 ranks/node. Historical jobs
`128381930`/`128463906` ran the former `run_multinode.sbatch` and `128539398` ran
`run_weak.sbatch`.
