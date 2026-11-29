# cancon scaling results, 2026-11

Review snapshot of the 1/2/4-node strong-scaling curves and the 1M-cells/rank
weak-scaling curve on cancon. Raw job outputs are in this directory; the tables
below are derived from the CSVs. No numeric code was changed for these runs.

## Hardware

- Cluster: `cancon.hpccube.com`, Slurm 22.05.8, partition `kshctest`.
- Compute node: Hygon C86 7185, 32 cores per node, SMT off
  (`ThreadsPerCore=1`), 126,500 MB RAM. `scontrol` reports 4 sockets x 8 cores;
  `lscpu` in the job reports 1 socket x 32 cores, 1 thread/core.
- Network: InfiniBand `mlx5_0` (four mlx5 devices are visible). The runs use
  `UCX_NET_DEVICES=mlx5_0:1`.
- The 4-node jobs used 32 ranks per node (128 ranks total). Login and compute
  nodes are the same CPU model, so the login-node build with `-march=native`
  is valid on the compute nodes.

## Runtime

- GCC 9.3.0; OpenMPI 4.1.5 (HPC-X 2.11.0, UCX 1.13.0), built with Slurm/PMIx.
- Modules used:

  ```bash
  module use /public/software/modules
  module purge
  module load compiler/gcc/9.3.0
  module load mpi/openmpi/gcc-9.3.0/4.1.5
  ```

  The login default is GCC 7.3.1, whose libstdc++ has no `<filesystem>`.

- Build flags (`benchmarks/scaling/3d`):

  ```text
  -O3 -march=native -mtune=native -fopenmp -DFLOAT_TYPE=double
  -DMPI_ENABLED -std=c++17 -flto -fno-diagnostics-show-template-tree
  -DXCORE_ENABLED
  ```

  `src/xcore` was built; the xcore pool allocator is enabled.

- Transport workaround: `TRANSPORT=ib` sets `UCX_NET_DEVICES=mlx5_0:1`. The
  cluster default lists `mlx5_0:1,mlx5_1:1,mlx5_2:1,mlx5_3:1`, which triggers a
  UCX UD endpoint timeout in `MPI_Reduce` during `BlockGeometry3D` construction
  on multi-node runs. TCP and IB with the single device both reproduce the
  checksums. The failed job `128289046` is excluded.

## Method

- Engine: `benchmarks/scaling/3d`, full loop
  `ApplyCellDynamics -> Stream -> NormalFullCommunicate`, built `-O3`.
- One run = 10 warm-up steps + 3 timed repetitions of `steps`; the printed
  `[result] best=` is the best timed repetition. `scaling.sh` repeats the whole
  executable `REPS` times and keeps the best.
- MLUPS = `rank-0 Base CellNum * steps / best / 1e6` (owned cells, aggregate).
- Efficiency is relative to the 1-node point (`BASE_RANKS=32`), not to `np=1`.
- Strong: `N=256` with 20 steps / `REPS=2`; `N=512` with 10 steps / `REPS=1`.
- Weak: RCB only; `N = cbrt(ranks * 1e6)` gives `N=317, 400, 504` for
  32/64/128 ranks, all ~1M cells/rank. 10 steps, `REPS=1`.
- 3 nodes is not run: `RCBOptimization` requires a power-of-two rank count
  (96 exits with `ProcNum must be power of 2`), and the 512-block grid cannot
  split 96 evenly.

## Jobs

| Job | Run | Nodes | Elapsed | Node list |
|---|---|---|---|---|
| `128381930` | strong N=256 | 4 | 3:42 | a02r3n07, a08r1n03, i20r2n15, j05r4n07 |
| `128463906` | strong N=512 | 4 | 3:48 | a08r1n14, i16r1n04, i16r1n13, i16r1n14 |
| `128539398` | weak 1M/rank | 4 | 1:16 | a13r3n04, a18r1n11, a18r4n19, h17r2n12 |

All used `--exclusive`, 32 ranks/node, `TRANSPORT=ib`.

## Strong scaling, N=256

RCB (one compact block per rank):

| nodes | ranks | cells/rank | MLUPS | eff | comm% | collide% |
|---|---|---|---|---|---|---|
| 1 | 32 | 524,288 | 156.41 | 100.0 | 19.2 | 80.8 |
| 2 | 64 | 262,144 | 284.26 | 90.9 | 26.5 | 73.5 |
| 4 | 128 | 131,072 | 550.71 | 88.0 | 34.5 | 65.5 |

blocks (8^3 = 512 blocks, edge 32):

| nodes | ranks | cells/rank | MLUPS | eff | comm% | collide% |
|---|---|---|---|---|---|---|
| 1 | 32 | 524,288 | 105.21 | 100.0 | 40.7 | 59.3 |
| 2 | 64 | 262,144 | 218.23 | 103.7 | 42.1 | 57.9 |
| 4 | 128 | 131,072 | 430.79 | 102.4 | 42.7 | 57.3 |

The `>100%` blocks efficiency is a small-size/cache effect; see N=512 below.

## Strong scaling, N=512

RCB:

| nodes | ranks | cells/rank | MLUPS | eff | comm% | collide% |
|---|---|---|---|---|---|---|
| 1 | 32 | 4,194,304 | 177.64 | 100.0 | 9.8 | 90.2 |
| 2 | 64 | 2,097,152 | 331.67 | 93.4 | 14.0 | 86.0 |
| 4 | 128 | 1,048,576 | 633.13 | 89.1 | 19.9 | 80.1 |

blocks (edge 64):

| nodes | ranks | cells/rank | MLUPS | eff | comm% | collide% |
|---|---|---|---|---|---|---|
| 1 | 32 | 4,194,304 | 140.95 | 100.0 | 25.9 | 74.1 |
| 2 | 64 | 2,097,152 | 278.19 | 98.7 | 15.4 | 84.6 |
| 4 | 128 | 1,048,576 | 548.12 | 97.2 | 27.1 | 72.9 |

At 128 ranks, going from N=256 to N=512 raises RCB throughput by 15.0% and
lowers its comm share from 34.5% to 19.9%; blocks rises 27.2% and comm falls
42.7% to 27.1%. RCB is faster in absolute terms at every point, but blocks has
the higher relative efficiency because its 1-node baseline is slower.

## Weak scaling, ~1M cells/rank

RCB, `N=317/400/504`, 1/2/4 nodes:

| nodes | ranks | N | cells/rank | MLUPS | weak eff | MLUPS/rank | comm% |
|---|---|---|---|---|---|---|---|
| 1 | 32 | 317 | 995,469 | 163.48 | 100.0 | 5.109 | 13.9 |
| 2 | 64 | 400 | 1,000,000 | 303.75 | 92.9 | 4.746 | 19.1 |
| 4 | 128 | 504 | 1,000,188 | 637.67 | 97.5 | 4.982 | 17.7 |

`weak eff = (MLUPS(np) / MLUPS(32)) / (np/32)`. The 64-rank point is ~7% low,
but the GCC 13.3.0 campaign repeated this curve three times and read
96.2/97.6/96.3% there, so the dip does not reproduce (`../cancon_2026-11_gcc13.3/`).
The 128-rank per-rank throughput (4.982) agrees with the N=512 strong run
(633.13/128 = 4.946).

## Caveats

- N=256 at 128 ranks is too small for an asymptotic curve (131k cells/rank,
  comm 35-43%). Use N=512 for the load-appropriate curve; N=256 is kept as a
  small-size comparison.
- Efficiency is relative to each decomposition's own 1-node point. Blocks
  looks more efficient while RCB is faster in absolute MLUPS; report both.
- N=512 and weak use one external repeat (`REPS=1`); the executable still
  takes the best of 3 internal repetitions. N=256 uses `REPS=2`.
- Only 1/2/4 nodes are representable at this domain. 3 nodes is blocked by the
  power-of-two RCB requirement and the 512/96 block split; 5/6/7 are blocked
  the same way. 8 nodes (256 ranks) is representable if the 128-CPU account
  quota is raised.
- `weak_j128539398_raw.csv` keeps the original output, but its
  `weak_efficiency` column is the aggregate speedup (185.8, 390.1). Use
  `weak_j128539398_corrected.csv` for efficiency. The driver's formula is
  fixed in `benchmarks/scaling/slurm/run_weak.sbatch`.
- No MPI+OpenMP measurements are included.

## Files

- `strong_N256_j128381930_rcb.csv`, `strong_N256_j128381930_blocks.csv`
- `strong_N512_j128463906_rcb.csv`, `strong_N512_j128463906_blocks.csv`
- `weak_j128539398_raw.csv`, `weak_j128539398_corrected.csv`
- `logs/` - the three job stdout files

The drivers are committed with this directory:

- `benchmarks/scaling/scaling.sh` (the `BASE_RANKS` override makes the 100% point
  the 32-rank run instead of np=1)
- `benchmarks/scaling/slurm/env.sh`
- `benchmarks/scaling/slurm/run_multinode.sbatch`
- `benchmarks/scaling/slurm/run_weak.sbatch`
- `benchmarks/scaling/slurm/run_scaling.sbatch`, `benchmarks/scaling/slurm/run_portal.sh`

## Jobs

All three ran on 4 nodes x 32 ranks/node (`--exclusive`).

| job | driver | N | steps | reps | outputs |
|---|---|---|---|---|---|
| 128381930 | `run_multinode.sbatch` | 256 | 20 | 2 | `strong_N256_*` |
| 128463906 | `run_multinode.sbatch` | 512 | 10 | 1 | `strong_N512_*` |
| 128539398 | `run_weak.sbatch` | cbrt(1e6)* | 10 | 1 | `weak_*` |

`*` each weak point picks N for 1e6 cells/rank (317, 400, 504).

The strong drivers name their output `cancon_3d_{rcb,blocks}_4n_j<jobid>.csv` and
the weak driver `cancon_3d_weak_4n_j<jobid>.csv`; the CSVs here are those runs
renamed so the domain and job id sit in the file name.

## Reproduce

```bash
cd ~/FreeLB
source benchmarks/scaling/slurm/env.sh

# 128381930: strong N=256, RCB and blocks
N=256 STEPS=20 REPS=2 sbatch benchmarks/scaling/slurm/run_multinode.sbatch

# 128463906: strong N=512, RCB and blocks
N=512 STEPS=10 REPS=1 sbatch benchmarks/scaling/slurm/run_multinode.sbatch

# 128539398: weak, ~1M cells/rank, RCB
sbatch benchmarks/scaling/slurm/run_weak.sbatch
```

The `#SBATCH` headers pin 4 nodes and 32 ranks/node, so the three commands above
reproduce the same placements without `--nodes`. `run_multinode.sbatch` skips
RCB points whose rank count is not a power of two; `run_weak.sbatch` does the
same.
