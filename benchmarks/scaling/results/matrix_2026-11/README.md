# cancon campaign, 2026-11: GCC 13.3.0, weak repeats

The second cancon campaign. It differs from `cancon_2026-11/` in the
toolchain: GCC 13.3.0, the version the workstation runs. The earlier directory
stays as the GCC 9.3.0 baseline; the two are not comparable point for point.

## Hardware

- `cancon.hpccube.com`, Slurm 22.05.8, partition `kshctest`.
- Hygon C86 7185, 32 cores per node, SMT off, 126,500 MB. Login nodes are the
  same model, so `-march=native` from a login build is valid on compute nodes.
- Every job ran on 4 nodes x 32 ranks (`--exclusive`). 32 ranks occupies one
  node under OpenMPI's default slot mapping, so 32/64/128 ranks are 1/2/4 nodes.
- InfiniBand `mlx5_0`; `UCX_NET_DEVICES=mlx5_0:1` is forced by the drivers.

## Toolchain

```bash
module purge
module load mpi/openmpi/gcc-9.3.0/4.1.5   # must precede the compiler module
module load compiler/gcc/13.3.0
```

- OpenMPI 4.1.5 is the cluster's GCC 9.3.0 build; `mpicxx` calls whatever `g++`
  is in PATH, so only our own code is compiled with 13.3.0.
- Both engines: `-O3 -march=native -mtune=native -DFLOAT_TYPE=double
  -DMPI_ENABLED -std=c++17 -flto`, one thread per rank.
- Each CSV header records `scalar=<sizeof(FLOAT)>` and `cc=<compiler>` read from
  the binary itself (`--describe`): `scalar=8` is double, `4` is float, `-` is
  the hidden benchmark, which has no `--describe`.

## Jobs

| job | driver | files |
|---|---|---|
| 128765410 | `run_weak_soak.sbatch` | `weak_sweep{1,2,3}_j128765410.csv` |

## Weak scaling: three sweeps, ~1M cells/rank

RCB, N=317/400/504, 10 steps per point, three independent sweeps in one
allocation.

| ranks | N | MLUPS (s1 / s2 / s3) | mean | mean per rank | weak eff (s1 / s2 / s3) |
|---|---|---|---|---|---|
| 32 | 317 | 178.56 / 175.77 / 176.85 | 177.06 | 5.533 | 100 / 100 / 100 |
| 64 | 400 | 343.61 / 342.98 / 340.72 | 342.43 | 5.351 | 96.2 / 97.6 / 96.3 |
| 128 | 504 | 672.25 / 678.42 / 679.82 | 676.83 | 5.288 | 94.1 / 96.5 / 96.1 |

- The 64-rank dip recorded in `cancon_2026-11/` (92.9%) does not reproduce:
  three sweeps give 96.2, 97.6, 96.3. The 128-rank point is now the low one.
- Per-rank throughput is 5-13% above the GCC 9.3.0 curve (5.11 / 4.75 / 4.98
  MLUPS per rank become 5.53 / 5.35 / 5.29), which is also why the relative
  efficiency can fall while the absolute number rises.

## Fabric soak

128 ranks, N=512, 1000 steps, three internal repetitions: best 201.28 s,
666.82 MLUPS, 10.5 minutes, no transport error. The committed jobs had run at
most 3:48, and this fabric drops a UD endpoint under sustained load when UCX is
left with its four-device default, so this is the evidence that pinning
`mlx5_0:1` holds.

