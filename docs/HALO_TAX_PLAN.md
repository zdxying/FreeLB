# Halo tax: can it be removed?

Status: closed 2026-11-14 — S0/S0.5 refuted the premise; do not implement S1/S2 as specified (see §7) | Updated: 2026-11-14 | Target: decide whether the same-rank halo tax can be removed, and at what cost
Exit condition: met — S0 and S0.5 are measured, the plan is closed with the reason in §7.

## 0. The measured problem

One rank, 128^3, no MPI, only the block count changes (`docs/PERF.md` §2.1):

| blocks | block edge | MLUPS | comm % |
| --- | --- | --- | --- |
| 1 | 128 | 26.56 | 0.0 |
| 8 | 64 | 21.69 | 15.1 |
| 64 | 32 | 16.33 | 29.0 |
| 512 | 16 | 11.79 | 38.0 |

The tax tracks `(E+2)^3/E^3 - 1 ≈ 6/E`: 9.7% at E=64, 20.5% at E=32, 42.4% at E=16. It is **zero
when a rank owns one block**, which is the best configuration in `docs/PERF.md` §2 (RCB).

**Before any work: check whether the target workloads ever have many blocks per rank.** The
examples build their blocks from `AdaptiveOptimization` (splits per rank) or
`GeoHelper.CreateBlocks` + `LoadBalancing`; if the intended runs are one block per rank, this plan
is a solution to a benchmark artefact and should be closed here.

## 1. Two mechanisms, and why they are coupled

**(a) The halo is collided.** `ApplyCellDynamics` iterates `getVoxNum()`, which is `getN()` — the
allocated block *including* the one-cell overlap. Those cells are collided every step. For cells
that a neighbour supplies, the copy then overwrites the result before anything reads it.

**(b) The copy moves all `q` populations per link**, while the interior consumes only the
populations whose stencil points outward through that face — five of nineteen for D3Q19. The
partial path already computes exactly that subset (`getCommPopDir`), and
`docs/INTP_COMM_OVERFLOW_BUG.md` §18 records why it is not usable today: the halo is collided, so
the unrefreshed slots are *collided* values that the cyclic rotation later carries into positions
the interior reads.

The coupling is the point: **(b) is only safe after (a)**, and both the same-rank copy and the
remote pack/unpack would benefit from (b).

## 2. What must stay true

- Extended cells that belong to the domain but lie outside this block (walls, voids at the domain
  boundary) keep their tasks; only cells a *neighbour supplies* may be skipped. That set is
  already known: the union of `Comm.Comms[].SendRecvCells` receive cells.
- The copy must deliver the neighbour's post-collision values for the populations the interior
  reads.
- Every stage keeps the checksum bit-identical: the full-loop benchmark's `[checksum]` and
  `tests/regression/cavity2d`.

## 3. Stages

**S0 — prove the waste (0.5 day, bench only).** In the benchmark, after the exchange, poison every
receive cell (the union of the communicators' receive cells) with NaN and run. If the checksum is
still bit-identical, those cells' collision results are provably unused for the rest of the step,
and (a) is confirmed without touching `src/`. Then count: receive cells versus allocated cells
gives the wasted-collision share directly.

Kill criterion: if the receive cells are under ~5% of the allocated cells, skip S1.

**S0.5 — is the outward subset even closed? (1 day, test only).** Before paying for S1, settle
its precondition in isolation: a small test with a collided interior and an *un-collided* halo,
advanced N steps with a full copy, then repeated with the outward subset. If the two diverge, S2 is
dead and the plan stops here — S1's 14% alone does not justify touching the hot loop.

**S1 — collide only the cells that survive (3-4 days).** Iterate the owned cells plus the
boundary-facing overlap cells. Note the cost this hides: owned cells are *not* a contiguous range
in the `(E+2)^3` layout, so the flat `for id < voxNum` becomes either a 3D loop with an x-inner
run (preferred: the inner run stays contiguous) or a flat loop with a per-cell bounds test. Either
way it touches the hottest loop in the solver.

Kill criterion, measured at one block per rank (where the tax is zero): if the new loop costs more
than 2% of the step, stop — it would be a pure loss in the recommended configuration.

**S2 — copy only the outward populations (2-3 days).** With the halo a pure receive buffer,
replace the `q` populations per link with `getCommPopDir(Direction)` in three places: the
same-rank copy (`normalFullCommunicate`), the remote pack/unpack (`packFullSend`/`unpackFullRecv`)
and the hidden step. The remote side is where the money is at scale: comm is 36% of the step at
eight ranks, against 29% at 64 blocks on one rank.

This is also **the fix for the documented partial-exchange defect**, not only an optimisation: the
defect exists because the halo is collided. That changes the motivation from "speed" to
"correctness + speed", and it is the main reason S2 is worth doing even if S1 is skipped.

Gate: bit-identical checksum; `block/normal_comm_correctness --strict` (record the count, red by
construction); `block/plain_comm_mpi`, `block/refblock`, `block/amr_comm`, `block/comm_index`,
`block/checkpoint_decomp`, `feature/hidden_comm`.

**S3 — measure.** Re-run the §2.1 sweep and one multi-block MPI sweep, same four block counts, and
report MLUPS and comm%.

## 4. Expected payoff

At E=32 (64 blocks): the copy is 29% of the step and the outward subset is 5/19 of its volume, so
S2 predicts ~8% (a 21-point gain). The wasted collision is 20.5% of the collision time (71% of the
step), so S1 predicts ~14%. Together ~35% at 64 blocks, ~17% at E=64, **zero at one block per
rank** — which is why S1 carries the 2% regression gate.

## 5. Rejected

- **Run-based copy.** Tried and measured: sorting the pair list and copying contiguous runs left
  comm% unchanged (15.1 -> 16.5 at 8 blocks, 29.0 -> 30.4 at 64, 38.0 -> 39.4 at 512). Only four of
  six faces are row-contiguous and the pair list is cache-resident in situ; the tax is volume, not
  copy technique.
- **Halo aliasing.** No copy at all, but the mapping must be rebuilt per step (the cyclic rotation
  changes the base), the accessor becomes indirect for the boundary layer, and the CUDA mirror
  assumes one contiguous array per block.
- **Fewer blocks.** Conflicts with decomposition granularity; it is the thing the tax punishes.

## 6. Risks

- **AMR.** Sub-cycled levels have different shells and a different copy cadence, and the
  average/interpolation links (`AverComm`/`IntpComm`) have their own encodings, so S2's subset
  covers only the same-level links. S1's mask is per level.
- **GPU.** The CUDA path iterates cells as well; a CPU-only change leaves the paths divergent.
  Mirror it or record the divergence where `docs/ARCHITECTURE.md` §6 will see it.
- **The subset may not be closed at all.** If S2 fails the checksum after S1, the answer is a full
  refresh every k steps, which changes the design; the plan stops there.

## 7. Result (2026-11-14): closed, the premise does not hold

S0 and S0.5 were run on one rank at 128^3 (D3Q19, double, 50 steps, 10 warm-up). The
implementation they were meant to justify was **not** done: the first gate already shows that
skipping the halo collision changes the result, so S1/S2 cannot meet this plan's exit condition
(bit-identical checksum).

**S0 (waste).** The neighbour-supplied receive cells are 4.34% of allocated cells at E=64 and
12.28% at E=32 (14.73% of owned); at E=32 an interior block is exactly `(E+2)^3-E^3`. Poisoning
every receive cell's populations with NaN after the exchange does **not** leave the checksum
unchanged: the NaN reaches the owned interior (97.8% of block 0's owned populations at E=64, 95.7%
at E=32). The cause is the loop order, not a corner-case bug: `Stream()` is a pointer rotation of
each field, so the collision result written at a halo cell is read one cell inward by the adjacent
owned cell; `NormalFullCommunicate()` then overwrites the halo cell afterwards, in the slot the
rotation has already vacated. §1(a) has copy and collision in the wrong order for
`ApplyCellDynamics -> Stream -> NormalFullCommunicate`. Poisoning the collision result instead,
before `Stream()`, gives the same divergence.

**S0.5 (closure).** In `tests/feature/halo_subset` (3D 32^3, 2x2x2, D3Q19; 2D 64^2, 2x2, D2Q9):

- full loop order `collide -> Stream -> copy`: skipping the receive cells' collision (S1) already
  differs from the current path at **step 1** (3D: 26,996 populations, max abs 3.3e-2; 2D: 744);
  with the halo no longer collided, the outward subset (S2) differs from the full copy at
  **step 3** (3D: 23,819; 2D: 711).
- diagnostic order `Stream -> collide -> copy`: S1 is bit-identical over 50 steps in both
  dimensions. S1 is therefore valid **only** under the hidden schedule, which measured 13-21%
  slower than the full loop on one node in the -O2 build those numbers came from
  (`docs/PERF.md` §2.2), so it is not an optimisation of the tax measured in §0.
- S2 fails under both orders. The control (collide-all + partial copy, i.e. today's
  `NormalCommunicate`) is bit-identical in 2D over 50 steps and differs by 1e-17 at step 23 in 3D,
  matching the recorded partial-exchange defect (`docs/INTP_COMM_OVERFLOW_BUG.md` §18). The subset
  copy is not a fix for that defect either.
- S1 is **Full-only**. The extra pair (3) vs (4) — skip the receive collision, keep today's partial
  copy — is not bit-identical under either order: plain order differs at step 1, hidden order at
  step 3 (3D ndiff=25484, 2D 728). Only the full copy at the end of the step rewrites every
  population before the next `Stream`, so only `CommMode::Full` may skip those cells.

**S1 for the hidden/Full path (implemented).** The hidden step's default `CommMode` is `Full`, and
that is what every example and benchmark uses. `_collideLastFull` is `_collideLast` minus the
receive cells of the full exchange (odd `Comm.Comms[].SendRecvCells` entries for same-rank links,
`MPIComm.Recvs[].Cells` for remote links); `ApplyCellDynamicsWithHiddenCommLast` selects it only
for `Full`, so `Partial` and `All` keep today's cell set. The list is chosen once per block per
step, not per cell. The precondition is the one measured above: the exchange must write every q
of those cells before the next stream; a partial copy does not. This saves the collision of the
cells the full halo copy makes dead, without touching the copy or the stream.

Gates: `feature/hidden_comm` 140 checks, `block/plain_comm_mpi` 1080, `block/refblock` 2,
`block/amr_comm` 575, `block/comm_index` 57, `block/checkpoint_decomp` 47, `regression/cavity2d`
3, `feature/halo_subset` 10 — all green; `make test-cpu` 47 passed / 0 failed / 4 CUDA-skipped.
`normal_comm_correctness --strict` stays red with the three pre-existing partial-copy issues
(2x1, 1x2, 6x6), which is the documented §18 defect. `tools/check_headers.sh` reports only its
recorded `utils/cuda_device.h` baseline. Limitation: `amr_comm` exercises the plain full path,
not the hidden step, so hidden/Full on refined geometry has no numerical gate. Cross-level
Intp/Aver cells are not in `_collideLastFull` and keep colliding; only the same-level
full-exchange receive cells are skipped.

Effect (128^3, 50 steps, 20 warm-up, base and new binaries interleaved, best of 3; hidden engine,
per-rank allocated-cell MLUPS at -O2 with `_HIDDEN_PROFILE`):

| ranks | E | base | new | gain |
| --- | --- | --- | --- | --- |
| 1 | 64 | 10.17 | 10.43 | +2.6% |
| 1 | 32 | 9.29 | 10.23 | **+10.1%** |
| 8 | 64 | 3.83 | 4.06 | +6.0% |
| 8 | 32 | 2.71 | 2.85 | +5.2% |

The full-loop benchmark's hidden schedule (owned-cell MLUPS, `-O3 -march=native`) gives
19.18 -> 19.69 at np=1/E=64 (+2.7%), 14.35 -> 15.59 at np=1/E=32 (+8.6%), and 19.53 -> 20.39 at
np=4/E=32 (+4.4%). The gain tracks the receive-cell share and the collision share; it applies to
remote receive cells as well, so it does not vanish at one block per rank. The hidden `[checksum]`
is bit-identical between the two binaries at np=1, 2 and 4 for both E=64 and E=32 (6/6).

**Consequence.** Under the full loop (`ApplyCellDynamics -> Stream -> copy`) S1 and S2 are
numerical changes and cannot land bit-identically; the expected 35% at E=32 is not available that
way. Under the hidden order S1 is bit-identical for `CommMode::Full`, which is the default path of
the examples and both communication benchmarks; it saves the receive-cell collision there but does
not change the full-loop tax measured in §0. The remaining lever on the full-loop axis is fewer
blocks per rank (the tax is zero at one block per rank), which is the decomposition question. The
measurement is reproducible through the `poison` / `poisonpost` modes of `benchmarks/scaling/3d`
and the `halo_subset` test (report-only by default, `--strict` gates a future fix).
