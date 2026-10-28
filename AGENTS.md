# AGENTS.md — working on FreeLB

FreeLB is a C++17 LBM solver (single-phase, free surface, CA solidification,
runtime AMR; CPU/OpenMP/MPI and single-GPU CUDA). One author, personal project.
Pre-2026 code is hand-written and is the reference for *structure and
terminology* — do not modernize it unless asked. This file is the reference for
*process*: if a doc, a header or a script already describes a thing, point to it
and do not restate it here — the restatement is the copy that goes stale.

Read this before touching `src/`. If this file and the code disagree, the code
wins for local style; report the mismatch instead of choosing silently.

## 1. Working agreement

- Author: what to build, the acceptance criterion, the trade-offs. Agent: plan,
  code and evidence (quote real command output). Before a non-trivial edit, state
  the plan in at most five lines: which files change, which §10 row you will run.
- Change what the task needs and nothing else: no drive-by refactors, no
  reformatting, no renaming sprees. A genuinely needed new abstraction is fine —
  justify it in the plan. Pruning a doc you are already editing is not a drive-by
  (§11).
- Say what you could not verify. "Not tested" is fine; "should work" is not.
- Code, comments, commit messages and this file in English; `docs/*.md` in
  Chinese, like the rest of the corpus. Talk to the author in Chinese.
- Done means: exercised by a real run (not just compiled), the §10 row run, new
  behaviour covered by a test or checksum, and stale comments/docs updated.

## 2. Where things are

**Simulation assembly** — every example has these types; `examples/cavity2d` is
the reference for the assembly, not for the loop schedule:

```cpp
using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
using CELL   = Cell<T, LatSet, FIELDS>;
using BulkTask = tmp::Key_TypePair<AABBFlag, collision::BGK<...>>;   // flag -> dynamics
using NSTask   = tmp::TaskSelector<tmp::TupleWrapper<...>, std::uint8_t, CELL>;
NSLattice.ApplyCellDynamics<NSTask>(FlagFM);                         // dispatch per cell
```

The schedule is a choice, not part of the shape: `cavity2d` runs the hidden step
in its main loop, `couette2d` the plain sequence above. Per-example call sites:
`docs/INTP_COMM_OVERFLOW_BUG.md` §18.6; why the two are not interchangeable:
`docs/PARTIAL_COMM_PLAN.md` §6.

`BlockLatticeManager` owns the blocks, `BlockFieldManager` owns one field type
across all blocks, `BlockLattice` is one block, `Cell` is one cell view.

| Concern | File |
| --- | --- |
| lattice sets, `c`/`w`/`opp` | `lbm/lattice_set.h` |
| moments, equilibrium, force terms | `lbm/moment.h`, `equilibrium.h`, `force.h` |
| collision schemes (BGK, MRT, LES, force, bounce-back) | `lbm/collision*.h` |
| boundary conditions (bounce-back variants, `anti_pressure`) | `boundary/*.h` |
| free surface, non-Newtonian | `lbm/freeSurface*.h`, `nonNewtonian.h` |
| units ↔ lattice, `BaseConverter` | `lbm/unit_converter.h` |
| cell / field types, POP containers, policies | `data_struct/cell.h`, `field.h`, `pop_policy.h` |
| block managers, comm plans | `data_struct/block_lattice.h`, `field_struct.h` |
| field aliases (`RHO`, `VELOCITY`, `FLAG`, `POP`) | `utils/alias.h` |
| blocks, AABB/shapes, decomposition | `geometry/block_geometry*.h`, `basic_shape*.h` |
| halo exchange, `mpi()` | `parallel/comm_plan.h`, `communicator.h`, `mpi_manager.h` |
| `.ini`, writer families, checkpoint | `io/` |
| CA solidification | `ca/zhu_stefanescu2d.h`, `cazs.h` |
| STL → field | `offLattice/marchingCube.h` |
| metaprogramming (`TypePack`, `TaskSelector`) | `utils/tmp.h` |

**Layering** is one-way: `head.h` and the `utils` leaves, then `data_struct`,
then `geometry`/`boundary`/`lbm`, then the `parallel` glue, then `io`.
`parallel/comm_plan.h` is itself a leaf. No edge points back up: a utility that
only logs on rank 0 includes `utils/mpi_macros.h`, not `parallel/mpi_manager.h`.

**Include what you use.** A header should compile on its own; whether it builds
may not depend on include order elsewhere. Not a thinness rule: a self-contained
header may still pull in a lot; do not move definitions into a `.h` for this.
Exempt: the pure include lists that exist to define order (`freelb.h`,
`geometry/geometry.h`, `lbm/lbm.h`).

`tools/check_headers.sh` sweeps this, plus untracked headers, and fails only
beyond the baseline recorded in the script (which names each exception and why).
A change must not add one; when you fix a baseline entry the script names it —
delete that line, never add one to silence a failure.

## 3. Style

`.clang-format` is Google with `ColumnLimit: 90`. It is not enforced, so match
the file you edit.

| Kind | Form | Example |
| --- | --- | --- |
| type, class, struct | `PascalCase` | `BlockLatticeManager` |
| method | `camelCase` | `getField`, `forEach` |
| manager-level driver | `PascalCase` verb | `ApplyCellDynamics`, `NormalCommunicate` |
| private member | `_camelCase` | `_Fields`, `_Omega` |
| device handle / pointer | `dev_` prefix | `dev_BlockField` |
| macro, config constant | `ALL_CAPS` | `MPI_RANK` |
| file | `snake_case` | `block_lattice.hh` |

- New code follows the table. Do not mass-rename names that predate it.
- A new file gets the license block, a `// filename` line, `#pragma once`, then
  includes spelled from `src/`; header-only is fine for small templates.
  Two-space indent, no tabs.
- Policy template parameter over a runtime `if` in a cell loop, and over a new
  virtual class. Kernel-callable code is `__any__`: no allocation, no
  `std::vector`, no per-cell branch on `Thread_Num`. `LatSet::q/d/cs2` are
  compile-time.
- Comments explain *why*. Design narrative lives in `docs/*_PLAN.md`; link it.
- Errors: `std::cerr` with a `[Module]` prefix + `exit(1)` for configuration and
  user errors, `ENSURE` / `ERROR_MESSAGE` otherwise (`ASSERT` compiles away
  without `-DDEBUG`). A mismatch is never silent.
- Free functions and policy structs live in a concern namespace (`collision`,
  `moment`, `equilibrium`, `latset`, `bounceback`, `flbcomm`, `flbckpt`, `cudev`,
  `vtmo`, …). Simulation vocabulary (`Cell`, `Block`, `Vector`, `TypePack`,
  `RHO`, `POP`) stays global. A new module gets its own namespace.

## 4. Build

No top-level library build: a target `Makefile` ends in `include $(ROOT)/make.mk`
(the dispatchers under `benchmarks/*/` and `src/xcore/` end in their own
recursion instead).

- Required: plain `TARGET = name.exe` (`run_tests.sh` reads the first matching
  line) and `ROOT`. Options go in `FLAGS`; `_UNROLLFOR` is detected with
  `findstring` in `FLAGS` only — putting it in `CXXFLAGS` silently disables
  codegen.
- `OUTPUT += <dir>` for anything a target writes, so `make clean` removes it.
- `make omp`, `make mpi`, `make info` and `make time` exist. `make mpi` sets
  both `CXXC` and `-DMPI_ENABLED` — use it, not one of the two by hand.
- CUDA arch: `-arch=native`, or a cross-build that keeps PTX. The exact
  `-gencode` form, the two ways to get it wrong and why `-rdc=true` is not needed
  are in `examples/cavity2d_cu/Makefile`; `docs/FP16_PLAN.md` records the
  "named symbol not found" misdiagnosis that follows, which is not a missing
  `-lcudadevrt` — `nvcc` links that itself.
- xcore is optional: never require `libxcore.a`. The fallback is described in
  `README.md` ('Build').
- A new example copies the closest existing `Makefile` and ships its own `.ini`.

## 5. Numerics

- An intentional numeric change says so, updates the `tests/regression/cavity2d`
  baseline in the same commit, and justifies it.
- Iteration order and floating-point association are part of the result;
  reordering a sum in a hot loop is a numeric change, not a cleanup.
- Unit conversion stays in `lbm/unit_converter.h`. Never compare a `double`
  against a `float`-typed `T`.
- Scheme arithmetic changes need a per-configuration checksum against the
  pre-change tree, not one aggregate.
- Performance claims need the machine, the command and MLUPS before/after.
  Neutral is a valid result — say neutral.

## 6. MPI

- `MPI_ENABLED` is the only switch and must pair with `mpic++`, not `g++`. Guard
  every MPI-typed member and signature. `mpi()` exists in both builds.
  `MPI_RANK(x)` expands to an early `return` (void functions only); use
  `IF_MPI_RANK` in `main`.
- Halo exchange goes through `flbcomm::CommPlan`; the message layout, the tag
  ordering and the per-depth plans are in `README.md` ('MPI communication'). The
  trap the type does not show: a plan dies when what it indexes is rebuilt —
  every `BlockLatticeManager::Init` overload and every `BlockFieldManager`
  rebuild/assignment must reset it, for every depth. A missed site reads stale
  block indices — silent corruption, not a crash.
- Send buffers must outlive `MPI_Waitall`; the plan owns them for this reason.
- No bare `MPI_Barrier` "to be safe": it synchronises ranks without taking part
  in matching. If a call needs one, say why.

## 7. CUDA

- Host class mirrors to a `cudev::` twin: `dev_*` pointers plus a `dev_<Type>*`
  handle; `InitDeviceData()` does malloc + `copyToDevice()` +
  `constructInDevice()`; `get_devObj()` is what kernels use. The mirror is
  `__device__`-only with one `__any__` constructor for the host temporary, and
  holds pointers only.
- `copyToDevice()` does not push container rotation state, so after `normalize()`
  (checkpoint load, swap, remap) call `refreshDeviceObject()`. Why: `README.md`
  explains what `cudev::CyclicArray` caches.
- `check_cuda_status()` covers memcpy/malloc, not launches. Call
  `cudaGetLastError()` (and `cudaDeviceSynchronize()` when timing) at the end of
  a path.
- FP16 changes only the POP element type; the scope, the `RegPop` requirement and
  the `DirectPop`/CSE limitation are in `docs/FP16_PLAN.md`. `run_tests.sh` never
  builds FP16, so the path always needs a manual `make FP16=1` run of
  `tests/cuda/checkpoint` and a stated result.
- New GPU work needs a CPU or `--base` reference proving the answer did not
  change. "It runs" is not a verification.

## 8. IO and checkpoint

- Parameters come from the example's `.ini` via `iniReader`, with the file name
  hard-coded per example (run it from its own directory). `;` starts a comment;
  inline comments are *not* stripped.
- A new key must use `getValueOr(section, key, default)`. `getValue` exits when
  the key is absent, so it is only for a key that every `.ini` in the tree
  already has.
- Writers: `vtmo` / `vtino` for structured grids (`vtkoutput/`,
  `vtkoutput/vtidata/`), `vtuSurface` for surfaces, `FLBplot` for a `.dat`
  series.
- Write a checkpoint only at a quiescent point (comms finished, before the next
  `Stream()`). What `flbckpt` stores, and what a restart therefore requires, is in
  `README.md` ('Checkpoint / Restart').
- New examples ship `Restart = 0` and `CheckpointStep = 0`.

## 9. Legacy

The PopLattice path is frozen; the file list and why it is not in `freelb.h`
are in `README.md` ("Umbrella headers: `freelb.h` / `freelb.hh`"). Do not extend
it, do not fix it for a new feature, and do not let an active header include it.

## 10. Tests and gates

`tests/<category>/<name>/` (categories `block`, `cuda`, `feature`, `io`,
`regression`) is run by `tests/run_tests.sh` — build, run and exit status; the
mechanics are in `README.md` ('Test'). MPI targets set `CXXC := mpic++` and
`-DMPI_ENABLED`; a multi-rank test spawns its own child with `MPI_Comm_spawn`
(NULL-terminated `argv`) and needs a launcher entry in `run_tests.sh`. CUDA
targets set `CXXC := nvcc`.

| Change | Required |
| --- | --- |
| `docs/`, `README.md` | no regression run — only make sure commands and links in the text resolve |
| one example, test, or local fix | that target builds and runs |
| `src/` (not CUDA/MPI/IO) | `make test-cpu`, or `make test` with a GPU; quote the summary line, never a fixed count. A change confined to one function, with no header or interface touched, needs only its target plus the test that covers it — say which of the two you took |
| `src/parallel`, MPI paths | above + `block/plain_comm_mpi`, `block/refblock`, `block/amr_comm`, `block/comm_index`, `block/checkpoint_decomp`, `feature/hidden_comm`, `block/normal_comm_correctness` |
| numerics, boundaries, equilibrium | above + `regression/cavity2d`, checksum change explained |
| `InitComm()` / `SharedComm` cell lists | above + `block/normal_comm_correctness --strict`. The defect it guards (`docs/INTP_COMM_OVERFLOW_BUG.md` §18) is unfixed, so `--strict` is red by construction: record the count and say so, do not read it as a new regression |
| CUDA, FP16, containers | `make test` all green (`--no-cuda` when there is no GPU), plus a manual `make FP16=1` run of `tests/cuda/checkpoint` |
| checkpoint / restart | `feature/checkpoint`, `block/checkpoint_decomp`, `cuda/checkpoint` |
| headers, includes | `tools/check_headers.sh` |
| `make.mk`, xcore, `tools/cse` | root `make`, then an example with and without xcore |

Missing tool? Run what you can and say which row was not met. Never downgrade a
gate silently.

## 11. Docs

- Decisions live in `docs/<TOPIC>_PLAN.md`: status/date/target on line 3, the
  decision and its evidence, measured tables, an explicit rejected-and-why
  section. Update the status line when the state changes.
- A doc states the present, not its own history. Keep the decision, its evidence,
  the invariants, the open defects and the guard that pins each one; a completed
  fix shrinks to one line (commit + guard) or to a row in a commit index, and the
  narrative around it is deleted — `git log` already carries it. "Rejected and
  why" is a decision, not history: keep it.
- New material names its exit condition: in its first sentence, the commit, test
  or measurement that will make it obsolete. A section without one is a
  changelog entry, which belongs in the commit message.
- Editing a doc is when you prune it. Growth is justified only by a new open
  defect or a new invariant, and the commit message says which; otherwise the
  edit comes out shorter. Past ~400 lines, prune before adding.
- Component design docs sit next to the component (`tools/cse/DESIGN.md`).
- `README.md` is user-facing, not a changelog; fix a claim your change invalidates
  in the same commit.
- No new `*.md` for a one-off task; the commit message carries the prose.

## 12. Commits

```
[type] area: imperative summary, lowercase, no trailing period

- (example) 'why', 'what' and 'how'...
- ...

Verified: <command> (<counts>)
```

`type` follows the kinds already in the log (feat, fix, perf, refactor, test,
bench, docs, build, tools); extend when a change fits none of them. `area` is
the module or feature.
English, no AI trailer. Keep the subject less than 80 characters and the body
short; for a trivial change a one-line subject with no body is fine. When the
reasoning genuinely needs more room, put it in a
`docs/<TOPIC>_PLAN.md` and link that instead.

## 13. Ask the author first

1. A new dependency, submodule or vendored code.
2. Deleting or renaming a public header, an example or a test.
3. Any `git commit` / `push` / branch / history operation.
4. Changing a default or a numerical result.
5. An on-disk format change that breaks existing files.
6. Weakening a test or skipping a gate row.

Otherwise proceed and report. Two defensible designs that differ in performance
or public API: with the author present, present the trade-off with measurements;
in an unattended run, take the one that keeps current numerics and public API,
record the alternative in one line, and continue.
