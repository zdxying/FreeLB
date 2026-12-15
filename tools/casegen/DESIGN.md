# Case generator and operator DSL (tools/casegen): decision record

Status: closed (2026-11-10); phases 1–4 and the geometry patch binding are landed | Updated: 2026-12-15 | Target: record why the generator has this shape

> Closed: `README.md` and the code explain usage and implementation, so this file records only the
> decisions and rejected alternatives. It changes only when one of those decisions changes.

## 1. Boundary and ownership

The generator only assembles: the field set, geometry painting, boundaries, operator selection,
the main-loop skeleton, the `.ini` and the `Makefile`. Physics kernels come from the built-in
catalogue or from `.op` operators. The output is a one-shot scaffold; the user owns it and may keep
editing it by hand.

Apart from the periodic comm storage fix in §2 and the multi-block output-pass entry point
(`BlockLatticeManager::CuDevMultiBlockApplyCellDynamics`), casegen does not touch `src/`, `make.mk`
or `tests/run_tests.sh`; it does not do CA, free surface or AMR. The opening is deliberately narrow:
structure is compile-time type assembly and the run-time parameters already live in the `.ini`;
moving both into a new language would save transcription at the cost of reimplementing type
checking, diagnostics and a permanent maintenance surface.

## 2. Key decisions

- **Python emits C++ directly; it does not reuse csegen.** csegen's input basenames are hard-coded
  to `moment.h/equilibrium.h/force.h`; an operator body is per-cell arithmetic and the C++
  compiler already folds and unrolls. The DSL guarantees semantics and `file:line` diagnostics
  first; CSE stays a later optimisation.
- **Two syntaxes, linked by name, not merged.** The structure deck is types/lists/order, the kernel
  is expressions. The CSE front end models only a few statement kinds, and an unmodelled
  top-level token is passed through unchanged; one `[section]` is enough to skip a whole block
  silently. The `.case` writes only `[operators] name = path`; the `.op` is parsed independently.
- **`box` is an AABB endpoint pair, not a closed range of cell indices.** The cell centre is
  `(i+0.5)*cell_len` and `AABB::isInside` is a closed interval plus eps, so `0,0,32,32` covers
  indices `0..31`, matching `AABB{0, Ni*Cell_Len}`; a closed index range paints one extra row.
- **`boundary` only allows the full domain.** `SetupBoundary` paints when a neighbour is outside
  the box, without checking the cell itself; a non-full domain paints outside the box silently.
- **One-shot scaffold; no "config as source, regenerate every time".** A hand edit forks it and
  drags generated-code/API drift into the build. `--check` only guards a golden directory.
- **The checksum must lock the loop phase.** POP sum/sumsq is permutation-invariant and cannot
  distinguish `Stream→collide` from `collide→Stream`; RHO sumsq is pinned as well. CUDA follows
  `cavity2d_cu`'s collide→stream, so only RHO is compared across back ends.
- **The `BasicComm&` of a periodic boundary must stay stable.** `LatticeComm` holds a
  `BasicComm&`; `BasicCommSet` stores in a `std::deque`, so `emplace_back` does not invalidate
  references. The generated multi-block CUDA path adds
  `BlockLatticeManager::CuDevMultiBlockApplyCellDynamics` for rho/U output passes without changing
  the legacy single-block entry points; this and the periodic comm fix are the only `src/` changes
  on the casegen side.
- **Geometry is a build product, not an opaque binary.** `[geometry.source.*]` renders to
  reviewable `.geo` text; `tools/geometry_build` compiles it to `.flbgeo`, and the generated
  Makefile rebuilds it. `--check` compares the `.geo`; the prebuilt `file` mode stays for masks
  from an external tool.
- **Source order is format semantics.** `[source.<name>]` applies in file order, and a later solid
  may override an earlier domain; the parser must not sort.
- **Patch binding belongs to `src/`; casegen writes the `.geo` and the bind call.**
  `src/boundary/patch_binding.h` maps a patch kind to task flag bits; `tests/feature/patch_bc`
  covers a per-entity override. casegen emits `[geometry.patch.<name>]` as a `.geo`
  `[patch.<name>]` and generates `flbbc::bindPatches` with an entity override, so two patches of
  one kind can still drive different tasks.

## 3. Rejected alternatives

- One file writing both structure and kernel: two syntaxes, line numbers and silent skipping.
- A run-time interpreter: per-cell dispatch needs inlining, `__any__`, no allocation, and the same
  source for CUDA.
- Config as source, regenerate every time: a user hand edit forks it.
- Reusing csegen as the operator back end: hard-coded basenames and the submodule contract.
- A fixed driver plus generated headers: the cavity2d/3d diff is only about 40 lines.
- Committing the `.flbgeo` as the source of truth: binary, endian- and scalar-tagged, unreadable in
  review. The `.geo` text is committed and rebuilt.
- casegen writing the `.flbgeo` directly: it would duplicate the rasterise/band/patch semantics.
  `.geo` + `tools/geometry_build` keeps one implementation.

## 4. Deferred

- `open` / `anti_pressure`: the largest missing boundary family; do it once there is a real case
  and a fixed baseline.
- Geometry consumers: `.vti` export, CUDA device mirror, example migration beyond `cavity3d`, and
  minimum wall-thickness validation. 2D stays as it is.
- Direct STL/CSG import: needs a geometry kernel/boolean operations.
