# Case configuration model (`config/`): decision record

Status: current | Updated: 2026-12-05 | Target: record why the case parameter model has this shape

> Exit condition: a change that moves the common block or changes the common/physics boundary.
> The code wins; update this file in the same commit.

`config/common.h` is a physics-free data block: grid, threads, run length, checkpoint, workdir.
`CommonConfig<T>` is a member of a case's config, never a base class. A physics block
(`config/flow.h`, or a struct the case defines) is composed beside it, and `tol` belongs to the
block whose field it measures. `config/` does not include `io/`, `lbm/`, `geometry/` or
`boundary/`: the Source concept is the only contact. Config headers are not part of `freelb.h`.
Evidence: `tests/feature/case_config` and `tests/io/util`; the gates are `AGENTS.md` §3.

## Rejected

- **`CommonConfig` as a base class** — slicing, a duplicated base per physics block, no
  polymorphism.
- **The model under `io/`** — couples it to one file format.
- **One mega-config** — every case carries fields it never reads.
- **JSON now** — no comments for units/provenance; object order unspecified while `.geo`/`.case`
  order is semantic; new parser dependency; it does not fix the schema problem.
- **TOML, CRTP, a shared `base.ini`** — same cost or hidden order/overrides.

## Deferred

- JSON backend/exporter; unit metadata.
- Thermal/concentration blocks are user-defined; promote one when a second case needs it.
  CA stays in the two CA cases.
