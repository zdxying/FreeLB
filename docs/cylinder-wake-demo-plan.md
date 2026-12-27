# FreeLB 2D cylinder wake web demo plan

Status: active | Updated: 2026-12-27 | Target: static 2D cylinder-wake demo for the FreeLB site

## 1. Decision

Run the demo on a single-threaded WebAssembly build of FreeLB's own D2Q9 kernel. The FreeLB
side lives in `examples/cylinder2d`; the site only needs a static page and a `SolverBackend`
wrapper around the exported C ABI.

The WASM decision gate passed on the local i7-11800H (16 threads, Node benchmark): 31.24 MLUPs
at `320x128` with `node examples/cylinder2d/bench_wasm.mjs`, and `setCylinder` rebuild average
0.965 ms/call. A GPU LBM port stays a fallback only if browser measurements invalidate this
result.

Rejected:

- Offline precomputed frames/video: no arbitrary live interaction and no live solver showcase.
- Stable-Fluids WebGL effect: not FreeLB physics, so it cannot be presented as FreeLB output.
- WebGL2/WebGPU LBM as the first implementation: duplicated kernel and numerical alignment
  work before the straightforward C++/WASM path was measured.

## 2. Shipped FreeLB core

`examples/cylinder2d/cylinder2d_sim.h/.hh` defines `flbdemo::Cylinder2DSim`, a single-block
D2Q9 BGK solver with a reusable interface (reset, parameter reset, step, cylinder move, flat
velocity/rho/mask output). `updateOutput()` samples refreshed `RHO`/`VELOCITY` fields and the
`FLAG` view through `flbsnap::Snapshotter` (`data_struct/snapshot.h`); `main.cpp` is the native
baseline with VTK output and MLUP timing, and `wasm_api.cpp` exposes the C ABI used by the
browser page and Node benchmark.

Boundary choices:

- Inlet (left): moving-wall bounce-back with a 5% `sin(2*pi*y/ny)` transverse perturbation
  (zero net flux) to seed the antisymmetric Karman mode within the preheat window.
- Outlet (right): `bounceback::fixed_pressure` (fixed lattice density `rho=1`, velocity
  extrapolated from the interior neighbour). Zero-gradient was rejected because it destabilises
  when the wake reaches the outlet; `bounceback::anti_pressure` drifts because its ghost
  velocity is never updated.
- Top/bottom: periodic, implemented with `FixedPeriodicBoundaryManager`; halo rows carry a
  non-void `HaloFlag` so `SetupBoundary` does not turn the periodic rows into walls.
- Cylinder: `VoidFlag` cells plus bounce-back on adjacent fluid cells; those surface cells
  refresh `RHO/VELOCITY` from populations before collision. `setCylinder` is a single-move hot
  start: it repaints flags, resets solid-to-fluid cells to equilibrium and rebuilds boundary
  cell lists (including the periodic table). It is not a moving-wall/IBM boundary, so a UI
  should pause while dragging and commit one move on release.

Stable envelope (clamped by the constructor, `resetWithParams` and `setCylinder`):
`U_inlet` in `[0.01, 0.12]`, `tau` in `[0.51, 2.0]`, and `Re <= 77` with
`nu = (tau - 0.5) / 3` and `Re = U_inlet * 2 * radius / nu`. Clamping raises `tau` first and
lowers `U_inlet` only when `tau` would exceed its upper bound; cylinder placement keeps at least `max(radius, 4)`
cells from the top/bottom boundaries and inlet/outlet. The site default (`200x80`, `U=0.08`,
`tau=0.55`, `radius=8`, `Re=76.8`) exhibits periodic shedding in
`tests/feature/cylinder2d_core`.

## 3. Evidence

- `tests/feature/cylinder2d_core` pins the `320x128` fixed 100-step checksum
  (`383.726530771`), reset/parameter-reset determinism, envelope clamping, single-move
  stability and Karman sign changes on the site default.
- Native baseline: 10000 steps at `320x128`, average 43.61 MLUPs on the local machine.
- WASM build (`./build_wasm.sh`, Emscripten 3.1.6): `node bench_wasm.mjs` reproduces the same
  100-step checksum, 31.24 MLUPs and 0.965 ms/call for `setCylinder`.
- `browser_test.html` is the HTTP-served smoke/benchmark page and draws velocity magnitude.

## 4. Remaining site integration

- Add the demo section/page to the static site and link it from the FreeLB card.
- Wrap the C ABI in `SolverBackend`; map pointer drags to clamped cylinder moves, pausing
  stepping during drag and committing one `sim_set_cylinder` on release.
- Render velocity magnitude/vorticity (WebGL2 or canvas), play/pause/reset and flow-parameter
  controls; show a fallback notice when WASM/WebGL2 is unavailable.
- Sync English/Chinese copy, load WASM lazily, deploy as static assets with the GPL-3.0 notice
  and source link.
- If a precomputed hot-start snapshot is needed, define its format and verify that loading it
  continues identically to a native run; the current reset path already reproduces its checksum.
