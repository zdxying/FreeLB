#!/usr/bin/env node
// Node smoke + benchmark for the cylinder2d WASM module.
import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
const require = createRequire(import.meta.url);
const createCylinder2DSim = require('./build/cylinder2d_node.cjs');
const here = dirname(fileURLToPath(import.meta.url));

const module = await createCylinder2DSim({
  wasmBinary: readFileSync(join(here, 'build', 'cylinder2d_node.wasm')),
});

const nx = 320;
const ny = 128;
const owned = nx * ny;
const handle = module._sim_create(nx, ny, 0.06, 0.56, 80, 64, 10);
if (!handle) throw new Error('sim_create failed');

function checksum() {
  const ptr = module._sim_get_velocity_ptr(handle);
  const view = new Float32Array(module.HEAPF32.buffer, ptr, 2 * nx * ny);
  let sum = 0;
  for (let i = 0; i < view.length; ++i) sum += view[i];
  return sum;
}

// Short fixed-step checksum matching tests/feature/cylinder2d_core.
module._sim_step(handle, 100);
const shortChecksum = checksum();
console.log(`[wasm] 100-step checksum=${shortChecksum.toFixed(9)}`);
if (Math.abs(shortChecksum - 379.688460098) > 1e-3) {
  throw new Error(`100-step checksum mismatch: ${shortChecksum}`);
}
if (module._sim_get_step_count(handle) !== 100) {
  throw new Error('unexpected step count after 100 steps');
}
module._sim_reset(handle);

const warmup = 200;
const steps = 2000;
module._sim_step(handle, warmup);

let t0 = performance.now();
module._sim_step(handle, steps);
let dt = (performance.now() - t0) / 1000;
const mlups = (steps * owned) / dt / 1e6;
console.log(`[wasm] ${nx}x${ny} steps=${steps} time=${dt.toFixed(3)}s MLUPs=${mlups.toFixed(2)}`);
console.log(`[wasm] checksum=${checksum().toFixed(6)}`);

// Measure setCylinder rebuild cost (mask repaint + boundary rebuild + output).
const moves = 100;
t0 = performance.now();
for (let i = 0; i < moves; ++i) {
  const cx = 60 + (i % 20) * 5;
  const cy = 50 + (i % 10) * 3;
  module._sim_set_cylinder(handle, cx, cy, 10);
}
dt = (performance.now() - t0) / 1000;
console.log(`[wasm] setCylinder: ${(dt * 1000 / moves).toFixed(3)} ms/call`);

// Clamping and the cylinder getters expose the actual resolved geometry.
module._sim_set_cylinder(handle, -100, -100, 100);
const cx = module._sim_get_center_x(handle);
const cy = module._sim_get_center_y(handle);
const radius = module._sim_get_radius(handle);
console.log(`[wasm] clamped cylinder: centre=(${cx.toFixed(2)}, ${cy.toFixed(2)}) r=${radius.toFixed(2)}`);
if (!(radius > 0 && radius <= Math.min(nx, ny) * 0.25 + 1e-4)) {
  throw new Error(`clamped radius out of range: ${radius}`);
}
if (cx < radius || cy < radius || cx > nx - radius || cy > ny - radius) {
  throw new Error(`clamped cylinder out of bounds: (${cx}, ${cy}) r=${radius}`);
}

// Stability after moving.
module._sim_step(handle, 200);
const c = checksum();
if (!Number.isFinite(c)) throw new Error('non-finite checksum after moving cylinder');
console.log(`[wasm] post-move checksum=${c.toFixed(6)}`);

// Flow parameter getters, limits and reset_with_params.
if (Math.abs(module._sim_get_u_inlet(handle) - 0.06) > 1e-5 ||
    Math.abs(module._sim_get_tau(handle) - 0.56) > 1e-5) {
  throw new Error('unexpected initial flow parameters');
}
const minU = module._sim_get_min_u_inlet();
const maxU = module._sim_get_max_u_inlet();
const minTau = module._sim_get_min_tau();
const maxTau = module._sim_get_max_tau();
const maxRe = module._sim_get_max_re();
console.log(`[wasm] limits U=[${minU}, ${maxU}] tau=[${minTau}, ${maxTau}] Re<=${maxRe}`);

const prevCx = module._sim_get_center_x(handle);
const prevCy = module._sim_get_center_y(handle);
const prevR = module._sim_get_radius(handle);
module._sim_reset_with_params(handle, 0.08, 0.50);
const u1 = module._sim_get_u_inlet(handle);
const tau1 = module._sim_get_tau(handle);
const re1 = module._sim_get_re(handle);
console.log(`[wasm] reset_with_params -> U=${u1.toFixed(4)} tau=${tau1.toFixed(4)} nu=${module._sim_get_viscosity(handle).toFixed(5)} Re=${re1.toFixed(2)}`);
if (module._sim_get_step_count(handle) !== 0) throw new Error('reset_with_params did not reset steps');
if (Math.abs(u1 - 0.08) > 1e-5) throw new Error(`reset_with_params u mismatch: ${u1}`);
if (tau1 < 0.58 - 1e-4) throw new Error(`reset_with_params tau not clamped: ${tau1}`);
if (re1 > maxRe + 1e-2) throw new Error(`reset_with_params Re too high: ${re1}`);
if (Math.abs(module._sim_get_center_x(handle) - prevCx) > 1e-4 ||
    Math.abs(module._sim_get_center_y(handle) - prevCy) > 1e-4 ||
    Math.abs(module._sim_get_radius(handle) - prevR) > 1e-4) {
  throw new Error('reset_with_params changed the cylinder');
}
module._sim_step(handle, 100);
if (!Number.isFinite(checksum())) throw new Error('non-finite after reset_with_params');
module._sim_destroy(handle);
