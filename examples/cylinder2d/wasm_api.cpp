/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of
 * the GNU General Public License as published by the Free Software Foundation, either
 * version 3 of the License, or (at your option) any later version.
 *
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
 * PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with FreeLB. If
 * not, see <https://www.gnu.org/licenses/>.
 *
 */

// wasm_api.cpp
// C ABI wrapper around Cylinder2DSim for the static web demo.

#if defined(__EMSCRIPTEN__)

#include <cstdint>
#include <unordered_map>
#include <vector>

#include "cylinder2d_sim.h"
#include "cylinder2d_sim.hh"

#if defined(__EMSCRIPTEN__)
#include <emscripten/emscripten.h>
#define FLB_EXPORT EMSCRIPTEN_KEEPALIVE
#else
#define FLB_EXPORT
#endif

using Sim = flbdemo::Cylinder2DSim<float>;

int Thread_Num = 1;

extern "C" {

FLB_EXPORT void* sim_create(int nx, int ny, float u_inlet, float tau, float cx, float cy,
                            float radius) {
  flbdemo::Cylinder2DParams<float> p;
  p.nx = nx;
  p.ny = ny;
  p.u_inlet = u_inlet;
  p.tau = tau;
  p.cx = cx;
  p.cy = cy;
  p.radius = radius;
  return new Sim(p);
}

FLB_EXPORT void sim_destroy(void* handle) { delete static_cast<Sim*>(handle); }

FLB_EXPORT void sim_reset(void* handle) { static_cast<Sim*>(handle)->reset(); }

FLB_EXPORT void sim_step(void* handle, int n) { static_cast<Sim*>(handle)->step(n); }

FLB_EXPORT void sim_set_cylinder(void* handle, float cx, float cy, float radius) {
  static_cast<Sim*>(handle)->setCylinder(cx, cy, radius);
}

FLB_EXPORT const float* sim_get_velocity_ptr(void* handle) {
  return static_cast<Sim*>(handle)->velocity().data();
}

FLB_EXPORT const float* sim_get_rho_ptr(void* handle) {
  return static_cast<Sim*>(handle)->rho().data();
}

FLB_EXPORT const unsigned char* sim_get_mask_ptr(void* handle) {
  return static_cast<Sim*>(handle)->mask().data();
}

FLB_EXPORT int sim_get_nx(void* handle) { return static_cast<Sim*>(handle)->nx(); }

FLB_EXPORT int sim_get_ny(void* handle) { return static_cast<Sim*>(handle)->ny(); }

FLB_EXPORT float sim_get_center_x(void* handle) {
  return static_cast<Sim*>(handle)->params().cx;
}

FLB_EXPORT float sim_get_center_y(void* handle) {
  return static_cast<Sim*>(handle)->params().cy;
}

FLB_EXPORT float sim_get_radius(void* handle) {
  return static_cast<Sim*>(handle)->params().radius;
}

FLB_EXPORT float sim_get_u_inlet(void* handle) {
  return static_cast<Sim*>(handle)->params().u_inlet;
}

FLB_EXPORT float sim_get_tau(void* handle) {
  return static_cast<Sim*>(handle)->params().tau;
}

FLB_EXPORT float sim_get_viscosity(void* handle) {
  return static_cast<Sim*>(handle)->viscosity();
}

FLB_EXPORT float sim_get_re(void* handle) {
  return static_cast<Sim*>(handle)->reynolds();
}

FLB_EXPORT float sim_get_min_u_inlet(void) { return Sim::kMinUInlet; }
FLB_EXPORT float sim_get_max_u_inlet(void) { return Sim::kMaxUInlet; }
FLB_EXPORT float sim_get_min_tau(void) { return Sim::kMinTau; }
FLB_EXPORT float sim_get_max_tau(void) { return Sim::kMaxTau; }
FLB_EXPORT float sim_get_max_re(void) { return Sim::kMaxRe; }

FLB_EXPORT void sim_reset_with_params(void* handle, float u_inlet, float tau) {
  static_cast<Sim*>(handle)->resetWithParams(u_inlet, tau);
}

FLB_EXPORT int sim_get_step_count(void* handle) {
  return static_cast<int>(static_cast<Sim*>(handle)->stepCount());
}

}  // extern "C"
#endif  // __EMSCRIPTEN__
