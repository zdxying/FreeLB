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

// cylinder2d_core.cpp
// Checks the reusable cylinder2d core: fixed-step checksum, dynamic cylinder
// hot start (no NaN, old solid cells become fluid) and reset determinism.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <unordered_map>
#include <vector>

#include "cylinder2d_sim.h"
#include "cylinder2d_sim.hh"

using T = FLOAT;
using Sim = flbdemo::Cylinder2DSim<T>;

int Thread_Num = 1;

namespace {

double sumVelocity(const Sim& sim) {
  double sum = 0.0;
  for (float v : sim.velocity()) sum += static_cast<double>(v);
  return sum;
}

double maxAbsVelocity(const Sim& sim) {
  double m = 0.0;
  for (float v : sim.velocity()) {
    const double a = std::fabs(static_cast<double>(v));
    if (a > m) m = a;
  }
  return m;
}

std::size_t solidCount(const Sim& sim) {
  std::size_t n = 0;
  for (std::uint8_t m : sim.mask()) n += (m != 0);
  return n;
}

bool allFinite(const Sim& sim) {
  for (float v : sim.velocity()) {
    if (!std::isfinite(static_cast<double>(v))) return false;
  }
  for (float r : sim.rho()) {
    if (!std::isfinite(static_cast<double>(r))) return false;
  }
  return true;
}

// Compare the RHO/VELOCITY fields against moments computed from populations
// for cells carrying `flag`.  Used to pin that wall cells refresh their fields
// (and inlet cells start at the imposed-equilibrium state).
double fieldMomentMismatch(Sim& sim, std::uint8_t flag) {
  const auto& flags = sim.getFlagField().getBlockField(0).getField(0);
  const auto& rhoField =
    sim.getLattice().template getField<RHO<T>>().getBlockField(0).getField(0);
  const auto& uField =
    sim.getLattice().template getField<VELOCITY<T, 2>>().getBlockField(0).getField(0);
  auto& blat = sim.getLattice().getBlockLat(0);
  Sim::CELLTYPE cell(0, blat);
  double max_mismatch = 0.0;
  for (std::size_t id = 0; id < blat.getN(); ++id) {
    if (!util::isFlag(flags[id], flag)) continue;
    cell.setId(id);
    T rho = T{};
    Vector<T, 2> u{};
    for (unsigned int k = 0; k < Sim::LatSet::q; ++k) {
      const T fk = cell[k];
      rho += fk;
      u += latset::c<Sim::LatSet>(k) * fk;
    }
    if (rho > T(0)) u /= rho;
    const double dr = std::fabs(static_cast<double>(rho - rhoField[id]));
    const double du = std::hypot(static_cast<double>(u[0] - uField[id][0]),
                                 static_cast<double>(u[1] - uField[id][1]));
    if (dr > max_mismatch) max_mismatch = dr;
    if (du > max_mismatch) max_mismatch = du;
  }
  return max_mismatch;
}

// Divergence shows up as a zeroed output (invalid rho/velocity) rather than
// NaN, so check both finiteness and a physically sane fluid state.
bool saneState(const Sim& sim) {
  if (!allFinite(sim)) return false;
  double min_rho = 1e9, max_rho = 0.0;
  for (std::size_t i = 0; i < sim.mask().size(); ++i) {
    if (sim.mask()[i] != 0) continue;
    const double r = static_cast<double>(sim.rho()[i]);
    if (r < min_rho) min_rho = r;
    if (r > max_rho) max_rho = r;
  }
  return maxAbsVelocity(sim) > 0.01 && min_rho > 0.5 && max_rho < 2.0;
}

// Vertical velocity at a probe behind the cylinder; periodic sign changes
// indicate vortex shedding.
double wakeProbeVertical(const Sim& sim) {
  const auto& p = sim.params();
  const int i = std::min(p.nx - 2, static_cast<int>(p.cx + 3 * p.radius));
  const int j = std::min(p.ny - 2, static_cast<int>(p.cy));
  return static_cast<double>(sim.velocity()[2 * (j * p.nx + i) + 1]);
}

void require(bool ok, const char* what) {
  if (!ok) {
    std::cerr << "FAIL: " << what << std::endl;
    std::exit(1);
  }
}

}  // namespace

int main() {
  // Full comparison configuration (matches examples/cylinder2d/bench_wasm.mjs).
  {
    flbdemo::Cylinder2DParams<T> p;
    p.nx = 320;
    p.ny = 128;
    p.u_inlet = T(0.06);
    p.tau = T(0.56);
    p.radius = T(10);
    p.cx = T(80);
    p.cy = T(64);
    Sim sim(p);
    require(fieldMomentMismatch(sim, Sim::InletFlag) < 1e-4,
            "inlet starts at profile equilibrium");
    sim.step(100);
    require(allFinite(sim), "full config finite");
    sim.refreshMacroscopic();
    require(fieldMomentMismatch(sim, Sim::BouncebackFlag) < 1e-4,
            "bounceback fields follow populations");
    const double sum = sumVelocity(sim);
    std::printf("[core] 320x128 100 steps checksum=%.9f max=%.9f solid=%zu\n",
                sum, maxAbsVelocity(sim), solidCount(sim));
    require(std::fabs(sum - 379.688460098) < 1e-3, "fixed 100-step checksum");
    require(sim.stepCount() == 100, "step count after 100 steps");

    // resetWithParams keeps the cylinder and reinitialises the flow.  The
    // requested tau=0.50 is raised to keep Re <= kMaxRe at radius 10.
    sim.resetWithParams(T(0.08), T(0.50));
    require(sim.stepCount() == 0, "resetWithParams resets step count");
    require(std::fabs(sim.params().cx - p.cx) < 1e-4, "resetWithParams keeps cx");
    require(std::fabs(sim.params().cy - p.cy) < 1e-4, "resetWithParams keeps cy");
    require(std::fabs(sim.params().radius - p.radius) < 1e-4,
            "resetWithParams keeps radius");
    require(std::fabs(sim.params().u_inlet - T(0.08)) < 1e-4, "resetWithParams u");
    require(sim.params().tau >= T(0.5623) - T(1e-4), "resetWithParams tau clamped");
    require(sim.reynolds() <= Sim::kMaxRe + T(1e-2), "resetWithParams Re clamped");
    sim.step(100);
    require(saneState(sim), "stable after resetWithParams");

    sim.resetWithParams(T(0.06), T(0.56));
    sim.step(100);
    require(std::fabs(sumVelocity(sim) - 379.688460098) < 1e-3,
            "resetWithParams reproduces checksum");
  }

  // 320x128 U=0.06 tau=0.55 (Re=72) is inside the envelope and stable with
  // the fixed-pressure outlet; a tau below the envelope is raised to keep
  // Re <= kMaxRe.
  {
    flbdemo::Cylinder2DParams<T> q;
    q.nx = 320;
    q.ny = 128;
    q.u_inlet = T(0.06);
    q.tau = T(0.55);
    q.radius = T(10);
    q.cx = T(80);
    q.cy = T(64);
    Sim accepted(q);
    require(std::fabs(accepted.params().tau - T(0.55)) < T(1e-4),
            "Re guard keeps tau=0.55 at Re=72");
    require(accepted.reynolds() <= Sim::kMaxRe + T(1e-2), "Re within envelope");
    accepted.step(2500);
    require(saneState(accepted), "320x128 U=0.06 tau=0.55 stable");

    q.tau = T(0.50);
    Sim guarded(q);
    require(guarded.params().tau >= T(0.5467) - T(1e-4), "Re guard raises tau to 0.5468");
    require(guarded.reynolds() <= Sim::kMaxRe + T(1e-2), "Re guard caps Re");
    guarded.step(1500);
    require(saneState(guarded), "320x128 U=0.06 tau=0.50 clamped and stable");
    std::printf("[core] 320x128 tau=0.50 -> tau=%.4f Re=%.2f stable\n",
                static_cast<double>(guarded.params().tau),
                static_cast<double>(guarded.reynolds()));
  }

  // The supported single-move path: 200x80, U=0.08, tau=0.55 (the site
  // default) is stable and stays stable for 2500 steps after one move.
  {
    flbdemo::Cylinder2DParams<T> q;
    q.nx = 200;
    q.ny = 80;
    q.u_inlet = T(0.08);
    q.tau = T(0.55);
    q.radius = T(8);
    q.cx = T(50);
    q.cy = T(40);
    Sim sim200(q);
    require(sim200.reynolds() <= Sim::kMaxRe + T(1e-2), "200x80 default Re <= 77");
    sim200.step(500);
    require(saneState(sim200), "200x80 initial flow");
    sim200.setCylinder(T(70), T(40), T(8));
    sim200.refreshMacroscopic();
    require(fieldMomentMismatch(sim200, Sim::BouncebackFlag) < 1e-4,
            "moved cylinder bounceback fields refreshed");
    sim200.step(2500);
    require(saneState(sim200), "200x80 stable 2500 steps after single move");
  }

  // Karman wake check on the site default: the 5% periodic inlet perturbation
  // seeds the wake, so require periodic wake-asymmetry sign changes from the
  // uniform initial condition.
  {
    flbdemo::Cylinder2DParams<T> q;
    q.nx = 200;
    q.ny = 80;
    q.u_inlet = T(0.08);
    q.tau = T(0.55);
    q.radius = T(8);
    q.cx = T(50);
    q.cy = T(40);
    Sim wake(q);
    wake.step(1000);
    double prev = 0.0;
    bool have = false;
    int sign_changes = 0;
    for (int k = 0; k < 60; ++k) {
      wake.step(100);
      const double a = wakeProbeVertical(wake);
      if (have && ((a > 0.0) != (prev > 0.0))) ++sign_changes;
      prev = a;
      have = true;
    }
    require(saneState(wake), "200x80 wake stable");
    require(sign_changes >= 6, "200x80 periodic vortex shedding");
    std::printf("[core] 200x80 Re=%.2f wake sign_changes=%d\n",
                static_cast<double>(wake.reynolds()), sign_changes);
  }

  // Small dynamic-cylinder test.
  flbdemo::Cylinder2DParams<T> p;
  p.nx = 64;
  p.ny = 32;
  p.u_inlet = T(0.05);
  p.tau = T(0.55);
  p.radius = T(4);
  p.cx = T(20);
  p.cy = T(16);
  Sim sim(p);

  const std::int64_t steps0 = sim.stepCount();
  sim.step(0);
  sim.step(-5);
  require(sim.stepCount() == steps0, "non-positive steps are no-ops");

  const std::size_t solid0 = solidCount(sim);
  require(solid0 > 35 && solid0 < 70, "initial solid count");

  sim.step(200);
  require(allFinite(sim), "finite after 200 steps");
  require(maxAbsVelocity(sim) > 0.01, "flow developed");

  // Move the cylinder and check the old centre becomes fluid, new centre solid.
  const int old_i = 20, old_j = 16;
  const int new_i = 40, new_j = 16;
  const std::size_t old_idx = static_cast<std::size_t>(old_j) * p.nx + old_i;
  const std::size_t new_idx = static_cast<std::size_t>(new_j) * p.nx + new_i;
  require(sim.mask()[old_idx] != 0, "old centre solid before move");
  sim.setCylinder(T(40), T(16), T(4));
  require(sim.mask()[old_idx] == 0, "old centre fluid after move");
  require(sim.mask()[new_idx] != 0, "new centre solid after move");
  const std::size_t solid1 = solidCount(sim);
  require(solid1 > 35 && solid1 < 70, "solid count after move");

  sim.step(200);
  require(allFinite(sim), "finite after move");

  // Repeated moves stay stable and keep the solid count bounded.
  for (int k = 0; k < 20; ++k) {
    const T cx = T(16 + (k % 5) * 8);
    const T cy = T(12 + (k % 3) * 4);
    sim.setCylinder(cx, cy, T(4));
    sim.step(50);
    require(allFinite(sim), "finite during repeated moves");
    const std::size_t n = solidCount(sim);
    require(n > 30 && n < 80, "solid count bounded during moves");
  }

  // Reset determinism: reset keeps the current cylinder and reproduces the
  // same trajectory from the uniform state.
  flbdemo::Cylinder2DParams<T> q = p;
  q.cx = T(40);
  q.cy = T(16);
  Sim fresh(q);
  fresh.step(100);
  const double fresh_sum = sumVelocity(fresh);
  sim.setCylinder(T(40), T(16), T(4));
  sim.reset();
  sim.step(100);
  const double reset_sum = sumVelocity(sim);
  require(std::fabs(fresh_sum - reset_sum) < 1e-4, "reset matches fresh run");

  // Clamping keeps the cylinder away from the inlet/outlet/walls.
  sim.setCylinder(T(-100), T(-100), T(100));
  require(allFinite(sim), "finite after clamped move");
  require(sim.params().cx >= sim.params().radius, "clamped cx");
  require(sim.params().cy >= sim.params().radius, "clamped cy");
  const T max_radius = T(std::min(p.nx, p.ny)) * T(0.25);
  require(sim.params().radius <= max_radius + T(1e-4), "clamped radius");
  require(sim.reynolds() <= Sim::kMaxRe + T(1e-2), "clamped radius keeps Re bounded");

  std::cout << "cylinder2d_core: PASS" << std::endl;
  return 0;
}
