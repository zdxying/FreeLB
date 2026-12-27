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

// cylinder2d_sim.h

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

#include "geometry/geometry.h"
#include "boundary/boundary.h"
#include "lbm/lattice_set.h"
#include "lbm/lbm.h"
#include "data_struct/field_struct.h"
#include "data_struct/block_lattice.h"
#include "lbm/unit_converter.h"

namespace flbdemo {

// Fixed-pressure outlet with linear velocity extrapolation from the interior
// neighbour.  bounceback::anti_pressure reads the ghost neighbour's VELOCITY
// (never updated) and uses the local density without a pressure anchor, which
// drifts near the outlet and damps periodic shedding.  A plain zero-gradient
// copy is stable far from the outlet but destabilises once the wake reaches
// it; fixing rho = 1 and extrapolating velocity from the interior keeps the
// outlet absorbing over the whole drag range.
template <typename CELL>
struct outlet_fixed_pressure {
  using T = typename CELL::FloatType;
  using LatSet = typename CELL::LatticeSet;
  static inline void apply(CELL& cell, unsigned int k) {
    const T rho = T(1);
    const auto& ucell = cell.template get<VELOCITY<T, LatSet::d>>();
    const auto& unbr = cell.getNeighbor(k).template get<VELOCITY<T, LatSet::d>>();
    const auto u = ucell + T{0.5} * (ucell - unbr);
    const T uc = u * latset::c<LatSet>(k);
    cell[k] = 2 * rho * latset::w<LatSet>(k) *
                (T{1} + uc * uc * T{0.5} * LatSet::InvCs4 -
                 u.getnorm2() * T{0.5} * LatSet::InvCs2) -
              cell.getPrevious(latset::opp<LatSet>(k));
  }
};

template <typename T>
struct Cylinder2DParams {
  int nx = 320;
  int ny = 128;
  // All lengths and velocities are in lattice units (cell length = 1).
  T u_inlet = T(0.06);
  T tau = T(0.56);
  T radius = T(10);
  // Cylinder centre in domain coordinates; cell (i, j) centre is (i+0.5, j+0.5).
  T cx = T(80);
  T cy = T(64);
};

// Single-block D2Q9 channel with a circular solid obstacle.  The class owns the
// solver state and exposes only contiguous output arrays, so the same code can
// be driven from an example, a test or a WASM wrapper.
template <typename T>
class Cylinder2DSim {
 public:
  using LatSet = D2Q9<T>;
  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  using CELL = Cell<T, LatSet, FIELDS>;
  using LATTICE = BlockLatticeManager<T, LatSet, FIELDS>;
  using BLOCKLATTICE = typename LATTICE::BLOCKLATTICE;
  using CELLTYPE = typename BLOCKLATTICE::CellType;
  using Params = Cylinder2DParams<T>;

  static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
  static constexpr std::uint8_t AABBFlag = std::uint8_t(2);
  static constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
  static constexpr std::uint8_t InletFlag = std::uint8_t(8);
  static constexpr std::uint8_t OutletFlag = std::uint8_t(16);
  static constexpr std::uint8_t PeriodicFlag = std::uint8_t(32);
  // Non-void, non-task flag for the open top/bottom halo rows.
  static constexpr std::uint8_t HaloFlag = std::uint8_t(64);

  // Stable operating envelope for the demo channel.  The Reynolds number is
  // based on the cylinder diameter and the lattice viscosity
  // nu = (tau - 0.5) / 3; Re <= kMaxRe is enforced by raising tau (or lowering
  // the inlet speed when tau would exceed kMaxTau).  kMaxRe = 77 keeps the
  // site default (200x80, U=0.08, tau=0.55, radius=8, Re=76.8) inside the
  // periodic-wake regime while staying stable after single cylinder moves.
  static constexpr T kMinUInlet = T(0.01);
  static constexpr T kMaxUInlet = T(0.12);
  static constexpr T kMinTau = T(0.51);
  static constexpr T kMaxTau = T(2.0);
  static constexpr T kMaxRe = T(77);

  explicit Cylinder2DSim(const Params& params);

  // Reinitialise the flow (uniform equilibrium) at the current cylinder
  // position and rebuild the boundary tables.  The cylinder is unchanged.
  void reset();

  // Change inlet speed and relaxation time, keeping the cylinder position and
  // radius, then reinitialise the flow to uniform equilibrium (step count 0).
  // Values are clamped to the stable envelope; query params()/reynolds() for
  // the resolved values.
  void resetWithParams(T u_inlet, T tau);

  // Advance the solver by n steps and refresh the output arrays once.
  void step(int n);

  // Move/resize the cylinder, repaint the flags, reset cells that changed from
  // solid to fluid, and rebuild the boundary cell lists (single-move hot
  // start).  This is not a moving-wall/IBM boundary: do not call it while
  // stepping every frame.  Radius is also capped by the Re stability limit.
  void setCylinder(T cx, T cy, T radius);

  // Refresh the macroscopic RHO/VELOCITY fields from the populations for IO.
  void refreshMacroscopic();

  // Refresh the contiguous output arrays from the current populations.
  void updateOutput();

  const std::vector<float>& velocity() const { return _velocity; }
  const std::vector<float>& rho() const { return _rho; }
  const std::vector<std::uint8_t>& mask() const { return _mask; }
  int nx() const { return _params.nx; }
  int ny() const { return _params.ny; }
  std::int64_t stepCount() const { return _steps; }
  const Params& params() const { return _params; }
  T viscosity() const { return (_params.tau - T(0.5)) / T(3); }
  T reynolds() const {
    return _params.u_inlet * (T(2) * _params.radius) / viscosity();
  }

  // Accessors for the native example's VTK writer; not needed by WASM.
  BlockGeometry2D<T>& getGeometry() { return _geo; }
  BlockFieldManager<FLAG, T, 2>& getFlagField() { return _flagFM; }
  LATTICE& getLattice() { return _lattice; }

 private:
  // Inlet density stays at rho_init (fixed-pressure inlet) and its velocity
  // stays at the imposed profile.  Bulk, outlet, periodic and bounce-back
  // surface cells refresh rho/u from populations before collision so the BGK
  // update uses local moments and conserves mass at the cylinder surface.
  using RhoUTask =
    tmp::Key_TypePair<AABBFlag | OutletFlag | BouncebackFlag,
                      moment::rhoU<CELL, true>>;
  using RhoUTaskSelector = TaskSelector<std::uint8_t, CELL, RhoUTask>;
  using CollisionTask =
    tmp::Key_TypePair<AABBFlag | BouncebackFlag | InletFlag | OutletFlag,
                      collision::BGK<moment::useFieldrhoU<CELL>,
                                     equilibrium::SecondOrder<CELL>>>;
  using CollisionSelector = TaskSelector<std::uint8_t, CELL, CollisionTask>;

  static BaseConverter<T> makeConverter(const Params& p) {
    BaseConverter<T> conv(LatSet::cs2);
    conv.SimplifiedConverterFromRT(p.nx, p.u_inlet, p.tau);
    return conv;
  }

  static void clampCylinderGeometry(const Params& p, T& cx, T& cy, T& radius) {
    const T max_radius = T(std::min(p.nx, p.ny)) * T(0.25);
    radius = std::min(std::max(radius, T(1)), max_radius);
    const T margin = std::max(radius, T(4));
    cx = std::min(std::max(cx, radius + margin), T(p.nx) - radius - margin);
    cy = std::min(std::max(cy, radius + margin), T(p.ny) - radius - margin);
  }

  static void clampFlowParams(const Params& p, T& u_inlet, T& tau) {
    u_inlet = std::min(std::max(u_inlet, kMinUInlet), kMaxUInlet);
    tau = std::min(std::max(tau, kMinTau), kMaxTau);
    const T diameter = T(2) * p.radius;
    const T min_nu = u_inlet * diameter / kMaxRe;
    const T min_tau = T(0.5) + T(3) * min_nu;
    if (min_tau > kMaxTau) {
      tau = kMaxTau;
      const T nu = (tau - T(0.5)) / T(3);
      u_inlet = std::min(u_inlet, kMaxRe * nu / diameter);
    } else if (tau + T(1e-6) < min_tau) {
      tau = min_tau;
    }
  }

  static T maxStableRadius(const Params& p) {
    const T nu = (p.tau - T(0.5)) / T(3);
    if (p.u_inlet <= T(0) || nu <= T(0)) {
      return T(std::min(p.nx, p.ny)) * T(0.25);
    }
    return kMaxRe * nu / (T(2) * p.u_inlet);
  }

  static void clampCylinder(const Params& p, T& cx, T& cy, T& radius) {
    const T max_radius =
      std::max(std::min(T(std::min(p.nx, p.ny)) * T(0.25), maxStableRadius(p)), T(1));
    radius = std::min(std::max(radius, T(1)), max_radius);
    const T margin = std::max(radius, T(4));
    cx = std::min(std::max(cx, radius + margin), T(p.nx) - radius - margin);
    cy = std::min(std::max(cy, radius + margin), T(p.ny) - radius - margin);
  }

  static Params normalizeParams(Params p) {
    clampCylinderGeometry(p, p.cx, p.cy, p.radius);
    clampFlowParams(p, p.u_inlet, p.tau);
    clampCylinder(p, p.cx, p.cy, p.radius);
    return p;
  }

  std::size_t ownedId(int i, int j) const;
  void paintFlags();
  void applyInletVelocity();
  void initFlow();
  void setEquilibriumCell(std::size_t id);
  void rebuildBoundaries();
  void updateSolidMask();

  Params _params;
  BaseConverter<T> _conv;
  AABB<T, 2> _domain;
  BlockGeometry2D<T> _geo;
  BlockFieldManager<FLAG, T, 2> _flagFM;
  ValuePack<T, Vector<T, 2>, T> _initValues;
  LATTICE _lattice;
  BBLikeFixedBlockBdManager<bounceback::normal<CELL>, LATTICE, BlockFieldManager<FLAG, T, 2>>
    _nsBB;
  BBLikeFixedBlockBdManager<bounceback::movingwall<CELL>, LATTICE,
                            BlockFieldManager<FLAG, T, 2>>
    _nsInlet;
  BBLikeFixedBlockBdManager<outlet_fixed_pressure<CELL>, LATTICE,
                            BlockFieldManager<FLAG, T, 2>>
    _nsOutlet;
  FixedPeriodicBoundaryManager<LATTICE, BlockFieldManager<FLAG, T, 2>>
    _nsPeriodic;
  BlockBoundaryManager _boundary;

  std::vector<std::uint8_t> _solid;
  std::vector<float> _velocity;
  std::vector<float> _rho;
  std::vector<std::uint8_t> _mask;
  std::int64_t _steps = 0;
};

}  // namespace flbdemo
