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

// cylinder2d_sim.hh

#pragma once

#include "cylinder2d_sim.h"
#include "geometry/geometry.hh"
#include "data_struct/field_struct.hh"
#include "data_struct/block_lattice.hh"
#include "lbm/unit_converter.hh"
#include "parallel/mpi_manager.hh"

namespace flbdemo {

template <typename T>
Cylinder2DSim<T>::Cylinder2DSim(const Params& params)
    : _params(normalizeParams(params)),
      _conv(makeConverter(_params)),
      _domain(Vector<T, 2>{}, Vector<T, 2>{T(_params.nx), T(_params.ny)}),
      _geo(_params.nx, _params.ny, 1, _domain, T(1)),
      _flagFM(_geo, VoidFlag),
      _initValues(_conv.getLatRhoInit(), Vector<T, 2>{}, T{}),
      _lattice(_geo, _initValues, _conv),
      _nsBB("NS_BB", _lattice, _flagFM, BouncebackFlag, VoidFlag),
      _nsInlet("NS_Inlet", _lattice, _flagFM, InletFlag, VoidFlag),
      _nsOutlet("NS_Outlet", _lattice, _flagFM, OutletFlag, VoidFlag),
      _nsPeriodic("NS_Periodic", _lattice, _flagFM, PeriodicFlag, VoidFlag),
      _boundary(&_nsBB, &_nsInlet, &_nsOutlet) {
  const std::size_t owned = static_cast<std::size_t>(_params.nx) * _params.ny;
  _solid.assign(owned, 0);
  _velocity.assign(owned * 2, 0.0f);
  _rho.assign(owned, 0.0f);
  _mask.assign(owned, 0);
  paintFlags();
  {
    const AABB<T, 2> bottom(Vector<T, 2>{T(0), T(0)},
                            Vector<T, 2>{T(_params.nx), T(1)});
    const AABB<T, 2> top(Vector<T, 2>{T(0), T(_params.ny - 1)},
                         Vector<T, 2>{T(_params.nx), T(_params.ny)});
    _nsPeriodic.Init();
    _nsPeriodic.Setup(bottom, NbrDirection::YN, top, NbrDirection::YP);
  }
  initFlow();
  updateSolidMask();
  rebuildBoundaries();
  updateOutput();
}

template <typename T>
std::size_t Cylinder2DSim<T>::ownedId(int i, int j) const {
  const auto& block = _geo.getBlock(0);
  const int overlap = block.getOverlap();
  return static_cast<std::size_t>(j + overlap) * static_cast<std::size_t>(block.getNx()) +
         static_cast<std::size_t>(i + overlap);
}

template <typename T>
void Cylinder2DSim<T>::paintFlags() {
  // Reset the domain to bulk fluid first so no stale obstacle remains.
  _flagFM.forEach(_domain, [](FLAG& field, std::size_t id) {
    field.SetField(id, AABBFlag);
  });
  // Top/bottom are periodic, so their halo rows must not look like void to
  // SetupBoundary or the inlet/outlet outflow scan.  Paint the owned-x part of
  // each y halo with a non-void, non-task flag; the corner halo cells stay
  // void so inlet/outlet corner cells keep their x-face outflow directions.
  const AABB<T, 2> bottomHalo(Vector<T, 2>{T(0), T(-1)},
                              Vector<T, 2>{T(_params.nx), T(0)});
  const AABB<T, 2> topHalo(Vector<T, 2>{T(0), T(_params.ny)},
                           Vector<T, 2>{T(_params.nx), T(_params.ny + 1)});
  auto markHalo = [](FLAG& field, std::size_t id) {
    field.SetField(id, HaloFlag);
  };
  _flagFM.forEach(bottomHalo, markHalo);
  _flagFM.forEach(topHalo, markHalo);
  const Circle<T> circle(_params.radius, Vector<T, 2>{_params.cx, _params.cy});
  _flagFM.forEach(circle, [](FLAG& field, std::size_t id) {
    field.SetField(id, VoidFlag);
  });
  // Mark fluid cells adjacent to void (inlet/outlet faces and cylinder surface).
  _flagFM.template SetupBoundary<LatSet>(AABBFlag, VoidFlag, BouncebackFlag);
  // Top/bottom rows are periodic bulk; inlet/outlet span the full height.
  const AABB<T, 2> bottom(Vector<T, 2>{T(0), T(0)},
                          Vector<T, 2>{T(_params.nx), T(1)});
  const AABB<T, 2> top(Vector<T, 2>{T(0), T(_params.ny - 1)},
                       Vector<T, 2>{T(_params.nx), T(_params.ny)});
  auto markPeriodic = [](FLAG& field, std::size_t id) {
    if (util::isFlag(field.get(id), AABBFlag)) {
      field.SetField(id, std::uint8_t(AABBFlag | PeriodicFlag));
    }
  };
  _flagFM.forEach(bottom, markPeriodic);
  _flagFM.forEach(top, markPeriodic);
  const AABB<T, 2> left(Vector<T, 2>{T(0), T(0)},
                        Vector<T, 2>{T(1), T(_params.ny)});
  const AABB<T, 2> right(Vector<T, 2>{T(_params.nx - 1), T(0)},
                         Vector<T, 2>{T(_params.nx), T(_params.ny)});
  _flagFM.forEach(left, [](FLAG& field, std::size_t id) {
    if (util::isFlag(field.get(id), BouncebackFlag)) field.SetField(id, InletFlag);
  });
  _flagFM.forEach(right, [](FLAG& field, std::size_t id) {
    if (util::isFlag(field.get(id), BouncebackFlag)) field.SetField(id, OutletFlag);
  });
}

template <typename T>
void Cylinder2DSim<T>::applyInletVelocity() {
  // A perfectly symmetric inlet, cylinder and lattice keep the wake exactly
  // symmetric for tens of thousands of steps.  A 5% periodic transverse
  // perturbation (zero net flux) seeds the antisymmetric shedding mode so the
  // Karman wake appears within the demo preheat window.
  const T shear_eps = T(0.05);
  const T two_pi = T(6.283185307179586);
  const auto& block = _geo.getBlock(0);
  const int nxb = block.getNx();
  const int overlap = block.getOverlap();
  _lattice.template getField<VELOCITY<T, 2>>().forEach(
    _flagFM, InletFlag, [&](auto& field, std::size_t id) {
      const int j = static_cast<int>(id) / nxb - overlap;
      const T y = T(j) + T(0.5);
      const T shear = T(1) + shear_eps * std::sin(two_pi * y / T(_params.ny));
      field.SetField(id, Vector<T, 2>{_params.u_inlet * shear, T(0)});
    });
}

template <typename T>
void Cylinder2DSim<T>::setEquilibriumCell(std::size_t id) {
  BLOCKLATTICE& blat = _lattice.getBlockLat(0);
  CELLTYPE cell(id, blat);
  const T rho0 = _conv.getLatRhoInit();
  const Vector<T, 2> u0{};
  std::array<T, LatSet::q> feq{};
  equilibrium::SecondOrder<CELLTYPE>::apply(feq, rho0, u0);
  for (unsigned int k = 0; k < LatSet::q; ++k) cell[k] = feq[k];
  cell.template get<typename CELLTYPE::GenericRho>() = rho0;
  cell.template get<VELOCITY<T, 2>>() = u0;
}

template <typename T>
void Cylinder2DSim<T>::initFlow() {
  BLOCKLATTICE& blat = _lattice.getBlockLat(0);
  const std::size_t n = blat.getN();
  const T rho0 = _conv.getLatRhoInit();
  const Vector<T, 2> u0{};
  CELLTYPE cell(0, blat);
  for (std::size_t id = 0; id < n; ++id) {
    cell.setId(id);
    for (unsigned int k = 0; k < LatSet::q; ++k) {
      cell[k] = rho0 * latset::w<LatSet>(k);
    }
    cell.template get<typename CELLTYPE::GenericRho>() = rho0;
    cell.template get<VELOCITY<T, 2>>() = u0;
  }
  applyInletVelocity();
  // Start the inlet populations at the equilibrium of the imposed profile
  // instead of rest equilibrium, so the first collision has a consistent
  // density and momentum.
  const auto& flags = _flagFM.getBlockField(0).getField(0);
  const auto& ufield =
    _lattice.template getField<VELOCITY<T, 2>>().getBlockField(0).getField(0);
  for (std::size_t id = 0; id < n; ++id) {
    if (!util::isFlag(flags[id], InletFlag)) continue;
    cell.setId(id);
    const Vector<T, 2> u = ufield[id];
    std::array<T, LatSet::q> feq{};
    equilibrium::SecondOrder<CELLTYPE>::apply(feq, rho0, u);
    for (unsigned int k = 0; k < LatSet::q; ++k) cell[k] = feq[k];
  }
}

template <typename T>
void Cylinder2DSim<T>::updateSolidMask() {
  const auto& flags = _flagFM.getBlockField(0).getField(0);
  for (int j = 0; j < _params.ny; ++j) {
    for (int i = 0; i < _params.nx; ++i) {
      const std::size_t idx = static_cast<std::size_t>(j) * _params.nx + i;
      _solid[idx] =
        util::isFlag(flags[ownedId(i, j)], VoidFlag) ? std::uint8_t(1) : std::uint8_t(0);
    }
  }
}

template <typename T>
void Cylinder2DSim<T>::rebuildBoundaries() {
  _nsBB.Init();
  _nsInlet.Init();
  _nsOutlet.Init();
  _nsPeriodic.Rebuild();
}

template <typename T>
void Cylinder2DSim<T>::reset() {
  paintFlags();
  initFlow();
  updateSolidMask();
  rebuildBoundaries();
  _steps = 0;
  updateOutput();
}

template <typename T>
void Cylinder2DSim<T>::resetWithParams(T u_inlet, T tau) {
  clampFlowParams(_params, u_inlet, tau);
  _params.u_inlet = u_inlet;
  _params.tau = tau;
  _conv.SimplifiedConverterFromRT(_params.nx, _params.u_inlet, _params.tau);
  _lattice.Init();
  rebuildBoundaries();
  initFlow();
  _steps = 0;
  updateOutput();
}

template <typename T>
void Cylinder2DSim<T>::setCylinder(T cx, T cy, T radius) {
  clampCylinder(_params, cx, cy, radius);
  const std::vector<std::uint8_t> old_solid = _solid;

  _params.cx = cx;
  _params.cy = cy;
  _params.radius = radius;
  paintFlags();
  applyInletVelocity();

  const auto& flags = _flagFM.getBlockField(0).getField(0);
  // Only cells that changed from solid to fluid need a fresh equilibrium;
  // all other populations are kept (hot start).
  for (int j = 0; j < _params.ny; ++j) {
    for (int i = 0; i < _params.nx; ++i) {
      const std::size_t idx = static_cast<std::size_t>(j) * _params.nx + i;
      const bool new_solid = util::isFlag(flags[ownedId(i, j)], VoidFlag);
      if (old_solid[idx] && !new_solid) setEquilibriumCell(ownedId(i, j));
      _solid[idx] = new_solid ? std::uint8_t(1) : std::uint8_t(0);
    }
  }
  rebuildBoundaries();
  updateOutput();
}

template <typename T>
void Cylinder2DSim<T>::refreshMacroscopic() {
  _lattice.template ApplyCellDynamics<RhoUTaskSelector>(_flagFM);
}

template <typename T>
void Cylinder2DSim<T>::step(int n) {
  if (n <= 0) return;
  for (int s = 0; s < n; ++s) {
    _lattice.template ApplyCellDynamics<RhoUTaskSelector>(_flagFM);
    _lattice.template ApplyCellDynamics<CollisionSelector>(_flagFM);
    _nsPeriodic.Apply();
    _lattice.Stream();
    _boundary.Apply();
    _lattice.FullCommunicate();
  }
  _steps += n;
  updateOutput();
}

template <typename T>
void Cylinder2DSim<T>::updateOutput() {
  BLOCKLATTICE& blat = _lattice.getBlockLat(0);
  const auto& flags = _flagFM.getBlockField(0).getField(0);
  CELLTYPE cell(0, blat);
  for (int j = 0; j < _params.ny; ++j) {
    for (int i = 0; i < _params.nx; ++i) {
      const std::size_t idx = static_cast<std::size_t>(j) * _params.nx + i;
      const std::size_t id = ownedId(i, j);
      if (util::isFlag(flags[id], VoidFlag)) {
        _mask[idx] = 1;
        _velocity[2 * idx] = 0.0f;
        _velocity[2 * idx + 1] = 0.0f;
        _rho[idx] = 0.0f;
        continue;
      }
      _mask[idx] = 0;
      cell.setId(id);
      T rho = T{};
      Vector<T, 2> u{};
      for (unsigned int k = 0; k < LatSet::q; ++k) {
        const T fk = cell[k];
        rho += fk;
        u += latset::c<LatSet>(k) * fk;
      }
      if (rho > T(0) && std::isfinite(static_cast<double>(rho))) {
        u /= rho;
      } else {
        rho = T{};
        u = Vector<T, 2>{};
      }
      _velocity[2 * idx] = static_cast<float>(u[0]);
      _velocity[2 * idx + 1] = static_cast<float>(u[1]);
      _rho[idx] = static_cast<float>(rho);
    }
  }
}

}  // namespace flbdemo
