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
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
 * PARTICULAR PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with FreeLB. If
 * not, see <https://www.gnu.org/licenses/>.
 *
 */

// link_bc_channel.cpp
//
// B4 channel baselines, two cases in one binary because they share the same
// periodic channel fixture:
//   accuracy -- plane Poiseuille, body-force driven, walls at q=0.25 / q=0.75
//   moving   -- Couette flow with the top wall moving at Uw
// Both run 6000 steps on the same 16 x 16 x 8 domain and use the link table
// built from the two STL slabs.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <unordered_map>

#include "freelb.h"
#include "freelb.hh"
#include "boundary/link_bc.h"

#include "../../test_util.h"

using T = FLOAT;
using LatSet = D3Q19<T>;

int Thread_Num = 1;

namespace {

constexpr std::uint8_t VoidFlag = std::uint8_t(1);
constexpr std::uint8_t BulkFlag = std::uint8_t(2);
constexpr std::uint8_t PeriodicFlag = std::uint8_t(4);
constexpr int Nx = 16;
constexpr int Ny = 16;
constexpr int Nz = 8;
constexpr T ZDomain0 = T(0.25);
constexpr T ZDomain1 = T(8.25);
constexpr T Wall0 = T(0.5);
constexpr T Wall1 = T(8.5);
constexpr int Steps = 6000;

constexpr T ForceX = T(1e-6);
constexpr T Uw = T(0.01);

flbgeo::VoxelGeometry<T> makeRecord() {
  const AABB<T, 3> domain(Vector<T, 3>{T(0), T(0), ZDomain0},
                          Vector<T, 3>{T(Nx), T(Ny), ZDomain1});
  flbgeo::VoxelGeometryBuilder<T> builder(Nx, Ny, Nz, domain, T(1), T(1.5));
  builder.addBox(domain, 1, 1, flbgeo::VoxelRole::Domain);
  StlReader<T> low("../link_bc/stl/slab_low.stl", T(1), T(1), 2);
  StlReader<T> high("../link_bc/stl/slab_high.stl", T(1), T(1), 2);
  builder.addStl(low, 2, 2, flbgeo::VoxelRole::Solid, true);
  builder.addStl(high, 3, 3, flbgeo::VoxelRole::Solid, true);
  return builder.build();
}

// Periodic x/y faces.  The face layer is painted with both the fluid and the
// periodic bit; the link table keeps a face cell's wall links that stay inside
// the domain and leaves the ones that cross the periodic axis to the periodic
// copy.
template <typename FlagFM>
void paintPeriodic(FlagFM& flagFM) {
  const AABB<T, 3> left(Vector<T, 3>{T(0), T(0), ZDomain0},
                        Vector<T, 3>{T(1), T(Ny), ZDomain1});
  const AABB<T, 3> right(Vector<T, 3>{T(Nx - 1), T(0), ZDomain0},
                         Vector<T, 3>{T(Nx), T(Ny), ZDomain1});
  const AABB<T, 3> bottom(Vector<T, 3>{T(0), T(0), ZDomain0},
                          Vector<T, 3>{T(Nx), T(1), ZDomain1});
  const AABB<T, 3> top(Vector<T, 3>{T(0), T(Ny - 1), ZDomain0},
                       Vector<T, 3>{T(Nx), T(Ny), ZDomain1});
  auto makePeriodic = [&](const AABB<T, 3>& box) {
    flagFM.forEach(box, [&](FLAG& field, std::size_t id) {
      if (util::isFlag(field.get(id), BulkFlag)) {
        field.SetField(id, std::uint8_t(BulkFlag | PeriodicFlag));
      }
    });
  };
  makePeriodic(left);
  makePeriodic(right);
  makePeriodic(bottom);
  makePeriodic(top);
}

template <typename PeriodicManager>
void setupPeriodicPairs(PeriodicManager& periodic) {
  const AABB<T, 3> left(Vector<T, 3>{T(0), T(0), ZDomain0},
                        Vector<T, 3>{T(1), T(Ny), ZDomain1});
  const AABB<T, 3> right(Vector<T, 3>{T(Nx - 1), T(0), ZDomain0},
                         Vector<T, 3>{T(Nx), T(Ny), ZDomain1});
  const AABB<T, 3> bottom(Vector<T, 3>{T(0), T(0), ZDomain0},
                          Vector<T, 3>{T(Nx), T(1), ZDomain1});
  const AABB<T, 3> top(Vector<T, 3>{T(0), T(Ny - 1), ZDomain0},
                       Vector<T, 3>{T(Nx), T(Ny), ZDomain1});
  periodic.Setup(left, NbrDirection::XN, right, NbrDirection::XP);
  periodic.Setup(bottom, NbrDirection::YN, top, NbrDirection::YP);
  // The x and y faces share the corner column, whose diagonal populations
  // come from the diagonal partner; a face pair alone cannot supply them.
  const AABB<T, 3> cornerLL(Vector<T, 3>{T(0), T(0), ZDomain0},
                            Vector<T, 3>{T(1), T(1), ZDomain1});
  const AABB<T, 3> cornerLR(Vector<T, 3>{T(Nx - 1), T(0), ZDomain0},
                            Vector<T, 3>{T(Nx), T(1), ZDomain1});
  const AABB<T, 3> cornerUL(Vector<T, 3>{T(0), T(Ny - 1), ZDomain0},
                            Vector<T, 3>{T(1), T(Ny), ZDomain1});
  const AABB<T, 3> cornerUR(Vector<T, 3>{T(Nx - 1), T(Ny - 1), ZDomain0},
                            Vector<T, 3>{T(Nx), T(Ny), ZDomain1});
  periodic.Setup(cornerLL, NbrDirection::XN | NbrDirection::YN, cornerUR,
                 NbrDirection::XP | NbrDirection::YP);
  periodic.Setup(cornerLR, NbrDirection::XP | NbrDirection::YN, cornerUL,
                 NbrDirection::XN | NbrDirection::YP);
}

template <typename Geo>
auto makeCellId(const Geo& geo) {
  const auto& block = geo.getBlock(0);
  const int overlap = block.getOverlap();
  return [&block, overlap](int x, int y, int z) {
    return block.getIndex(Vector<int, 3>{x + overlap, y + overlap, z + overlap});
  };
}

// ---------------------------------------------------------------------------
// accuracy: plane Poiseuille, constant body force along x
// ---------------------------------------------------------------------------
void runAccuracy() {
  const flbgeo::VoxelGeometry<T> record = makeRecord();
  CHECK(record.countRole(flbgeo::VoxelRole::Domain) > 0);
  CHECK(record.getBandSize() > 0);

  BlockGeometry3D<T> geo(Nx, Ny, Nz, 1, record.getDomain(), record.getVoxelSize(), 1);
  BlockFieldManager<FLAG, T, 3> flagFM(geo, VoidFlag);
  flbgeo::writeVoxelFlags(record, flagFM, BulkFlag, VoidFlag);
  paintPeriodic(flagFM);

  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>,
                          FORCE<T, LatSet::d>>;
  using CELL = Cell<T, LatSet, FIELDS>;
  using BulkTask =
    tmp::Key_TypePair<BulkFlag,
                      collision::BGKForce<moment::forcerhoU<CELL, force::Force<CELL>>,
                                          equilibrium::SecondOrder<CELL>,
                                          force::Force<CELL>>>;
  using PeriodicBulkTask =
    tmp::Key_TypePair<BulkFlag | PeriodicFlag,
                      collision::BGKForce<moment::forcerhoU<CELL, force::Force<CELL>>,
                                          equilibrium::SecondOrder<CELL>,
                                          force::Force<CELL>>>;
  using TaskCollection = tmp::TupleWrapper<BulkTask, PeriodicBulkTask>;
  using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;
  using RhoUTask =
    tmp::Key_TypePair<BulkFlag, moment::forcerhoU<CELL, force::Force<CELL>, true>>;
  using PeriodicRhoUTask =
    tmp::Key_TypePair<BulkFlag | PeriodicFlag,
                      moment::forcerhoU<CELL, force::Force<CELL>, true>>;
  using RhoUTaskCollection = tmp::TupleWrapper<RhoUTask, PeriodicRhoUTask>;
  using TaskSelectorRhoU =
    tmp::TaskSelector<RhoUTaskCollection, std::uint8_t, CELL>;

  BaseConverter<T> conv(LatSet::cs2);
  conv.SimplifiedConverterFromRT(Nx, T(0.1), T(0.56));
  ValuePack initValues(conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{},
                       Vector<T, LatSet::d>{ForceX, T(0), T(0)});
  BlockLatticeManager<T, LatSet, FIELDS> NSLattice(geo, initValues, conv);

  FixedPeriodicBoundaryManager<decltype(NSLattice), decltype(flagFM)> NS_Peri(
    "NS_Peri", NSLattice, flagFM, PeriodicFlag, VoidFlag);
  setupPeriodicPairs(NS_Peri);

  flbbc::InterpolatedBBManager<decltype(NSLattice), decltype(flagFM)> ibb(
    NSLattice, flagFM, record, VoidFlag, PeriodicFlag, nullptr, nullptr,
    std::uint8_t{3});
  CHECK(ibb.getLinkCount() > 0);

  const auto cellId = makeCellId(geo);
  auto findWallLink = [&](std::size_t id, int cz, T& fraction,
                          std::uint16_t& entity) -> bool {
    for (const flbbc::SurfaceLink<T>& link : ibb.getLinks(0)) {
      if (link.CellId != id) continue;
      const auto c = latset::c<LatSet>(link.Direction);
      if (c[2] != cz) continue;
      fraction = link.Fraction;
      entity = link.Entity;
      return true;
    }
    return false;
  };
  T bottomQ{};
  T topQ{};
  std::uint16_t bottomEntity{};
  std::uint16_t topEntity{};
  CHECK(findWallLink(cellId(8, 8, 0), -1, bottomQ, bottomEntity));
  CHECK(findWallLink(cellId(8, 8, Nz - 1), 1, topQ, topEntity));
  CHECK_NEAR(bottomQ, T(0.25), T(1e-9));
  CHECK_NEAR(topQ, T(0.75), T(1e-9));
  CHECK_EQ(bottomEntity, std::uint16_t{2});
  CHECK_EQ(topEntity, std::uint16_t{3});

  // Plain ordering: collide, refresh the periodic faces, stream, then apply
  // the wall links (the same position as BBLike in the plain schedule).
  for (int step = 0; step < Steps; ++step) {
    NSLattice.ApplyCellDynamics<NSTask>(flagFM);
    NS_Peri.Apply();
    NSLattice.Stream();
    ibb.Apply();
  }
  NSLattice.ApplyCellDynamics<TaskSelectorRhoU>(flagFM);

  const auto& vel =
    NSLattice.getBlockLat(0).template getField<VELOCITY<T, LatSet::d>>();
  std::array<T, Nz> u{};
  T umax{};
  for (int z = 0; z < Nz; ++z) {
    u[z] = vel.get(cellId(8, 8, z))[0];
    umax = std::max(umax, std::abs(u[z]));
  }
  CHECK(umax > T(0));
  // Steady plane Poiseuille: umax = F H^2 / (8 nu).  Here F = ForceX,
  // H = Wall1 - Wall0 = 8, nu = cs2 * (tau - 0.5) = (1/3) * 0.06 = 0.02.
  // The profile test normalises by umax, so this pins the absolute magnitude.
  const T umaxAnalytic =
    ForceX * (Wall1 - Wall0) * (Wall1 - Wall0) / (T(8) * T(0.02));
  CHECK(std::abs(umax - umaxAnalytic) < T(2e-5));
  T err{};
  for (int z = 0; z < Nz; ++z) {
    const T zc = ZDomain0 + T(z) + T(0.5);
    const T shape = T(4) * (zc - Wall0) * (Wall1 - zc) /
                    ((Wall1 - Wall0) * (Wall1 - Wall0));
    const T d = u[z] / umax - shape;
    err += d * d;
  }
  err = std::sqrt(err / T(Nz));

  std::cout << "[link_bc_channel:accuracy] links=" << ibb.getLinkCount()
            << " bottom_q=" << bottomQ << " top_q=" << topQ << " umax=" << umax
            << " profile_l2=" << err << std::endl;

  CHECK(err < T(0.06));
}

// ---------------------------------------------------------------------------
// moving: Couette flow, top wall (entity 3) moves along x with Uw
// ---------------------------------------------------------------------------
void runMoving() {
  const flbgeo::VoxelGeometry<T> record = makeRecord();
  CHECK(record.getBandSize() > 0);

  BlockGeometry3D<T> geo(Nx, Ny, Nz, 1, record.getDomain(), record.getVoxelSize(), 1);
  BlockFieldManager<FLAG, T, 3> flagFM(geo, VoidFlag);
  flbgeo::writeVoxelFlags(record, flagFM, BulkFlag, VoidFlag);
  paintPeriodic(flagFM);

  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  using CELL = Cell<T, LatSet, FIELDS>;
  using BulkTask =
    tmp::Key_TypePair<BulkFlag,
                      collision::BGK<moment::rhoU<CELL>,
                                     equilibrium::SecondOrder<CELL>>>;
  using PeriodicBulkTask =
    tmp::Key_TypePair<BulkFlag | PeriodicFlag,
                      collision::BGK<moment::rhoU<CELL>,
                                     equilibrium::SecondOrder<CELL>>>;
  using TaskCollection = tmp::TupleWrapper<BulkTask, PeriodicBulkTask>;
  using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;
  using RhoUTask = tmp::Key_TypePair<BulkFlag, moment::rhoU<CELL, true>>;
  using PeriodicRhoUTask =
    tmp::Key_TypePair<BulkFlag | PeriodicFlag, moment::rhoU<CELL, true>>;
  using RhoUTaskCollection = tmp::TupleWrapper<RhoUTask, PeriodicRhoUTask>;
  using TaskSelectorRhoU =
    tmp::TaskSelector<RhoUTaskCollection, std::uint8_t, CELL>;

  BaseConverter<T> conv(LatSet::cs2);
  conv.SimplifiedConverterFromRT(Nx, T(0.1), T(0.56));
  ValuePack initValues(conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
  BlockLatticeManager<T, LatSet, FIELDS> NSLattice(geo, initValues, conv);

  FixedPeriodicBoundaryManager<decltype(NSLattice), decltype(flagFM)> NS_Peri(
    "NS_Peri", NSLattice, flagFM, PeriodicFlag, VoidFlag);
  setupPeriodicPairs(NS_Peri);

  std::unordered_map<std::uint16_t, Vector<T, 3>> wallVelocities;
  wallVelocities.emplace(std::uint16_t{3}, Vector<T, 3>{Uw, T(0), T(0)});
  flbbc::InterpolatedBBManager<decltype(NSLattice), decltype(flagFM)> ibb(
    NSLattice, flagFM, record, VoidFlag, PeriodicFlag, &wallVelocities, nullptr,
    std::uint8_t{3});
  CHECK(ibb.getLinkCount() > 0);

  const auto cellId = makeCellId(geo);
  auto findWallLink = [&](std::size_t id, int cz) -> const flbbc::SurfaceLink<T>* {
    for (const flbbc::SurfaceLink<T>& link : ibb.getLinks(0)) {
      if (link.CellId != id) continue;
      const auto c = latset::c<LatSet>(link.Direction);
      if (c[2] == cz) return &link;
    }
    return nullptr;
  };
  const flbbc::SurfaceLink<T>* bottomLink = findWallLink(cellId(8, 8, 0), -1);
  const flbbc::SurfaceLink<T>* topLink = findWallLink(cellId(8, 8, Nz - 1), 1);
  CHECK(bottomLink != nullptr);
  CHECK(topLink != nullptr);
  CHECK_NEAR(bottomLink->Fraction, T(0.25), T(1e-9));
  CHECK_NEAR(topLink->Fraction, T(0.75), T(1e-9));
  CHECK_EQ(bottomLink->Entity, std::uint16_t{2});
  CHECK_EQ(topLink->Entity, std::uint16_t{3});
  CHECK_NEAR(bottomLink->WallVelocity[0], T(0), T(1e-12));
  CHECK_NEAR(topLink->WallVelocity[0], Uw, T(1e-12));

  for (int step = 0; step < Steps; ++step) {
    NSLattice.ApplyCellDynamics<NSTask>(flagFM);
    NS_Peri.Apply();
    NSLattice.Stream();
    ibb.Apply();
  }
  NSLattice.ApplyCellDynamics<TaskSelectorRhoU>(flagFM);

  const auto& vel =
    NSLattice.getBlockLat(0).template getField<VELOCITY<T, LatSet::d>>();
  T err{};
  // least-squares slope over the interior layers, relative to the analytic
  // Couette slope: separates a uniform deficit from a near-wall kink
  T n{}, sz{}, szz{}, su{}, szu{};
  for (int z = 0; z < Nz; ++z) {
    const T zc = ZDomain0 + T(z) + T(0.5);
    const T expected = Uw * (zc - Wall0) / (Wall1 - Wall0);
    const T d = (vel.get(cellId(8, 8, z))[0] - expected) / Uw;
    err += d * d;
    const T u = vel.get(cellId(8, 8, z))[0];
    n += T(1);
    sz += zc;
    szz += zc * zc;
    su += u;
    szu += zc * u;
  }
  err = std::sqrt(err / T(Nz));
  const T slope = (n * szu - sz * su) / (n * szz - sz * sz);
  const T slopeRatio = slope / (Uw / (Wall1 - Wall0));

  std::cout << "[link_bc_channel:moving] links=" << ibb.getLinkCount()
            << " bottom_q=" << bottomLink->Fraction
            << " top_q=" << topLink->Fraction << " profile_l2=" << err
            << " slope_ratio=" << slopeRatio << std::endl;

  CHECK(err < T(0.10));
  // A uniform velocity deficit (e.g. the moving wall applied with the wrong
  // magnitude) cancels out of the profile L2 once it is normalised, so pin the
  // absolute slope as well.
  CHECK(std::abs(slopeRatio - T(1)) < T(0.02));
}

}  // namespace

int main() {
  runAccuracy();
  runMoving();
  return flbtest::summary("feature/link_bc_channel");
}
