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
 * You should have received a copy of the GNU General Public License along with
 * FreeLB. If not, see <https://www.gnu.org/licenses/>.
 *
 */

// test_sim.h -- shared scene helpers for the single-phase cavity tests.
//
// The box cavity, its flag layout (bulk inside, bounce-back on the surface,
// moving lid on the top face), the RT-unit converter and the lid velocity are
// the same in every cavity test; the decomposition, step order and assertions
// stay in each test.

#pragma once

#include <cstddef>
#include <cstdint>

#include "freelb.h"
#include "freelb.hh"

namespace flbtest {

inline constexpr std::uint8_t VoidFlag = std::uint8_t(1);
inline constexpr std::uint8_t AABBFlag = std::uint8_t(2);
inline constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
inline constexpr std::uint8_t BBMovingWallFlag = std::uint8_t(8);

template <typename T, unsigned int D>
inline AABB<T, D> boxDomain(int Ni, int Nj, int Nk = 1) {
  if constexpr (D == 2) {
    return AABB<T, 2>(Vector<T, 2>{}, Vector<T, 2>{T(Ni), T(Nj)});
  } else {
    return AABB<T, 3>(Vector<T, 3>{}, Vector<T, 3>{T(Ni), T(Nj), T(Nk)});
  }
}

// One-cell layer on the high face of `lidAxis`, one cell in from every other
// domain face (the domain wall layer stays solid).
template <typename T, unsigned int D>
inline AABB<T, D> movingLid(const AABB<T, D>& domain, int lidAxis) {
  Vector<T, D> lo = domain.getMin();
  Vector<T, D> hi = domain.getMax();
  for (unsigned int a = 0; a < D; ++a) {
    if (static_cast<int>(a) == lidAxis) {
      lo[a] = hi[a] - T(1);
    } else {
      lo[a] += T(1);
      hi[a] -= T(1);
    }
  }
  return AABB<T, D>(lo, hi);
}

template <typename LatSet>
inline BaseConverter<typename LatSet::FloatType> makeCavityConverter(int N) {
  using T = typename LatSet::FloatType;
  BaseConverter<T> conv(LatSet::cs2);
  conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(N), T(0.1), T(0.02));
  return conv;
}

template <typename LatSet, typename FlagMgr>
inline void initCavityFlags(FlagMgr& flags, const AABB<typename LatSet::FloatType, LatSet::d>& cavity,
                            const AABB<typename LatSet::FloatType, LatSet::d>& toplid) {
  flags.forEach(cavity,
                [](FLAG& field, std::size_t id) { field.SetField(id, AABBFlag); });
  flags.template SetupBoundary<LatSet>(cavity, BouncebackFlag);
  flags.forEach(toplid, [](FLAG& field, std::size_t id) {
    if (util::isFlag(field.get(id), BouncebackFlag))
      field.SetField(id, BBMovingWallFlag);
  });
}

template <typename LatSet, typename Lattice, typename FlagMgr>
inline void setLidVelocity(Lattice& lattice, const FlagMgr& flags,
                           const AABB<typename LatSet::FloatType, LatSet::d>& toplid,
                           BaseConverter<typename LatSet::FloatType>& conv,
                           typename LatSet::FloatType u = typename LatSet::FloatType(0.1)) {
  using T = typename LatSet::FloatType;
  Vector<T, LatSet::d> uRT{};
  uRT[0] = u;
  const Vector<T, LatSet::d> latU = conv.getLatticeU(uRT);
  lattice.template getField<VELOCITY<T, LatSet::d>>().forEach(
    toplid, flags, BBMovingWallFlag,
    [&](auto& field, std::size_t id) { field.SetField(id, latU); });
}

}  // namespace flbtest
