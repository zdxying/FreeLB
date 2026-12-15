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

// boundary_spec.h
// Static metadata for a boundary condition: where it runs in the step, whether
// it is cell-local or relation-based, and which execution backends support it.
// This header carries no geometry or lattice dependencies so both local tasks
// and relation managers can share one vocabulary.

#pragma once

#include <cstdint>

namespace flbbc {

// Where the boundary operation sits in the update sequence.  A schedule can
// reject a pipeline whose declared phase does not match its loop order.
enum class BoundaryPhase : std::uint8_t {
  PreStream,
  InCollision,
  PostStream,
  Exchange,
};

// Cell: reads and writes one cell (plus its own previous populations).
// Relation: consumes a derived table of cell/link pairs built from geometry.
// Exchange: owns a cross-block or cross-rank copy.
enum class BoundaryLocality : std::uint8_t {
  Cell,
  Relation,
  Exchange,
};

enum class BoundaryKind : std::uint8_t {
  Wall,
  MovingWall,
  Inlet,
  Outlet,
  Symmetry,
  Periodic,
  Open,
  Other,
};

// Bits describe what an implementation can participate in today.  They are
// deliberately conservative: a missing bit means the combination has not been
// wired or verified, not necessarily that it is impossible.
enum class BoundaryCapabilities : std::uint16_t {
  None = 0,
  Mpi = 1u << 0,
  Amr = 1u << 1,
  Cuda = 1u << 2,
  HostOnly = 1u << 3,
  Overlap = 1u << 4,
  SurfaceBand = 1u << 5,
};

inline constexpr BoundaryCapabilities operator|(BoundaryCapabilities a,
                                                BoundaryCapabilities b) noexcept {
  return static_cast<BoundaryCapabilities>(
    static_cast<std::uint16_t>(a) | static_cast<std::uint16_t>(b));
}

inline constexpr BoundaryCapabilities& operator|=(BoundaryCapabilities& a,
                                                 BoundaryCapabilities b) noexcept {
  a = a | b;
  return a;
}

inline constexpr BoundaryCapabilities operator&(BoundaryCapabilities a,
                                                BoundaryCapabilities b) noexcept {
  return static_cast<BoundaryCapabilities>(
    static_cast<std::uint16_t>(a) & static_cast<std::uint16_t>(b));
}

inline constexpr bool hasCapability(BoundaryCapabilities capabilities,
                                    BoundaryCapabilities capability) noexcept {
  const std::uint16_t mask = static_cast<std::uint16_t>(capability);
  return mask != 0 &&
         (static_cast<std::uint16_t>(capabilities) & mask) == mask;
}

struct BoundaryDescriptor {
  // Name used in diagnostics and case metadata; must outlive the descriptor.
  const char* name{nullptr};
  BoundaryKind kind{BoundaryKind::Other};
  BoundaryLocality locality{BoundaryLocality::Cell};
  BoundaryPhase phase{BoundaryPhase::InCollision};
  BoundaryCapabilities capabilities{BoundaryCapabilities::None};
};

}  // namespace flbbc
