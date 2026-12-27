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

// boundary_adapters.h
// Descriptors for the existing boundary implementations.  The adapters are
// metadata only: they do not change how a task or manager applies its update.

#pragma once

#include "boundary/boundary.h"
#include "boundary/boundary_spec.h"
#include "boundary/link_bc.h"
#include "lbm/collision.h"

namespace flbbc {

template <typename Boundary>
struct BoundaryTraits;

namespace detail {

template <typename Dynamics>
struct BoundaryDynamicsKind {
  static constexpr BoundaryKind value = BoundaryKind::Wall;
};

template <typename CELL>
struct BoundaryDynamicsKind<bounceback::movingwall<CELL>> {
  static constexpr BoundaryKind value = BoundaryKind::MovingWall;
};

template <typename CELL>
struct BoundaryDynamicsKind<bounceback::anti_pressure<CELL>> {
  static constexpr BoundaryKind value = BoundaryKind::Open;
};

template <typename CELL>
struct BoundaryDynamicsKind<bounceback::fixed_pressure<CELL>> {
  static constexpr BoundaryKind value = BoundaryKind::Open;
};

}  // namespace detail

// ---------------------------------------------------------------------------
// Cell-local collision tasks (host + device).
// ---------------------------------------------------------------------------

template <typename CELL>
struct BoundaryTraits<collision::BounceBack<CELL>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"collision_bounceback", BoundaryKind::Wall, BoundaryLocality::Cell,
            BoundaryPhase::InCollision,
            BoundaryCapabilities::Mpi | BoundaryCapabilities::Amr |
              BoundaryCapabilities::Cuda};
  }
};

template <typename CELL>
struct BoundaryTraits<collision::BounceBackMovingWall<CELL>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"collision_bounceback_moving_wall", BoundaryKind::MovingWall,
            BoundaryLocality::Cell, BoundaryPhase::InCollision,
            BoundaryCapabilities::Mpi | BoundaryCapabilities::Amr |
              BoundaryCapabilities::Cuda};
  }
};

// ---------------------------------------------------------------------------
// Post-stream bounce-back methods used by the block boundary managers.
// ---------------------------------------------------------------------------

template <typename CELL>
struct BoundaryTraits<bounceback::normal<CELL>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"bounceback_normal", BoundaryKind::Wall, BoundaryLocality::Cell,
            BoundaryPhase::PostStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap};
  }
};

template <typename CELL>
struct BoundaryTraits<bounceback::movingwall<CELL>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"bounceback_moving_wall", BoundaryKind::MovingWall,
            BoundaryLocality::Cell, BoundaryPhase::PostStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap};
  }
};

template <typename CELL>
struct BoundaryTraits<bounceback::anti_simple<CELL>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"bounceback_anti_simple", BoundaryKind::Wall,
            BoundaryLocality::Cell, BoundaryPhase::PostStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap};
  }
};

template <typename CELL>
struct BoundaryTraits<bounceback::anti_O1<CELL>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"bounceback_anti_O1", BoundaryKind::Wall, BoundaryLocality::Cell,
            BoundaryPhase::PostStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap};
  }
};

template <typename CELL>
struct BoundaryTraits<bounceback::anti_O2<CELL>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"bounceback_anti_O2", BoundaryKind::Wall, BoundaryLocality::Cell,
            BoundaryPhase::PostStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap};
  }
};

template <typename CELL>
struct BoundaryTraits<bounceback::anti_pressure<CELL>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"bounceback_anti_pressure", BoundaryKind::Open,
            BoundaryLocality::Cell, BoundaryPhase::PostStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap};
  }
};

template <typename CELL>
struct BoundaryTraits<bounceback::fixed_pressure<CELL>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"bounceback_fixed_pressure", BoundaryKind::Open,
            BoundaryLocality::Cell, BoundaryPhase::PostStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap};
  }
};

// ---------------------------------------------------------------------------
// Block boundary managers.  They run outside the per-cell dynamics loop and
// are host-only today.
// ---------------------------------------------------------------------------

template <typename CELLDYNAMICS, typename BLOCKLATTICEMANAGER,
          typename BLOCKFIELDMANAGER>
struct BoundaryTraits<
  BBLikeFixedBlockBdManager<CELLDYNAMICS, BLOCKLATTICEMANAGER,
                            BLOCKFIELDMANAGER>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"bb_like_fixed_block", detail::BoundaryDynamicsKind<CELLDYNAMICS>::value,
            BoundaryLocality::Cell, BoundaryPhase::PostStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap};
  }
};

template <typename CELLDYNAMICS, typename BLOCKLATTICEMANAGER,
          typename BLOCKFIELDMANAGER>
struct BoundaryTraits<
  BBLikeMovingBlockBdManager<CELLDYNAMICS, BLOCKLATTICEMANAGER,
                             BLOCKFIELDMANAGER>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"bb_like_moving_block", detail::BoundaryDynamicsKind<CELLDYNAMICS>::value,
            BoundaryLocality::Cell, BoundaryPhase::PostStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap};
  }
};

// ---------------------------------------------------------------------------
// Relation-based boundary managers.
// ---------------------------------------------------------------------------

template <typename BLOCKLATTICEMANAGER, typename BLOCKFIELDMANAGER>
struct BoundaryTraits<
  FixedPeriodicBoundaryManager<BLOCKLATTICEMANAGER, BLOCKFIELDMANAGER>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"periodic_copy", BoundaryKind::Periodic,
            BoundaryLocality::Relation, BoundaryPhase::PreStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap};
  }
};

template <typename BLOCKLATTICEMANAGER, typename BLOCKFIELDMANAGER>
struct BoundaryTraits<
  InterpolatedBBManager<BLOCKLATTICEMANAGER, BLOCKFIELDMANAGER>> {
  static constexpr BoundaryDescriptor descriptor() noexcept {
    return {"interpolated_bounceback", BoundaryKind::Wall,
            BoundaryLocality::Relation, BoundaryPhase::PostStream,
            BoundaryCapabilities::HostOnly | BoundaryCapabilities::Overlap |
              BoundaryCapabilities::SurfaceBand};
  }
};

template <typename Boundary>
constexpr BoundaryDescriptor describeBoundary() noexcept {
  return BoundaryTraits<Boundary>::descriptor();
}

}  // namespace flbbc
