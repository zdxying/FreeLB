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

// derived_boundary.h
// Lifecycle stamp shared by derived boundary tables (surface links, periodic
// pairs).  A table indexes cell ids built from the current geometry; using it
// after a block rebuild reads stale cells, so Apply checks the stamp against
// BlockGeometry::getGeometryGeneration().  Flag repainting does not bump that
// generation; callers must invalidate the table explicitly after a flag pass.

#pragma once

#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <sstream>

#ifdef MPI_ENABLED
#include <mpi.h>
#endif

namespace flbbc {

inline void failDerivedBoundaryTable(const char* owner, const char* message) {
  std::cerr << "[flbbc] " << owner << ": " << message << std::endl;
#ifdef MPI_ENABLED
  int initialized = 0;
  MPI_Initialized(&initialized);
  if (initialized) {
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (!finalized) MPI_Abort(MPI_COMM_WORLD, 1);
  }
#endif
  std::exit(1);
}

inline void checkDerivedBoundaryStamp(std::uint64_t builtGeneration,
                                      std::uint64_t currentGeneration,
                                      const char* owner) {
  if (builtGeneration == currentGeneration) return;
  std::ostringstream message;
  message << "derived boundary table is stale; built for geometry generation "
          << builtGeneration << ", the geometry is at " << currentGeneration
          << ". Rebuild the boundary table after the geometry changed.";
  failDerivedBoundaryTable(owner, message.str().c_str());
}

struct BoundaryTableStamp {
  // Geometry generation the table was built against.
  std::uint64_t generation{0};
  // False after construction failure or an explicit invalidation (for example
  // after repainting the boundary flags).
  bool valid{false};

  void mark(std::uint64_t currentGeneration) noexcept {
    generation = currentGeneration;
    valid = true;
  }

  void invalidate() noexcept { valid = false; }

  bool isCurrent(std::uint64_t currentGeneration) const noexcept {
    return valid && generation == currentGeneration;
  }

  void check(std::uint64_t currentGeneration, const char* owner) const {
    if (!valid) {
      failDerivedBoundaryTable(
        owner,
        "derived boundary table is not built or was invalidated; rebuild it "
        "before use.");
    }
    checkDerivedBoundaryStamp(generation, currentGeneration, owner);
  }
};

}  // namespace flbbc
