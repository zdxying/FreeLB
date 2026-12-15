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

// boundary_pipeline.h
// Assembly and validation for a case's boundary operations.  The pipeline owns
// metadata and per-phase callbacks; the hot path still calls the existing
// templated task/manager code directly.  validate() rejects a boundary whose
// declared locality, phase or capability does not match the chosen schedule and
// backend.

#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "boundary/boundary_adapters.h"
#include "boundary/boundary_spec.h"
#include "boundary/derived_boundary.h"

namespace flbbc {

enum class BoundarySchedule : std::uint8_t {
  Plain,
  Hidden,
  Cuda,
};

struct BoundaryContext {
  BoundarySchedule schedule{BoundarySchedule::Plain};
  bool mpi{false};
  bool amr{false};
};

struct BoundaryCheckResult {
  bool ok{true};
  std::string message;
};

class BoundaryPipeline {
 public:
  explicit BoundaryPipeline(const char* name = "BoundaryPipeline")
      : _name(name == nullptr ? "BoundaryPipeline" : name) {}

  void add(const BoundaryDescriptor& descriptor) {
    _descriptors.push_back(descriptor);
  }

  template <typename Boundary>
  void add() {
    add(describeBoundary<Boundary>());
  }

  const std::vector<BoundaryDescriptor>& descriptors() const { return _descriptors; }

  BoundaryCheckResult check(const BoundaryContext& context) const {
    if (context.schedule == BoundarySchedule::Hidden) {
      if (context.amr) {
        return {false, "hidden schedule has no AMR level filter"};
      }
      for (const BoundaryDescriptor& descriptor : _descriptors) {
        if (descriptor.locality != BoundaryLocality::Cell ||
            descriptor.phase != BoundaryPhase::InCollision) {
          return {false,
                  std::string("hidden schedule rejects boundary '") +
                    label(descriptor) +
                    "': only cell-local InCollision boundaries are supported"};
        }
        if (context.mpi &&
            !hasCapability(descriptor.capabilities, BoundaryCapabilities::Mpi)) {
          return {false,
                  std::string("hidden schedule rejects boundary '") +
                    label(descriptor) + "': no MPI capability"};
        }
      }
      return {true, {}};
    }

    if (context.schedule == BoundarySchedule::Cuda) {
      if (context.mpi || context.amr) {
        return {false,
                "CUDA schedule has no cross-rank or AMR boundary support"};
      }
      for (const BoundaryDescriptor& descriptor : _descriptors) {
        if (hasCapability(descriptor.capabilities,
                          BoundaryCapabilities::HostOnly) ||
            !hasCapability(descriptor.capabilities,
                           BoundaryCapabilities::Cuda)) {
          return {false,
                  std::string("CUDA schedule rejects boundary '") +
                    label(descriptor) +
                    "': host-only or missing device capability"};
        }
      }
      return {true, {}};
    }

    // Plain host schedule.
    for (const BoundaryDescriptor& descriptor : _descriptors) {
      if (context.mpi &&
          !hasCapability(descriptor.capabilities, BoundaryCapabilities::Mpi)) {
        return {false,
                std::string("MPI schedule rejects boundary '") + label(descriptor) +
                  "': no MPI capability"};
      }
      if (context.amr &&
          !hasCapability(descriptor.capabilities, BoundaryCapabilities::Amr)) {
        return {false,
                std::string("AMR schedule rejects boundary '") + label(descriptor) +
                  "': no AMR capability"};
      }
    }
    return {true, {}};
  }

  void validate(const BoundaryContext& context) const {
    const BoundaryCheckResult result = check(context);
    if (!result.ok) {
      failDerivedBoundaryTable(_name.c_str(), result.message.c_str());
    }
  }

  template <typename Func>
  void on(BoundaryPhase phase, Func&& func) {
    _callbacks[indexOf(phase)].emplace_back(std::forward<Func>(func));
  }

  void run(BoundaryPhase phase) const {
    for (const std::function<void()>& callback : _callbacks[indexOf(phase)]) {
      callback();
    }
  }

  std::size_t callbackCount(BoundaryPhase phase) const {
    return _callbacks[indexOf(phase)].size();
  }

 private:
  static constexpr std::size_t indexOf(BoundaryPhase phase) noexcept {
    return static_cast<std::size_t>(phase);
  }

  static std::string label(const BoundaryDescriptor& descriptor) {
    return descriptor.name == nullptr ? std::string("<unnamed>")
                                      : std::string(descriptor.name);
  }

  std::string _name;
  std::vector<BoundaryDescriptor> _descriptors;
  std::array<std::vector<std::function<void()>>, 4> _callbacks;
};

}  // namespace flbbc
