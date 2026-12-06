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

// plan_runner.h

#pragma once

#ifdef MPI_ENABLED

#include <cstddef>
#include <vector>

// Thread_Num
#include "head.h"
#include "parallel/comm_plan.h"
#include "parallel/mpi_manager.h"

namespace flbcomm {

// Parallel packing/unpacking pays off only when there is real work per group.
// Small plans (one peer, or a few hundred cells) are faster serially because
// the OpenMP region and the wait-all cost more than they save.
inline constexpr int kParallelMinGroups = 2;
inline constexpr std::size_t kParallelMinElements = 2048;

// Start the receives.  Receives go first so the peers can make progress while
// this rank is still packing; the persistent set is only started, never built.
template <typename Plan>
void startRecvs(Plan& plan) {
  if (plan.Requests.Recv.empty()) return;
  MPI_Startall(static_cast<int>(plan.Requests.Recv.size()),
               plan.Requests.Recv.data());
}

// Pack every send group, then start the sends.  Packing is the expensive part and
// touches only disjoint group buffers, so it runs in parallel; MPI stays on the
// calling thread (MPI_THREAD_FUNNELED).  Packing between the started receives and
// the started sends is the overlap window.
template <typename Plan, typename PackFn>
void postSends(Plan& plan, PackFn&& pack) {
  const int groups = static_cast<int>(plan.Send.size());
  std::size_t total = 0;
  for (const auto& group : plan.Send) total += group.Buffer.size();
  auto packGroup = [&](int g) {
    auto& group = plan.Send[g];
    for (const CommRef& ref : group.Refs) {
      pack(ref, group.Buffer, ref.Offset);
    }
  };
  if (groups >= kParallelMinGroups && total >= kParallelMinElements) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
#endif
    for (int g = 0; g < groups; ++g) packGroup(g);
  } else {
    for (int g = 0; g < groups; ++g) packGroup(g);
  }
  if (plan.Requests.Send.empty()) return;
  MPI_Startall(static_cast<int>(plan.Requests.Send.size()),
               plan.Requests.Send.data());
}

// Start the receives, then pack and start the sends.  A plan must be finished
// before it is started again.
template <typename Plan, typename PackFn>
void postPlan(Plan& plan, PackFn&& pack) {
  startRecvs(plan);
  postSends(plan, pack);
}

// Wait for every send of a posted plan.  Kept separate so the hidden step can
// wait after the interior collision and before the shared-memory halo copy.
template <typename Plan>
void waitSends(Plan& plan) {
  if (plan.Requests.Send.empty()) return;
  MPI_Waitall(static_cast<int>(plan.Requests.Send.size()),
              plan.Requests.Send.data(), MPI_STATUSES_IGNORE);
}

// Wait for the receives and unpack them.  For small plans, keep the old
// per-group wait so the first group can be unpacked before the last arrives;
// for larger plans, wait all and unpack the groups in parallel.  MPI waits
// stay outside the parallel region.
template <typename Plan, typename UnpackFn>
void finishRecvs(Plan& plan, UnpackFn&& unpack) {
  const int groups = static_cast<int>(plan.Recv.size());
  std::size_t total = 0;
  for (const auto& group : plan.Recv) total += group.Buffer.size();
  const bool parallel = groups >= kParallelMinGroups && total >= kParallelMinElements;
  if (parallel) {
    if (!plan.Requests.Recv.empty()) {
      MPI_Waitall(static_cast<int>(plan.Requests.Recv.size()),
                  plan.Requests.Recv.data(), MPI_STATUSES_IGNORE);
    }
#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
#endif
    for (int g = 0; g < groups; ++g) {
      const auto& group = plan.Recv[g];
      for (const CommRef& ref : group.Refs) {
        unpack(ref, group.Buffer, ref.Offset);
      }
    }
  } else {
    for (int g = 0; g < groups; ++g) {
      if (!plan.Requests.Recv.empty()) {
        MPI_Wait(&plan.Requests.Recv[g], MPI_STATUS_IGNORE);
      }
      const auto& group = plan.Recv[g];
      for (const CommRef& ref : group.Refs) {
        unpack(ref, group.Buffer, ref.Offset);
      }
    }
  }
}

// The synchronous form: post, wait for the sends, wait/unpack the receives.
template <typename Plan, typename PackFn, typename UnpackFn>
void runPlan(Plan& plan, PackFn&& pack, UnpackFn&& unpack) {
  postPlan(plan, pack);
  waitSends(plan);
  finishRecvs(plan, unpack);
}

}  // namespace flbcomm

#endif  // MPI_ENABLED
