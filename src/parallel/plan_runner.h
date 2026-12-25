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

// Parallel pack/unpack pays off only with several groups, enough elements and
// more than one OpenMP thread; otherwise overlap the per-group MPI work.
inline constexpr int kParallelMinGroups = 2;
inline constexpr std::size_t kParallelMinElements = 2048;

// Walk a group in local-block order; wire offsets stay valid either way.
template <typename Group, typename Fn>
void forEachRef(const Group& group, Fn&& fn) {
  if (group.LocalOrder.empty()) {
    for (const CommRef& ref : group.Refs) fn(ref);
  } else {
    for (std::size_t index : group.LocalOrder) fn(group.Refs[index]);
  }
}

inline bool useParallelPlan(int groups, std::size_t total) {
#ifdef _OPENMP
  return Thread_Num > 1 && groups >= kParallelMinGroups &&
         total >= kParallelMinElements;
#else
  (void)groups;
  (void)total;
  return false;
#endif
}

// Start the receives.  Receives go first so the peers can make progress while
// this rank is still packing; the persistent set is only started, never built.
template <typename Plan>
void startRecvs(Plan& plan) {
  if (plan.Requests.Recv.empty()) return;
  MPI_Startall(static_cast<int>(plan.Requests.Recv.size()),
               plan.Requests.Recv.data());
}

// Pack groups (in parallel when worthwhile) and start the sends; MPI stays on
// the calling thread (MPI_THREAD_FUNNELED).  Serially, each group starts as
// soon as it is packed.
template <typename Plan, typename PackFn>
void postSends(Plan& plan, PackFn&& pack) {
  const int groups = static_cast<int>(plan.Send.size());
  std::size_t total = 0;
  for (const auto& group : plan.Send) total += group.Buffer.size();
  auto packGroup = [&](int g) {
    auto& group = plan.Send[g];
    forEachRef(group, [&](const CommRef& ref) {
      pack(ref, group.Buffer, ref.Offset);
    });
  };
  if (useParallelPlan(groups, total)) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
#endif
    for (int g = 0; g < groups; ++g) packGroup(g);
    if (plan.Requests.Send.empty()) return;
    MPI_Startall(static_cast<int>(plan.Requests.Send.size()),
                 plan.Requests.Send.data());
  } else {
    const bool persistent = !plan.Requests.Send.empty();
    for (int g = 0; g < groups; ++g) {
      packGroup(g);
      if (persistent) MPI_Start(&plan.Requests.Send[g]);
    }
  }
}

// Start the receives, then pack and start the sends.  A plan must be finished
// before it is started again.
template <typename Plan, typename PackFn>
void postPlan(Plan& plan, PackFn&& pack) {
  startRecvs(plan);
  postSends(plan, pack);
}

// Wait for every send of a posted plan; the plan owns the buffers until then.
template <typename Plan>
void waitSends(Plan& plan) {
  if (plan.Requests.Send.empty()) return;
  MPI_Waitall(static_cast<int>(plan.Requests.Send.size()),
              plan.Requests.Send.data(), MPI_STATUSES_IGNORE);
}

// Wait for and unpack receives.  Parallel unpack needs OpenMP and several
// threads; otherwise complete per group (Waitany) so early arrivals unpack
// immediately.  MPI waits stay outside the parallel region.
template <typename Plan, typename UnpackFn>
void finishRecvs(Plan& plan, UnpackFn&& unpack) {
  const int groups = static_cast<int>(plan.Recv.size());
  std::size_t total = 0;
  for (const auto& group : plan.Recv) total += group.Buffer.size();
  if (useParallelPlan(groups, total)) {
    if (!plan.Requests.Recv.empty()) {
      MPI_Waitall(static_cast<int>(plan.Requests.Recv.size()),
                  plan.Requests.Recv.data(), MPI_STATUSES_IGNORE);
    }
#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
#endif
    for (int g = 0; g < groups; ++g) {
      const auto& group = plan.Recv[g];
      forEachRef(group, [&](const CommRef& ref) {
        unpack(ref, group.Buffer, ref.Offset);
      });
    }
  } else if (plan.Requests.Recv.empty()) {
    for (int g = 0; g < groups; ++g) {
      const auto& group = plan.Recv[g];
      forEachRef(group, [&](const CommRef& ref) {
        unpack(ref, group.Buffer, ref.Offset);
      });
    }
  } else {
    // Complete in arrival order: a slow peer must not hold back earlier groups.
    for (int done = 0; done < groups; ++done) {
      int g = MPI_UNDEFINED;
      MPI_Waitany(groups, plan.Requests.Recv.data(), &g, MPI_STATUS_IGNORE);
      if (g == MPI_UNDEFINED) break;
      const auto& group = plan.Recv[g];
      forEachRef(group, [&](const CommRef& ref) {
        unpack(ref, group.Buffer, ref.Offset);
      });
    }
  }
}

// Post, unpack receives, then wait for the sends (buffers live until the next
// exchange).
template <typename Plan, typename PackFn, typename UnpackFn>
void runPlan(Plan& plan, PackFn&& pack, UnpackFn&& unpack) {
  postPlan(plan, pack);
  finishRecvs(plan, unpack);
  waitSends(plan);
}

}  // namespace flbcomm

#endif  // MPI_ENABLED
