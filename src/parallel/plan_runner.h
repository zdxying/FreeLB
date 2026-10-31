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

#include "parallel/comm_plan.h"
#include "parallel/mpi_manager.h"

namespace flbcomm {

// Post one coalesced plan: pack each ref into its peer group, post the sends,
// then post the receives.  The group buffers belong to the plan, so they stay
// valid until finishRecvs()/finishPlan().
template <typename Plan, typename PackFn>
void postPlan(Plan& plan, std::vector<MPI_Request>& sendRequests,
              std::vector<MPI_Request>& recvRequests, PackFn&& pack) {
  sendRequests.resize(plan.Send.size());
  recvRequests.resize(plan.Recv.size());
  for (std::size_t g = 0; g < plan.Send.size(); ++g) {
    auto& group = plan.Send[g];
    for (const CommRef& ref : group.Refs) {
      pack(ref, group.Buffer, ref.Offset);
    }
    mpi().iSend(group.Buffer.data(), static_cast<int>(group.Buffer.size()),
                group.TargetRank, &sendRequests[g], group.Tag);
  }
  for (std::size_t g = 0; g < plan.Recv.size(); ++g) {
    auto& group = plan.Recv[g];
    mpi().iRecv(group.Buffer.data(), static_cast<int>(group.Buffer.size()),
                group.TargetRank, &recvRequests[g], group.Tag);
  }
}

// Wait for every send of a posted plan.  Kept separate so the hidden step can
// wait after the interior collision and before the shared-memory halo copy.
inline void waitSends(std::vector<MPI_Request>& sendRequests) {
  if (!sendRequests.empty()) {
    MPI_Waitall(static_cast<int>(sendRequests.size()), sendRequests.data(),
                MPI_STATUSES_IGNORE);
  }
}

// Wait for each receive in turn and unpack it.  The caller may interleave work
// between waitSends() and this call (the hidden step does).
template <typename Plan, typename UnpackFn>
void finishRecvs(Plan& plan, std::vector<MPI_Request>& recvRequests, UnpackFn&& unpack) {
  for (std::size_t g = 0; g < plan.Recv.size(); ++g) {
    const CommGroup<typename Plan::BufferType>& group = plan.Recv[g];
    MPI_Wait(&recvRequests[g], MPI_STATUS_IGNORE);
    for (const CommRef& ref : group.Refs) {
      unpack(ref, group.Buffer, ref.Offset);
    }
  }
  recvRequests.clear();
}

// The synchronous form: post, wait for the sends, wait/unpack the receives.
template <typename Plan, typename PackFn, typename UnpackFn>
void runPlan(Plan& plan, PackFn&& pack, UnpackFn&& unpack) {
  std::vector<MPI_Request> sendRequests;
  std::vector<MPI_Request> recvRequests;
  postPlan(plan, sendRequests, recvRequests, pack);
  waitSends(sendRequests);
  finishRecvs(plan, recvRequests, unpack);
}

}  // namespace flbcomm

#endif  // MPI_ENABLED
