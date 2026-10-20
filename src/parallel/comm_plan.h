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

// comm_plan.h

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace flbcomm {

// Which communicator set an exchange uses.  Partial is the direction-filtered
// DirSends/DirRecvs pair, Full is MPIComm and All is the wider AllMPIComm.
// The three sets have their own cell lists and message sizes; the hidden step
// only needs to know which plan and which pack/unpack to use.
enum class CommMode { Partial, Full, All };

// One logical link (a single DistributedComm of a single block) inside a
// coalesced message.  Block and Comm index into the owner's block vector and
// that block's comm list; Offset is where the link starts inside the group
// buffer.
struct CommRef {
  std::size_t Block{};
  std::size_t Comm{};
  std::size_t Offset{};
  int Rank{};  // target rank for sends, source rank for receives
  int Tag{};
  // Packing order inside the group.  The builder picks a key that both sides
  // can derive from the geometry alone; the refs of a group are sorted by it.
  std::uint64_t Order{};
};

// One MPI message: every link to or from the same peer, packed back to back.
// The sender and the receiver build their plans independently, so the ref
// order must be derivable from the geometry alone (see the builders in
// block_lattice.hh).
template <typename buffer_type>
struct CommGroup {
  int TargetRank{};
  int Tag{};  // smallest tag in the group; both sides pick the same one
  std::vector<CommRef> Refs;
  buffer_type Buffer;  // owned here so it outlives the non-blocking call
};

// Send and receive plans for one communication path.  The buffers live in the
// plan, so a step only resizes them instead of allocating a buffer per block
// per communicator.
template <typename buffer_type>
struct CommPlan {
  std::vector<CommGroup<buffer_type>> Send;
  std::vector<CommGroup<buffer_type>> Recv;
  bool Ready = false;

  void reset() {
    Send.clear();
    Recv.clear();
    Ready = false;
  }
};

// Sort the refs by (peer rank, packing order) and cut them into one group per
// peer, packing the refs of a group back to back.  size(ref) returns the number
// of elements one ref contributes.  The group tag is the smallest tag in it,
// which is what both sides agree on without negotiating.
template <typename buffer_type, typename SizeFn>
void buildGroups(std::vector<CommRef>& refs, SizeFn&& size,
                 std::vector<CommGroup<buffer_type>>& groups) {
  std::sort(refs.begin(), refs.end(), [](const CommRef& a, const CommRef& b) {
    return a.Rank != b.Rank ? a.Rank < b.Rank : a.Order < b.Order;
  });
  groups.clear();
  for (std::size_t i = 0; i < refs.size();) {
    std::size_t j = i + 1;
    while (j < refs.size() && refs[j].Rank == refs[i].Rank) ++j;
    CommGroup<buffer_type> group;
    group.TargetRank = refs[i].Rank;
    std::size_t offset = 0;
    group.Refs.reserve(j - i);
    for (std::size_t k = i; k < j; ++k) {
      group.Tag = k == i ? refs[k].Tag : std::min(group.Tag, refs[k].Tag);
      refs[k].Offset = offset;
      offset += size(refs[k]);
      group.Refs.push_back(refs[k]);
    }
    group.Buffer.resize(offset);
    groups.push_back(std::move(group));
    i = j;
  }
}

}  // namespace flbcomm
