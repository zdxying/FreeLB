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

// plan_layout.cpp
// The two ends of a link are compared at build time: `verifyPlanLayout` hashes
// each link and XOR-reduces it over the world, and `buildGroups` requires the
// order key to be unique per peer, so a mismatch aborts instead of hanging.
// buildPlan() runs both, so the positive half here is just "the real plans of a
// two-rank decomposition agree"; the negative half tampers with one end through
// the same predicates, because the aborting path would kill the job.  Needs two
// ranks: a one-rank plan has no cross-rank link to disagree about.

#include <cstdint>
#include <cstdio>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"

using T = FLOAT;
using LatSet = D2Q9<T>;

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t ActiveFlag = std::uint8_t(2);

int main(int argc, char* argv[]) {
  mpi().init(&argc, &argv);
  if (mpi().getSize() != 2) {
    std::fprintf(stderr, "[plan_layout] run this target on two ranks\n");
    return 1;
  }

  constexpr int Ni = 32;
  constexpr int Nj = 32;
  const AABB<T, 2> cavity(Vector<T, 2>{}, Vector<T, 2>{T(Ni), T(Nj)});

  // Four blocks over two ranks: each rank owns two of them, so the plans carry
  // both cross-rank links and (on one rank) the same-rank ones.
  BlockGeometryHelper2D<T> helper(Ni, Nj, cavity, T(1), 8, 2, 1);
  helper.CreateBlocks(2, 2);
  helper.LoadBalancing(mpi().getSize());
  BlockGeometry2D<T> geo(helper);

  BaseConverter<T> conv(LatSet::cs2);
  conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(32), T(0.1), T(0.02));
  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  ValuePack<T, Vector<T, LatSet::d>, T> initValues(conv.getLatRhoInit(),
                                                   Vector<T, LatSet::d>{}, T{});
  BlockLatticeManager<T, LatSet, FIELDS> lattice(geo, initValues, conv);

  BlockFieldManager<FLAG, T, LatSet::d> FlagFM(geo, VoidFlag);
  FlagFM.forEach([&](auto& field, std::size_t id) { field.SetField(id, ActiveFlag); });

  const std::size_t depth = static_cast<std::size_t>(geo.getMaxLevel());

  // 1. Real plans verify and their keys are unique (planFor() already ran the
  //    check, so a disagreement would have aborted there).
  auto& full = lattice.planFor(flbcomm::CommMode::Full, depth);
  CHECK(flbcomm::planLayoutMatches(lattice.planFor(flbcomm::CommMode::Partial, depth)));
  CHECK(flbcomm::planLayoutMatches(full));
  CHECK(flbcomm::planLayoutMatches(lattice.planFor(flbcomm::CommMode::All, depth)));
  if (full.Send.empty()) {
    CHECK(false);  // no link to tamper with
    return flbtest::summary("block/plan_layout");
  }
  CHECK(flbcomm::repeatedLinkKey(full.Send[0].Refs) == full.Send[0].Refs.size());

  // 2. A real field exchange builds and verifies the manager's own plans.
  FlagFM.NormalCommunicate();

  // 3. One end changes the tag: same links, different slot.
  const int tag = full.Send[0].Tag;
  if (mpi().getRank() == 0) full.Send[0].Tag = tag + 1;
  CHECK(!flbcomm::planLayoutMatches(full));

  // 4. Restored, it verifies again: the check is about content, not a latch.
  if (mpi().getRank() == 0) full.Send[0].Tag = tag;
  CHECK(flbcomm::planLayoutMatches(full));

  // 5. One end describes a longer link; left tampered, nothing runs after this.
  if (mpi().getRank() == 0) full.Send[0].Refs[0].Size += 1;
  CHECK(!flbcomm::planLayoutMatches(full));

  // 6. One end gives a link a different order key: the key sets differ.
  const flbcomm::LinkKey key = full.Send[0].Refs[0].Order;
  if (mpi().getRank() == 0) full.Send[0].Refs[0].Order.Index =
    static_cast<std::uint16_t>(key.Index + 1);
  CHECK(!flbcomm::planLayoutMatches(full));

  // 7. A crafted repeat is what the build-time guard rejects.
  std::vector<flbcomm::CommRef> repeated{
    {0, 0, 0, 1, 2, flbcomm::LinkKey{0, 0, 0, 0}, 8},
    {0, 1, 0, 1, 2, flbcomm::LinkKey{0, 0, 0, 0}, 8},
  };
  CHECK_EQ(flbcomm::repeatedLinkKey(repeated), std::size_t(1));

  return flbtest::summary("block/plan_layout");
}
