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
// A plan carries no negotiated layout: each rank derives both ends from its own
// geometry, and `verifyPlanLayout` makes a disagreement visible at build time (a
// hash of every link, XOR-reduced over the world) instead of a hang or a message
// in the wrong buffer.
//
// buildPlan() runs that check, so the positive half here is just "the real plans
// of a two-rank decomposition agree".  The negative half tampers with one end
// through the same predicate, because the aborting path would kill the job.
// Needs two ranks: a one-rank plan has no cross-rank link to disagree about.

#include <cstdio>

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

  // 1. Every same-level plan of a real decomposition verifies (planFor() already
  //    ran the check; a disagreement would have aborted there).
  CHECK(flbcomm::planLayoutMatches(lattice.planFor(flbcomm::CommMode::Partial, depth)));
  CHECK(flbcomm::planLayoutMatches(lattice.planFor(flbcomm::CommMode::Full, depth)));
  CHECK(flbcomm::planLayoutMatches(lattice.planFor(flbcomm::CommMode::All, depth)));

  // 2. A real field exchange builds, verifies and runs the manager's own plans.
  FlagFM.NormalCommunicate();

  // 3. Only one end changes the tag: same links, different slot.
  auto& full = lattice.planFor(flbcomm::CommMode::Full, depth);
  if (full.Send.empty()) {
    // No link to tamper with; report the assumption rather than index nothing.
    CHECK(false);
    return flbtest::summary("block/plan_layout");
  }
  const int tag = full.Send[0].Tag;
  if (mpi().getRank() == 0) full.Send[0].Tag = tag + 1;
  CHECK(!flbcomm::planLayoutMatches(full));

  // 4. Restored, it verifies again: the check is about content, not a latch.
  if (mpi().getRank() == 0) full.Send[0].Tag = tag;
  CHECK(flbcomm::planLayoutMatches(full));

  // 5. Only one end grows the payload.  Left tampered on purpose: no exchange
  // runs after this, and freeing a request does not touch its buffer.
  if (mpi().getRank() == 0) full.Send[0].Buffer.push_back(T{});
  CHECK(!flbcomm::planLayoutMatches(full));

  return flbtest::summary("block/plan_layout");
}
