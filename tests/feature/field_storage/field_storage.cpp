/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the
 * terms of the GNU General Public License as published by the Free Software
 * Foundation, either version 3 of the License, or (at your option) any later
 * version.
 *
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
 * A PARTICULAR PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with
 * FreeLB. If not, see <https://www.gnu.org/licenses/>.
 */

// field_storage.cpp -- storage regressions for data_struct/field.h and
// BlockFieldManager rebuilds: Init() reuses arrays if the block set is
// unchanged, value-pack fields land in the right field kind, and
// CyclicArray::getPrevious() is const-correct.

#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <type_traits>
#include <vector>

#include "freelb.h"
#include "freelb.hh"

#include "../../test_util.h"

using T = FLOAT;

int Thread_Num = 1;

// Count every array allocation so a rebuild path can be checked without
// relying on the allocator handing back a different address.
static std::atomic<std::size_t> g_array_bytes{0};

void* operator new[](std::size_t n) {
  g_array_bytes.fetch_add(n, std::memory_order_relaxed);
  void* p = std::malloc(n == 0 ? 1 : n);
  if (p == nullptr) throw std::bad_alloc();
  return p;
}
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }

// ---------------------------------------------------------------------------
// BlockFieldManager::Init() reuse
// ---------------------------------------------------------------------------

static void testFieldManagerReuse() {
  AABB<T, 2> domain(Vector<T, 2>{T(0), T(0)}, Vector<T, 2>{T(40), T(40)});
  BlockGeometry2D<T> geo(40, 40, 4, domain, T(1), 1);
  BlockFieldManager<RHO<T>, T, 2> fm(geo, T(1));

  // mark every field so a rebuild that silently leaves the arrays unreset is
  // visible even if the allocator reuses the same addresses
  for (std::size_t b = 0; b < fm.size(); ++b) {
    fm.getBlockField(b).getField(0).Init(T(1));
  }
  const std::size_t allocated_before = g_array_bytes.load();

  fm.Init(T(7));

  const std::size_t allocated_after = g_array_bytes.load();
  std::printf("[fieldmanager] Init() array bytes allocated: %zu\n",
              allocated_after - allocated_before);
  // A changed block set must rebuild; an unchanged one must not.
  CHECK_EQ(allocated_after, allocated_before);
  for (std::size_t b = 0; b < fm.size(); ++b) {
    const auto& field = fm.getBlockField(b).getField(0);
    CHECK_NEAR(field[0], T(7), 0.0);
  }

  // A geometry rebuild must invalidate the reuse path and allocate again.
  AABB<T, 2> domain2(Vector<T, 2>{T(0), T(0)}, Vector<T, 2>{T(40), T(40)});
  BlockGeometryHelper2D<T> helper(40, 40, domain2, T(1), 10);
  helper.CreateBlocks();
  helper.LoadBalancing(1);
  geo.Init(helper);
  const std::size_t allocated_rebuild = g_array_bytes.load();
  fm.Init(T(3));
  std::printf("[fieldmanager] Init() after geometry rebuild allocated: %zu\n",
              g_array_bytes.load() - allocated_rebuild);
  CHECK(g_array_bytes.load() > allocated_rebuild);
}

// ---------------------------------------------------------------------------
// BlockFieldManagerCollection::Init values reach the matching field kind
// ---------------------------------------------------------------------------

static void testFieldInitValues() {
  using LatSet = D2Q9<T>;
  AABB<T, 2> domain(Vector<T, 2>{T(0), T(0)}, Vector<T, 2>{T(8), T(8)});
  BlockGeometry2D<T> geo(8, 8, 1, domain, T(1), 1);

  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  ValuePack<T, Vector<T, LatSet::d>, T> initValues(
    T(1), Vector<T, LatSet::d>{T(2), T(2)}, T(3));
  BlockFieldManagerCollection<T, LatSet, FIELDS> fields(geo, initValues.values);

  // Scalar, vector component 1, and population direction 3 must each receive
  // the ValuePack member that belongs to it.
  CHECK_NEAR(fields.getField<RHO<T>>().getBlockField(0).get(0), T(1), 0.0);
  CHECK_NEAR(
    (fields.getField<VELOCITY<T, LatSet::d>>().getBlockField(0).get(0)[1]), T(2), 0.0);
  CHECK_NEAR(
    (fields.getField<POP<T, LatSet::q>>().getBlockField(0).template get<3>(0)),
    T(3), 0.0);
}

// ---------------------------------------------------------------------------
// CyclicArray const-correctness
// ---------------------------------------------------------------------------

static void testConstCorrectness() {
  CyclicArray<T> arr(8);
  const CyclicArray<T>& carr = arr;
  CHECK(std::is_const_v<std::remove_reference_t<decltype(carr.getPrevious(0))>>);
  CHECK(!std::is_const_v<std::remove_reference_t<decltype(arr.getPrevious(0))>>);
}

int main() {

  std::printf("--- BlockFieldManager ---\n");
  testFieldManagerReuse();

  std::printf("--- field initial values ---\n");
  testFieldInitValues();

  std::printf("--- containers ---\n");
  testConstCorrectness();

  return flbtest::summary("feature/field_storage");
}
