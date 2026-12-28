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

// cse_probe.cpp
// Compile-time check that the generated CSE specialisation pattern matches the
// current Cell template shape.  The emitted headers alias CELL<T, LatSet,
// TypePack, POPPOLICY> and specialise on it; if that contract drifts, every
// generated specialisation silently falls back to the loop primary template.
// Matching rhoUImpl against a sample Cell is enough to exercise the shared
// contract without instantiating Cell or any loop primary body.

#include "freelb.h"

#include <type_traits>

namespace {

struct DummyTypePack {};
struct DummyPolicy {};

template <typename...>
struct matched : std::false_type {};

template <typename T, typename LatSet, typename TypePack, typename POPPOLICY, bool WriteToField>
struct matched<moment::rhoUImpl<moment::CELL<T, LatSet, TypePack, POPPOLICY>, WriteToField>>
    : std::true_type {};

#ifdef __CUDA_ARCH__
using SampleCell = cudev::Cell<float, D2Q9<float>, DummyTypePack, DummyPolicy>;
#else
using SampleCell = Cell<float, D2Q9<float>, DummyTypePack, DummyPolicy>;
#endif

static_assert(matched<moment::rhoUImpl<SampleCell, false>>::value,
              "generated CSE specialization does not match the Cell template pattern");

}  // namespace

int main() { return 0; }
