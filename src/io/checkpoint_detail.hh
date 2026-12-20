/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of
 * the GNU General Public License as published by the Free Software Foundation,
 * either version 3 of the License, or (at your option) any later version.
 *
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
 * PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with FreeLB. If
 * not, see <https://www.gnu.org/licenses/>.
 *
 */

// checkpoint_detail.hh
// low-level I/O helpers and metadata collection for checkpoint.hh

#pragma once

#include "io/checkpoint.h"

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <istream>
#include <ostream>
#include <sstream>
#include <string>
#include <type_traits>
#include <typeinfo>
#include <utility>
#include <vector>

#if defined(FREELB_POP_FP16) && defined(__CUDACC__)
#include <cuda_fp16.h>
#endif

namespace flbckpt {
namespace detail {

// ---------------------------------------------------------------------------
// low-level I/O
//
// Note: always use IF_MPI_RANK, never MPI_RANK -- the latter expands to
// if (rank != 0) { return; }, which returns early from a loop or a template
// function.
// ---------------------------------------------------------------------------
template <typename U>
void wVal(std::ostream& os, const U& v) {
  os.write(reinterpret_cast<const char*>(&v), static_cast<std::streamsize>(sizeof(U)));
}
template <typename U>
void rVal(std::istream& is, U& v) {
  is.read(reinterpret_cast<char*>(&v), static_cast<std::streamsize>(sizeof(U)));
}
inline void wStr(std::ostream& os, const std::string& s) {
  wVal<std::uint32_t>(os, static_cast<std::uint32_t>(s.size()));
  if (!s.empty()) os.write(s.data(), static_cast<std::streamsize>(s.size()));
}
inline std::string rStr(std::istream& is) {
  std::uint32_t n = 0;
  rVal(is, n);
  std::string s(static_cast<std::size_t>(n), '\0');
  if (n) is.read(&s[0], static_cast<std::streamsize>(n));
  return s;
}

[[noreturn]] inline void die(const std::string& msg) {
  IF_MPI_RANK(0) { std::cerr << "[flbckpt] " << msg << std::endl; }
  // exit on all ranks together, so the others do not block in communication
  exit(1);
}

// ---------------------------------------------------------------------------
// element type: Vector<T,D> records its scalar type and dimension, and is
// written as D*sizeof(scalar) bytes
// ---------------------------------------------------------------------------
template <typename V>
struct ElemTraits {
  using scalar = V;
  static constexpr unsigned int dim = 1;
};
template <typename T, unsigned int D>
struct ElemTraits<Vector<T, D>> {
  using scalar = T;
  static constexpr unsigned int dim = D;
};

template <typename V>
constexpr ElemTag tagOfScalar() {
  if constexpr (std::is_same_v<V, float>) {
    return ElemTag::f32;
  } else if constexpr (std::is_same_v<V, double>) {
    return ElemTag::f64;
  } else if constexpr (std::is_same_v<V, std::uint8_t>) {
    return ElemTag::u8;
  } else if constexpr (std::is_same_v<V, std::uint16_t>) {
    return ElemTag::u16;
#if defined(FREELB_POP_FP16) && defined(__CUDACC__)
  } else if constexpr (std::is_same_v<V, __half>) {
    return ElemTag::half;
#endif
  } else {
    static_assert(sizeof(V) == 0, "unsupported field element type for a checkpoint");
  }
}

template <typename FieldType>
ElemTag fieldTag() {
  return tagOfScalar<typename ElemTraits<typename FieldType::value_type>::scalar>();
}
template <typename FieldType>
constexpr unsigned int fieldElemDim() {
  return ElemTraits<typename FieldType::value_type>::dim;
}

inline std::size_t elemSizeOf(const FieldRecord& r) {
  const std::size_t s = r.tag == ElemTag::f32   ? 4
                        : r.tag == ElemTag::f64 ? 8
                        : r.tag == ElemTag::u8  ? 1
                        : r.tag == ElemTag::u16 ? 2
                                                : 2 /* half */;
  return s * r.elem_dim;
}

inline const char* tagName(ElemTag t) {
  switch (t) {
    case ElemTag::f32: return "f32";
    case ElemTag::f64: return "f64";
    case ElemTag::u8: return "u8";
    case ElemTag::u16: return "u16";
    case ElemTag::half: return "half";
  }
  return "?";
}

inline std::string meshToString(const std::vector<std::int32_t>& mesh) {
  std::ostringstream os;
  for (std::size_t i = 0; i < mesh.size(); ++i) os << (i ? "," : "{") << mesh[i];
  os << "}";
  return os.str();
}

// ---------------------------------------------------------------------------
// logical-view read/write
//
// The POP container (CyclicArray) stores populations rotated, so its logical
// view is two disjoint ranges in memory; write and read range by range
// instead of dumping the raw buffer -- the file holds no rotation state.
// ---------------------------------------------------------------------------
template <typename Value, typename ArrayType>
void writeLogical(std::ostream& os, const ArrayType& arr, std::size_t n) {
  if (n == 0) return;
  const Value* p = arr.getdataPtr(0);
  // fast path: the logical view is contiguous (GenericArray, and a CyclicArray
  // whose shift has been normalized)
  if (arr.getdataPtr(n - 1) == p + static_cast<std::ptrdiff_t>(n - 1)) {
    os.write(reinterpret_cast<const char*>(p),
             static_cast<std::streamsize>(n * sizeof(Value)));
    return;
  }
  std::size_t i = 0;
  while (i < n) {
    p = arr.getdataPtr(i);
    std::size_t j = i + 1;
    while (j < n && arr.getdataPtr(j) == p + static_cast<std::ptrdiff_t>(j - i)) ++j;
    os.write(reinterpret_cast<const char*>(p),
             static_cast<std::streamsize>((j - i) * sizeof(Value)));
    i = j;
  }
}

template <typename Value, typename ArrayType>
void readLogical(std::istream& is, ArrayType& arr, std::size_t n) {
  if (n == 0) return;
  Value* p = arr.getdataPtr(0);
  if (arr.getdataPtr(n - 1) == p + static_cast<std::ptrdiff_t>(n - 1)) {
    is.read(reinterpret_cast<char*>(p), static_cast<std::streamsize>(n * sizeof(Value)));
    return;
  }
  std::size_t i = 0;
  while (i < n) {
    p = arr.getdataPtr(i);
    std::size_t j = i + 1;
    while (j < n && arr.getdataPtr(j) == p + static_cast<std::ptrdiff_t>(j - i)) ++j;
    is.read(reinterpret_cast<char*>(p), static_cast<std::streamsize>((j - i) * sizeof(Value)));
    i = j;
  }
}

// does the container provide normalize() (reset the rotation to the unrotated
// view)?  CyclicArray does
template <typename A, typename = void>
struct HasNormalize : std::false_type {};
template <typename A>
struct HasNormalize<A, std::void_t<decltype(std::declval<A&>().normalize())>>
    : std::true_type {};

// does the container provide refreshDeviceObject() (re-upload the device
// mirror object, see field.h)?
template <typename A, typename = void>
struct HasRefreshDeviceObject : std::false_type {};
template <typename A>
struct HasRefreshDeviceObject<
  A, std::void_t<decltype(std::declval<A&>().refreshDeviceObject())>> : std::true_type {};

// ---------------------------------------------------------------------------
// write/restore one field (the whole manager: every block)
// ---------------------------------------------------------------------------
template <typename FieldType, typename T, unsigned int Dim>
void dumpField(std::ostream& os, const BlockFieldManager<FieldType, T, Dim>& fm) {
  using Value = typename FieldType::value_type;
  for (const auto& bf : fm.getBlockFields()) {
    if constexpr (FieldType::isField) {
      for (unsigned int j = 0; j < FieldType::array_dim; ++j) {
        const auto& arr = bf.getField(j);
        const std::size_t n = arr.size();
        wVal<std::uint64_t>(os, static_cast<std::uint64_t>(n));
        writeLogical<Value>(os, arr, n);
      }
    } else {
      // Data<T,Base>: one scalar per block, no count prefix
      const Value& v = bf.get();
      os.write(reinterpret_cast<const char*>(&v),
               static_cast<std::streamsize>(sizeof(Value)));
    }
  }
}

template <typename FieldType, typename T, unsigned int Dim>
// payload size of **one block** in one field (used to skip blocks owned by
// another rank)
inline std::uint64_t blockPayloadSize(const FieldRecord& rec, std::size_t b) {
  if (rec.array_dim == 0) return static_cast<std::uint64_t>(elemSizeOf(rec));
  std::uint64_t sz = 0;
  for (std::uint64_t v : rec.counts[b])
    sz += static_cast<std::uint64_t>(sizeof(std::uint64_t)) + v * elemSizeOf(rec);
  return sz;
}

// read the payload of **one block** (all arrays of the field, or the Data<>
// scalar)
template <typename FieldType, typename T, unsigned int Dim>
void loadOneBlock(std::istream& is, BlockField<FieldType, T, Dim>& bf,
                  const FieldRecord& rec) {
  using Value = typename FieldType::value_type;
  if constexpr (FieldType::isField) {
    for (unsigned int j = 0; j < FieldType::array_dim; ++j) {
      auto& arr = bf.getField(j);
      std::uint64_t n = 0;
      rVal(is, n);
      if (n != static_cast<std::uint64_t>(arr.size())) {
        std::ostringstream os;
        os << "field '" << rec.name << "' array " << j << ": file has " << n
           << " elements, the live lattice has " << arr.size()
           << " (incompatible geometry?)";
        die(os.str());
      }
      // Reset the rotation to the unrotated view first, then read through the
      // logical view.  The order matters:
      // reading first and normalizing afterwards writes the data at the logical
      // positions of the old rotation, and normalize() then redefines the
      // logical view as the physical order -- the data gets permuted.
      // After normalization the evolution depends only on the logical view and
      // Offset (Offset is reset by the example's Init() and does not change
      // inside the loop), so it is equivalent to an uninterrupted run.
      if constexpr (HasNormalize<std::decay_t<decltype(arr)>>::value) {
        arr.normalize();
#ifdef __CUDACC__
        // The device object caches start[] inside the object and copyToDevice()
        // does not push it, so it has to be re-uploaded after normalize(),
        // otherwise the device side reads a shifted window.
        if constexpr (HasRefreshDeviceObject<std::decay_t<decltype(arr)>>::value) {
          arr.refreshDeviceObject();
        }
#endif
      }
      readLogical<Value>(is, arr, static_cast<std::size_t>(n));
    }
  } else {
    Value& v = bf.get();
    is.read(reinterpret_cast<char*>(&v), static_cast<std::streamsize>(sizeof(Value)));
  }
}

// skip the payload of **one block** in one field
inline void skipOneBlock(std::istream& is, const FieldRecord& rec, std::size_t b) {
  if (rec.array_dim == 0) {
    // Data<> scalar field: one value per block, no count prefix
    is.seekg(static_cast<std::streamoff>(elemSizeOf(rec)), std::ios::cur);
    return;
  }
  for (std::uint64_t v : rec.counts[b])
    is.seekg(
      static_cast<std::streamoff>(sizeof(std::uint64_t) + v * elemSizeOf(rec)),
      std::ios::cur);
}

// skip the payload of every block of one field (used when this build does not
// have the field)
inline void skipField(std::istream& is, const FieldRecord& rec) {
  for (std::size_t b = 0; b < rec.counts.size(); ++b) skipOneBlock(is, rec, b);
}

// ---------------------------------------------------------------------------
// metadata collection
// ---------------------------------------------------------------------------
template <typename FieldType, typename T, unsigned int Dim>
void blockRecords(const BlockFieldManager<FieldType, T, Dim>& fm,
                  std::vector<BlockRecord>& recs) {
  for (const auto& bf : fm.getBlockFields()) {
    const auto& blk = bf.getBlock();
    BlockRecord r;
    r.blockid = blk.getBlockId();
    r.level = blk.getLevel();
    r.overlap = blk.getOverlap();
    r.dim = Dim;
    const Vector<int, Dim>& mesh = blk.getMesh();
    for (unsigned int i = 0; i < Dim; ++i) r.mesh.push_back(mesh[i]);
    r.n = static_cast<std::uint64_t>(blk.getN());
    recs.push_back(std::move(r));
  }
}

template <typename FieldType, typename T, unsigned int Dim>
void fieldCounts(const BlockFieldManager<FieldType, T, Dim>& fm,
                 std::vector<std::vector<std::uint64_t>>& counts) {
  counts.clear();
  if constexpr (FieldType::isField) {
    for (const auto& bf : fm.getBlockFields()) {
      std::vector<std::uint64_t> c(FieldType::array_dim);
      for (unsigned int j = 0; j < FieldType::array_dim; ++j)
        c[j] = static_cast<std::uint64_t>(bf.getField(j).size());
      counts.push_back(std::move(c));
    }
  } else {
    counts.assign(fm.size(), std::vector<std::uint64_t>{});
  }
}

// detect a "block-lattice manager" (it has FIELDS/FIELDPTRS member types);
// otherwise treat it as a plain block-field manager
template <typename MGR, typename = void>
struct IsBlockLatManager : std::false_type {};
template <typename MGR>
struct IsBlockLatManager<MGR, std::void_t<typename MGR::FIELDS, typename MGR::FIELDPTRS>>
    : std::true_type {};

// visit every field in a field pack: func(block field manager)
template <typename MGR, typename... Fields, typename Func>
void forEachFieldInPack(MGR& mgr, TypePack<Fields...>, Func&& func) {
  (func(mgr.template getField<Fields>()), ...);
}

// collect the live metadata and register the payload write/read function of
// every field
struct MetaCollector {
  enum class Mode { Write, Read, Check };

  CheckpointHeader live;
  Mode mode = Mode::Write;
  std::uint32_t fieldIndex = 0;
  bool haveBlocks = false;
  // the write side still writes a whole manager in order; the read side works
  // block by block, because a cross-rank restore picks only its own blocks
  // out of every rank's file (the others are skipped with seek)
  using PayloadWriter = std::function<void(std::ostream&)>;
  using BlockReader = std::function<void(std::istream&, std::size_t, const FieldRecord&)>;
  std::vector<std::pair<std::uint32_t, PayloadWriter>> writers;
  std::vector<std::pair<std::uint32_t, BlockReader>> readers;
  // read path: push the data back to the device after the payload is loaded
  std::vector<std::function<void()>> postRead;

  template <typename FM>
  void run(FM& fm) {
    if constexpr (IsBlockLatManager<std::decay_t<FM>>::value) {
      forEachFieldInPack(fm, typename std::decay_t<FM>::FIELDS{}, *this);
      forEachFieldInPack(fm, typename std::decay_t<FM>::FIELDPTRS{}, *this);
    } else {
      (*this)(fm);
    }
  }

  template <typename FieldType, typename T, unsigned int Dim>
  void operator()(BlockFieldManager<FieldType, T, Dim>& fm) {
    if (!haveBlocks) {
      blockRecords(fm, live.blocks);
      live.dim = Dim;
      haveBlocks = true;
    } else {
      // every manager shares the same geometry: the block tables must match
      std::vector<BlockRecord> recs;
      blockRecords(fm, recs);
      if (recs.size() != live.blocks.size())
        die("field managers disagree on the block count (" +
            std::to_string(recs.size()) + " vs " + std::to_string(live.blocks.size()) +
            "); only managers built from the same geometry can be checkpointed together");
      for (std::size_t i = 0; i < recs.size(); ++i) {
        if (recs[i].blockid != live.blocks[i].blockid ||
            recs[i].level != live.blocks[i].level || recs[i].n != live.blocks[i].n)
          die("field managers disagree on block " + std::to_string(i) +
              "; only managers built from the same geometry can be checkpointed together");
      }
    }

    FieldRecord rec;
    rec.index = fieldIndex;
    rec.array_dim = FieldType::isField ? FieldType::array_dim : 0;
    rec.tag = fieldTag<FieldType>();
    rec.elem_dim = fieldElemDim<FieldType>();
    rec.name = typeid(FieldType).name();
    fieldCounts(fm, rec.counts);
    live.fields.push_back(rec);

#ifdef __CUDACC__
    // write: copy the device data back to the host first; read: push it to the
    // device after the payload is loaded (postRead)
    if (mode == Mode::Write) fm.copyToHost();
    if (mode == Mode::Read) postRead.push_back([&fm]() { fm.copyToDevice(); });
#endif

    writers.emplace_back(fieldIndex, [&fm](std::ostream& os) { dumpField(os, fm); });
    readers.emplace_back(fieldIndex,
                         [&fm](std::istream& is, std::size_t b, const FieldRecord& r) {
                           loadOneBlock(is, fm.getBlockFields()[b], r);
                         });
    ++fieldIndex;
  }
};


}  // namespace detail
}  // namespace flbckpt
