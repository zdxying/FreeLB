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

// snapshot.h
// Read-only field snapshot views and the Snapshotter that emits them at a
// quiescent point.  Nothing here touches the stepping loop: callers invoke
// capture() at an output cadence after communication has finished.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>

#include "data_struct/Vector.h"
#include "data_struct/field.h"
#include "data_struct/field_struct.h"
#include "geometry/basic_geometry.h"
#include "geometry/block_geometry2d.h"
#include "geometry/block_geometry3d.h"
#include "parallel/mpi_manager.h"

namespace flbsnap {

enum class DType : std::uint8_t {
  Unknown = 0,
  F32 = 1,
  F64 = 2,
  U8 = 3,
  U16 = 4,
  U32 = 5,
  I32 = 6,
  I64 = 7
};

template <typename T>
struct DTypeOf;

template <>
struct DTypeOf<float> {
  static constexpr DType value = DType::F32;
};
template <>
struct DTypeOf<double> {
  static constexpr DType value = DType::F64;
};
template <>
struct DTypeOf<std::uint8_t> {
  static constexpr DType value = DType::U8;
};
template <>
struct DTypeOf<std::uint16_t> {
  static constexpr DType value = DType::U16;
};
template <>
struct DTypeOf<std::uint32_t> {
  static constexpr DType value = DType::U32;
};
template <>
struct DTypeOf<std::int32_t> {
  static constexpr DType value = DType::I32;
};
template <>
struct DTypeOf<std::int64_t> {
  static constexpr DType value = DType::I64;
};

inline std::ostream& operator<<(std::ostream& os, DType dtype) {
  return os << static_cast<int>(dtype);
}

inline std::size_t dtypeSize(DType dtype) {
  switch (dtype) {
    case DType::F32:
      return sizeof(float);
    case DType::F64:
      return sizeof(double);
    case DType::U8:
      return sizeof(std::uint8_t);
    case DType::U16:
      return sizeof(std::uint16_t);
    case DType::U32:
      return sizeof(std::uint32_t);
    case DType::I32:
      return sizeof(std::int32_t);
    case DType::I64:
      return sizeof(std::int64_t);
    default:
      return 0;
  }
}

// Piece of a block field set on one rank.  2D pieces pad the third dimension
// with extent 1 / zero stride so consumers can treat both dimensions alike.
struct PieceMeta {
  int rank = 0;
  int blockId = -1;
  std::uint8_t level = 0;
  std::uint8_t dim = 2;
  std::array<int, 3> extent{1, 1, 1};
  std::array<int, 3> ownedOffset{0, 0, 0};
  std::array<int, 3> blockMesh{1, 1, 1};
  std::array<int, 3> overlap{0, 0, 0};
  std::array<double, 3> origin{0.0, 0.0, 0.0};
  double voxelSize = 1.0;
  std::array<std::int64_t, 3> indexOrigin{0, 0, 0};
  std::uint64_t geometryGeneration = 0;
};

// Read-only strided view of one field on one piece.  data points at component
// 0 of the owned (0,0,0) cell; cellStrideBytes are byte offsets to the next
// cell in x/y/z, componentStrideBytes to the next component of the same cell.
// Views are valid only for the duration of the sink callback.
struct FieldView {
  const char* name = nullptr;
  const void* data = nullptr;
  DType dtype = DType::Unknown;
  std::uint8_t components = 0;
  bool interleaved = true;
  std::array<std::ptrdiff_t, 3> cellStrideBytes{0, 0, 0};
  std::ptrdiff_t componentStrideBytes = 0;
  std::array<int, 3> extent{1, 1, 1};
  const char* unit = nullptr;
};

struct FrameInfo {
  std::int64_t step = 0;
  double time = 0.0;
  std::uint32_t frameId = 0;
};

struct PieceView {
  PieceMeta meta;
  const FieldView* fields = nullptr;
  std::size_t fieldCount = 0;
};

namespace detail {

template <typename ValueType>
struct ValueTraits {
  using Scalar = ValueType;
  static constexpr unsigned components = 1;
  static constexpr bool interleaved = true;
};

template <typename T, unsigned D>
struct ValueTraits<Vector<T, D>> {
  using Scalar = T;
  static constexpr unsigned components = D;
  static constexpr bool interleaved = true;
};

template <typename ArrayType>
struct IsGenericArray : std::false_type {};
template <typename T>
struct IsGenericArray<GenericArray<T>> : std::true_type {};

template <typename FieldType>
struct FieldTraits {
  using ArrayType = typename FieldType::array_type;
  static constexpr bool valid =
    IsGenericArray<ArrayType>::value && FieldType::array_dim == 1;
  using ValueType = typename ArrayType::value_type;
  using Scalar = typename ValueTraits<ValueType>::Scalar;
  static constexpr unsigned components = ValueTraits<ValueType>::components;
  static constexpr DType dtype = DTypeOf<Scalar>::value;
  static constexpr bool interleaved = ValueTraits<ValueType>::interleaved;
};

template <unsigned D>
std::array<int, 3> paddedExtent(const Vector<int, D>& v, int pad) {
  std::array<int, 3> out{pad, pad, pad};
  for (unsigned d = 0; d < D; ++d) out[d] = v[d];
  return out;
}

template <typename T, unsigned D>
PieceMeta makePieceMeta(const Block<T, D>& block, const BlockGeometry<T, D>& geo) {
  PieceMeta meta;
  meta.rank = mpi().getRank();
  meta.blockId = block.getBlockId();
  meta.level = block.getLevel();
  meta.dim = static_cast<std::uint8_t>(D);
  const int overlap = block.getOverlap();
  meta.extent = paddedExtent(block.getBaseBlock().getMesh(), 1);
  meta.blockMesh = paddedExtent(block.getMesh(), 1);
  meta.ownedOffset = paddedExtent(Vector<int, D>(), 0);
  for (unsigned d = 0; d < D; ++d) meta.ownedOffset[d] = overlap;
  meta.overlap = paddedExtent(Vector<int, D>(), 0);
  for (unsigned d = 0; d < D; ++d) meta.overlap[d] = overlap;
  const auto& min_center = block.getMinCenter();
  const T voxel = block.getVoxelSize();
  const auto& idx_min = block.getBaseBlock().getIdxBlock().getMin();
  for (unsigned d = 0; d < D; ++d) {
    meta.origin[d] = static_cast<double>(min_center[d] + T(overlap) * voxel);
    meta.indexOrigin[d] = static_cast<std::int64_t>(idx_min[d]);
  }
  meta.voxelSize = static_cast<double>(voxel);
  meta.geometryGeneration = geo.getGeometryGeneration();
  return meta;
}

template <typename T, unsigned D>
FieldView makeFieldView(const Block<T, D>& block, const PieceMeta& meta,
                        const void* array_data, std::ptrdiff_t scalar_size,
                        DType dtype, unsigned components, bool interleaved,
                        std::ptrdiff_t value_size) {
  FieldView view;
  view.dtype = dtype;
  view.components = static_cast<std::uint8_t>(components);
  view.interleaved = interleaved;
  view.extent = meta.extent;
  const auto& proj = block.getProjection();
  for (unsigned d = 0; d < D; ++d) {
    view.cellStrideBytes[d] =
      static_cast<std::ptrdiff_t>(proj[d]) * value_size;
  }
  view.componentStrideBytes = scalar_size;
  const char* base = static_cast<const char*>(array_data);
  std::ptrdiff_t linear_offset = 0;
  for (unsigned d = 0; d < D; ++d) {
    linear_offset +=
      static_cast<std::ptrdiff_t>(meta.ownedOffset[d]) * proj[d] * value_size;
  }
  view.data = base + linear_offset;
  return view;
}

}  // namespace detail

// Sink interface:
//   begin(FrameInfo, pieceCount)
//   piece(const PieceView&)
//   end()
// Views passed to piece() are non-owning and valid only during the call.
template <typename T, unsigned Dim>
class Snapshotter {
 public:
  static_assert(Dim == 2 || Dim == 3, "Snapshotter supports 2D and 3D blocks");

  using BlockType = Block<T, Dim>;

  explicit Snapshotter(const BlockGeometry<T, Dim>& geo) : _geo(geo) {}

  template <typename FieldType>
  void registerField(const char* name, const BlockFieldManager<FieldType, T, Dim>& fm,
                     const char* unit = "lattice") {
    using Traits = detail::FieldTraits<FieldType>;
    static_assert(Traits::valid,
                  "Snapshotter fields must be GenericField<GenericArray<...>, Base> "
                  "with array_dim == 1");
    if (fm.size() != static_cast<std::size_t>(_geo.getBlockNum())) {
      std::cerr << "[flbsnap] registerField('" << (name ? name : "")
                << "'): block count mismatch" << std::endl;
      std::exit(1);
    }
    Binding binding;
    binding.name = name ? name : "";
    binding.unit = unit ? unit : "";
    using ArrayType = typename Traits::ArrayType;
    binding.make = [&fm](const BlockType& block, const PieceMeta& meta,
                         std::size_t blockIdx) {
      const auto& field = fm.getBlockField(static_cast<int>(blockIdx));
      const ArrayType& array = field.getField(0);
      return detail::makeFieldView<T, Dim>(
        block, meta, array.getdataPtr(),
        static_cast<std::ptrdiff_t>(sizeof(typename Traits::Scalar)),
        Traits::dtype, Traits::components, Traits::interleaved,
        static_cast<std::ptrdiff_t>(sizeof(typename Traits::ValueType)));
    };
    _bindings.push_back(std::move(binding));
  }

  // Register a computed field (for example a POP moment or a derived scalar).
  // The provider owns the returned buffer and must keep it valid until capture
  // finishes; extent is filled from the piece metadata.
  using ProviderFn =
    std::function<FieldView(const BlockType&, const PieceMeta&, std::size_t)>;
  void registerProvider(const char* name, const char* unit, ProviderFn make) {
    Binding binding;
    binding.name = name ? name : "";
    binding.unit = unit ? unit : "";
    binding.make = std::move(make);
    _bindings.push_back(std::move(binding));
  }

  std::size_t fieldCount() const { return _bindings.size(); }
  const BlockGeometry<T, Dim>& geometry() const { return _geo; }

  template <typename Sink>
  void capture(std::int64_t step, double time, Sink& sink) {
    if (_bindings.empty()) return;
    FrameInfo info;
    info.step = step;
    info.time = time;
    info.frameId = ++_frameId;
    sink.begin(info, static_cast<std::size_t>(_geo.getBlockNum()));
    _views.resize(_bindings.size());
    for (int b = 0; b < _geo.getBlockNum(); ++b) {
      const BlockType& block = _geo.getBlock(b);
      const PieceMeta piece_meta = detail::makePieceMeta<T, Dim>(block, _geo);
      for (std::size_t i = 0; i < _bindings.size(); ++i) {
        FieldView view =
          _bindings[i].make(block, piece_meta, static_cast<std::size_t>(b));
        view.name = _bindings[i].name.c_str();
        view.unit = _bindings[i].unit.c_str();
        view.extent = piece_meta.extent;
        _views[i] = view;
      }
      PieceView piece;
      piece.meta = piece_meta;
      piece.fields = _views.data();
      piece.fieldCount = _views.size();
      sink.piece(piece);
    }
    sink.end();
  }

  template <typename Sink>
  void capture(std::int64_t step, Sink& sink) {
    capture(step, 0.0, sink);
  }

 private:
  struct Binding {
    std::string name;
    std::string unit;
    std::function<FieldView(const BlockType&, const PieceMeta&, std::size_t)> make;
  };

  const BlockGeometry<T, Dim>& _geo;
  std::vector<Binding> _bindings;
  std::vector<FieldView> _views;
  std::uint32_t _frameId = 0;
};

// Copies every registered field into a canonical contiguous layout:
// x fastest, then y, then z, components interleaved, scalar dtype unchanged.
// Buffers are owned by the sink and survive until the next capture.
class PackedSink {
 public:
  struct PackedField {
    std::string name;
    std::string unit;
    DType dtype = DType::Unknown;
    std::uint8_t components = 0;
    std::array<int, 3> extent{1, 1, 1};
    std::vector<std::uint8_t> bytes;
  };

  struct PackedPiece {
    PieceMeta meta;
    std::vector<PackedField> fields;
  };

  FrameInfo info;
  std::vector<PackedPiece> pieces;

  void begin(const FrameInfo& frame, std::size_t pieceCount) {
    info = frame;
    pieces.resize(pieceCount);
    _pieceIndex = 0;
  }

  void piece(const PieceView& piece) {
    if (_pieceIndex >= pieces.size()) {
      std::cerr << "[flbsnap] PackedSink: too many pieces" << std::endl;
      std::exit(1);
    }
    PackedPiece& out = pieces[_pieceIndex++];
    out.meta = piece.meta;
    out.fields.resize(piece.fieldCount);
    for (std::size_t i = 0; i < piece.fieldCount; ++i) {
      pack(piece.fields[i], out.fields[i]);
    }
  }

  void end() {
    _pieceIndex = 0;
  }

 private:
  static void pack(const FieldView& view, PackedField& out) {
    out.name = view.name ? view.name : "";
    out.unit = view.unit ? view.unit : "";
    out.dtype = view.dtype;
    out.components = view.components;
    out.extent = view.extent;
    const std::size_t elem = dtypeSize(view.dtype);
    if (elem == 0) {
      std::cerr << "[flbsnap] PackedSink: unsupported dtype" << std::endl;
      std::exit(1);
    }
    const std::size_t nx = static_cast<std::size_t>(view.extent[0]);
    const std::size_t ny = static_cast<std::size_t>(view.extent[1]);
    const std::size_t nz = static_cast<std::size_t>(view.extent[2]);
    const std::size_t count = nx * ny * nz * view.components;
    out.bytes.resize(count * elem);
    const char* base = static_cast<const char*>(view.data);
    std::uint8_t* dst = out.bytes.data();
    for (std::size_t k = 0; k < nz; ++k) {
      for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
          const char* cell = base +
            static_cast<std::ptrdiff_t>(i) * view.cellStrideBytes[0] +
            static_cast<std::ptrdiff_t>(j) * view.cellStrideBytes[1] +
            static_cast<std::ptrdiff_t>(k) * view.cellStrideBytes[2];
          for (std::size_t c = 0; c < view.components; ++c) {
            const char* src = cell + static_cast<std::ptrdiff_t>(c) *
                               view.componentStrideBytes;
            std::memcpy(dst, src, elem);
            dst += elem;
          }
        }
      }
    }
  }

  std::size_t _pieceIndex = 0;
};

// Copies named fields of each piece into caller-provided contiguous buffers,
// casting to the destination dtype and optionally masking cells by a flag bit
// (writing the 0/1 mask and zeroing selected fields for masked cells).  Pieces
// are appended in capture order, so a single-block capture fills flat arrays
// directly without an example-local sink.
class FlatOutputSink {
 public:
  void addField(const char* source, void* dest, DType dtype, unsigned components,
                bool zeroWhenMasked = true) {
    if (source == nullptr || dest == nullptr || dtype == DType::Unknown ||
        components == 0) {
      fail("FlatOutputSink: invalid field binding");
    }
    FieldBinding binding;
    binding.source = source;
    binding.dest = dest;
    binding.dtype = dtype;
    binding.components = components;
    binding.zeroWhenMasked = zeroWhenMasked;
    _fields.push_back(std::move(binding));
  }

  void setMask(const char* source, std::uint8_t flagName, std::uint8_t* dest) {
    _maskSource = source ? source : "";
    _maskFlag = flagName;
    _maskDest = dest;
  }

  void begin(const FrameInfo&, std::size_t) { _cellCursor = 0; }

  void piece(const PieceView& piece) {
    const FieldView* maskView =
      _maskSource.empty() ? nullptr : findField(piece, _maskSource.c_str());
    if (!_maskSource.empty() && maskView == nullptr) {
      fail("FlatOutputSink: mask field not found");
    }
    _prepared.resize(_fields.size());
    for (std::size_t b = 0; b < _fields.size(); ++b) {
      const FieldBinding& binding = _fields[b];
      const FieldView* view = findField(piece, binding.source.c_str());
      if (view == nullptr) fail("FlatOutputSink: source field not found");
      if (view->components != binding.components) {
        fail("FlatOutputSink: component count mismatch");
      }
      PreparedField& p = _prepared[b];
      const std::size_t element = dtypeSize(binding.dtype);
      p.view = view;
      p.dest = static_cast<char*>(binding.dest);
      p.dtype = binding.dtype;
      p.element = element;
      p.totalBytes = binding.components * element;
      p.components = binding.components;
      p.zeroWhenMasked = binding.zeroWhenMasked;
      p.componentStride = view->componentStrideBytes;
      p.cellStride = view->cellStrideBytes;
      // Same-dtype interleaved components need no scalar cast; copy them as
      // one block per cell or row.
      p.fast = view->dtype == binding.dtype && view->interleaved &&
        (binding.components == 1 ||
         view->componentStrideBytes == static_cast<std::ptrdiff_t>(element));
    }
    const bool hasMask = maskView != nullptr;
    const bool maskIsU8 = hasMask && maskView->dtype == DType::U8;
    const char* maskBase = hasMask ? static_cast<const char*>(maskView->data) : nullptr;
    const std::ptrdiff_t maskSx = hasMask ? maskView->cellStrideBytes[0] : 0;
    const std::ptrdiff_t maskSy = hasMask ? maskView->cellStrideBytes[1] : 0;
    const std::ptrdiff_t maskSz = hasMask ? maskView->cellStrideBytes[2] : 0;
    const int nx = piece.meta.extent[0];
    const int ny = piece.meta.extent[1];
    const int nz = piece.meta.extent[2];
    const std::size_t cellStart = _cellCursor;
    const std::size_t cellCount =
      static_cast<std::size_t>(nx) * ny * nz;
    _cellCursor += cellCount;

    const std::uint8_t* maskOut = nullptr;
    if (hasMask) {
      std::uint8_t* maskWrite = nullptr;
      if (_maskDest != nullptr) {
        maskWrite = _maskDest + cellStart;
      } else {
        _pieceMask.resize(cellCount);
        maskWrite = _pieceMask.data();
      }
      std::uint8_t* outRow = maskWrite;
      for (int k = 0; k < nz; ++k) {
        const char* maskK = maskBase +
          static_cast<std::ptrdiff_t>(k) * maskSz;
        for (int j = 0; j < ny; ++j) {
          const char* maskPtr = maskK +
            static_cast<std::ptrdiff_t>(j) * maskSy;
          for (int i = 0; i < nx; ++i) {
            std::uint8_t flagValueByte = 0;
            if (maskIsU8) {
              std::memcpy(&flagValueByte, maskPtr, sizeof(flagValueByte));
            } else {
              flagValueByte = static_cast<std::uint8_t>(
                readAsDouble(maskView->dtype, maskPtr));
            }
            *outRow++ = (flagValueByte & _maskFlag) != 0 ? 1 : 0;
            maskPtr += maskSx;
          }
        }
      }
      maskOut = maskWrite;
    }

    for (std::size_t b = 0; b < _prepared.size(); ++b) {
      const PreparedField& p = _prepared[b];
      char* dst = p.dest + cellStart * p.totalBytes;
      const char* base = static_cast<const char*>(p.view->data);
      const bool maskedZero = maskOut != nullptr && p.zeroWhenMasked;
      const std::uint8_t* maskRow = maskOut;
      // When cells are packed along x, copy whole unmasked runs per row.
      if (p.fast && p.cellStride[0] ==
                     static_cast<std::ptrdiff_t>(p.totalBytes)) {
        const std::size_t rowBytes =
          static_cast<std::size_t>(nx) * p.totalBytes;
        for (int k = 0; k < nz; ++k) {
          const char* srcK = base +
            static_cast<std::ptrdiff_t>(k) * p.cellStride[2];
          for (int j = 0; j < ny; ++j) {
            const char* srcRow = srcK +
              static_cast<std::ptrdiff_t>(j) * p.cellStride[1];
            if (!maskedZero) {
              std::memcpy(dst, srcRow, rowBytes);
              dst += rowBytes;
              continue;
            }
            bool anyMasked = false;
            for (int i = 0; i < nx; ++i) {
              if (maskRow[i] != 0) {
                anyMasked = true;
                break;
              }
            }
            if (!anyMasked) {
              std::memcpy(dst, srcRow, rowBytes);
              dst += rowBytes;
            } else {
              int runStart = 0;
              for (int i = 0; i <= nx; ++i) {
                if (i < nx && maskRow[i] == 0) continue;
                if (i > runStart) {
                  std::memcpy(dst + static_cast<std::size_t>(runStart) * p.totalBytes,
                              srcRow + static_cast<std::size_t>(runStart) * p.totalBytes,
                              static_cast<std::size_t>(i - runStart) * p.totalBytes);
                }
                if (i < nx) {
                  std::memset(dst + static_cast<std::size_t>(i) * p.totalBytes,
                              0, p.totalBytes);
                }
                runStart = i + 1;
              }
              dst += rowBytes;
            }
            maskRow += nx;
          }
        }
        continue;
      }

      std::size_t localCell = 0;
      for (int k = 0; k < nz; ++k) {
        const char* srcK = base +
          static_cast<std::ptrdiff_t>(k) * p.cellStride[2];
        for (int j = 0; j < ny; ++j) {
          const char* srcCell = srcK +
            static_cast<std::ptrdiff_t>(j) * p.cellStride[1];
          for (int i = 0; i < nx; ++i) {
            const bool masked = maskOut != nullptr && maskOut[localCell] != 0;
            ++localCell;
            if (masked && p.zeroWhenMasked) {
              std::memset(dst, 0, p.totalBytes);
            } else if (p.fast) {
              std::memcpy(dst, srcCell, p.totalBytes);
            } else {
              for (unsigned c = 0; c < p.components; ++c) {
                const double value = readAsDouble(
                  p.view->dtype,
                  srcCell + static_cast<std::ptrdiff_t>(c) * p.componentStride);
                writeFromDouble(p.dtype, value,
                                dst + static_cast<std::size_t>(c) * p.element);
              }
            }
            dst += p.totalBytes;
            srcCell += p.cellStride[0];
          }
        }
      }
    }
  }

  void end() {}

 private:
  struct FieldBinding {
    std::string source;
    void* dest = nullptr;
    DType dtype = DType::Unknown;
    unsigned components = 0;
    bool zeroWhenMasked = true;
  };

  struct PreparedField {
    const FieldView* view = nullptr;
    char* dest = nullptr;
    DType dtype = DType::Unknown;
    std::size_t element = 0;
    std::size_t totalBytes = 0;
    unsigned components = 0;
    bool zeroWhenMasked = true;
    bool fast = false;
    std::ptrdiff_t componentStride = 0;
    std::array<std::ptrdiff_t, 3> cellStride{0, 0, 0};
  };

  static void fail(const char* message) {
    std::cerr << "[flbsnap] " << message << std::endl;
    std::exit(1);
  }

  static const FieldView* findField(const PieceView& piece, const char* name) {
    for (std::size_t i = 0; i < piece.fieldCount; ++i) {
      const FieldView& view = piece.fields[i];
      if (view.name != nullptr && std::strcmp(view.name, name) == 0) {
        return &view;
      }
    }
    return nullptr;
  }

  static double readAsDouble(DType dtype, const char* ptr) {
    switch (dtype) {
      case DType::F32: {
        float v{};
        std::memcpy(&v, ptr, sizeof(v));
        return static_cast<double>(v);
      }
      case DType::F64: {
        double v{};
        std::memcpy(&v, ptr, sizeof(v));
        return v;
      }
      case DType::U8: {
        std::uint8_t v{};
        std::memcpy(&v, ptr, sizeof(v));
        return static_cast<double>(v);
      }
      case DType::U16: {
        std::uint16_t v{};
        std::memcpy(&v, ptr, sizeof(v));
        return static_cast<double>(v);
      }
      case DType::U32: {
        std::uint32_t v{};
        std::memcpy(&v, ptr, sizeof(v));
        return static_cast<double>(v);
      }
      case DType::I32: {
        std::int32_t v{};
        std::memcpy(&v, ptr, sizeof(v));
        return static_cast<double>(v);
      }
      case DType::I64: {
        std::int64_t v{};
        std::memcpy(&v, ptr, sizeof(v));
        return static_cast<double>(v);
      }
      default:
        return 0.0;
    }
  }

  static void writeFromDouble(DType dtype, double value, char* ptr) {
    switch (dtype) {
      case DType::F32: {
        const float v = static_cast<float>(value);
        std::memcpy(ptr, &v, sizeof(v));
        return;
      }
      case DType::F64: {
        std::memcpy(ptr, &value, sizeof(value));
        return;
      }
      case DType::U8: {
        const std::uint8_t v = static_cast<std::uint8_t>(value);
        std::memcpy(ptr, &v, sizeof(v));
        return;
      }
      case DType::U16: {
        const std::uint16_t v = static_cast<std::uint16_t>(value);
        std::memcpy(ptr, &v, sizeof(v));
        return;
      }
      case DType::U32: {
        const std::uint32_t v = static_cast<std::uint32_t>(value);
        std::memcpy(ptr, &v, sizeof(v));
        return;
      }
      case DType::I32: {
        const std::int32_t v = static_cast<std::int32_t>(value);
        std::memcpy(ptr, &v, sizeof(v));
        return;
      }
      case DType::I64: {
        const std::int64_t v = static_cast<std::int64_t>(value);
        std::memcpy(ptr, &v, sizeof(v));
        return;
      }
      default:
        fail("FlatOutputSink: unsupported destination dtype");
    }
  }

  std::vector<FieldBinding> _fields;
  std::vector<PreparedField> _prepared;
  std::vector<std::uint8_t> _pieceMask;
  std::string _maskSource;
  std::uint8_t _maskFlag = 0;
  std::uint8_t* _maskDest = nullptr;
  std::size_t _cellCursor = 0;
};

}  // namespace flbsnap
