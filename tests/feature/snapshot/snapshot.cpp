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

// snapshot.cpp
// Single-block 2D/3D checks for Snapshotter field views, piece metadata and
// the packed sink.

#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"

using T = FLOAT;
int Thread_Num = 1;

namespace {

template <typename V>
V readBytes(const std::uint8_t* p) {
  V v{};
  std::memcpy(&v, p, sizeof(V));
  return v;
}

template <typename V>
V readView(const flbsnap::FieldView& view, int i, int j, int k, unsigned comp = 0) {
  const char* p = static_cast<const char*>(view.data) +
    static_cast<std::ptrdiff_t>(i) * view.cellStrideBytes[0] +
    static_cast<std::ptrdiff_t>(j) * view.cellStrideBytes[1] +
    static_cast<std::ptrdiff_t>(k) * view.cellStrideBytes[2] +
    static_cast<std::ptrdiff_t>(comp) * view.componentStrideBytes;
  return readBytes<V>(reinterpret_cast<const std::uint8_t*>(p));
}

const flbsnap::FieldView* findField(const flbsnap::PieceView& piece, const char* name) {
  for (std::size_t i = 0; i < piece.fieldCount; ++i) {
    if (piece.fields[i].name != nullptr &&
        std::strcmp(piece.fields[i].name, name) == 0) {
      return &piece.fields[i];
    }
  }
  return nullptr;
}

struct CheckSink {
  flbsnap::FrameInfo info;
  int begun = 0;
  int ended = 0;
  int pieces = 0;
  flbsnap::PieceMeta meta;
  std::vector<flbsnap::FieldView> fields;
  std::vector<double> rho;
  std::vector<double> velocity;
  std::vector<std::uint8_t> flag;
  int nx = 0, ny = 0, nz = 1;

  void begin(const flbsnap::FrameInfo& frame, std::size_t pieceCount) {
    ++begun;
    info = frame;
    pieces = 0;
    (void)pieceCount;
  }

  void piece(const flbsnap::PieceView& piece) {
    ++pieces;
    meta = piece.meta;
    fields.assign(piece.fields, piece.fields + piece.fieldCount);
    const flbsnap::FieldView* rhoV = findField(piece, "rho");
    const flbsnap::FieldView* velV = findField(piece, "velocity");
    const flbsnap::FieldView* flagV = findField(piece, "flag");
    CHECK(rhoV != nullptr);
    CHECK(velV != nullptr);
    CHECK(flagV != nullptr);
    if (!rhoV || !velV || !flagV) return;
    nx = piece.meta.extent[0];
    ny = piece.meta.extent[1];
    nz = piece.meta.extent[2];
    const unsigned dim = piece.meta.dim;
    rho.resize(static_cast<std::size_t>(nx) * ny * nz);
    velocity.resize(static_cast<std::size_t>(nx) * ny * nz * dim);
    flag.resize(static_cast<std::size_t>(nx) * ny * nz);
    for (int k = 0; k < nz; ++k) {
      for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
          const std::size_t idx =
            (static_cast<std::size_t>(k) * ny + j) * nx + i;
          rho[idx] = readView<double>(*rhoV, i, j, k);
          flag[idx] = readView<std::uint8_t>(*flagV, i, j, k);
          for (unsigned c = 0; c < dim; ++c)
            velocity[idx * dim + c] = readView<double>(*velV, i, j, k, c);
        }
      }
    }
  }

  void end() { ++ended; }
};

void test2D() {
  AABB<T, 2> domain(Vector<T, 2>{T(0), T(0)}, Vector<T, 2>{T(8), T(6)});
  BlockGeometry2D<T> geo(8, 6, 1, domain, T(1), 1);
  BlockFieldManager<RHO<T>, T, 2> rhoFM(geo, T(0));
  BlockFieldManager<VELOCITY<T, 2>, T, 2> velFM(geo, Vector<T, 2>{});
  BlockFieldManager<FLAG, T, 2> flagFM(geo, std::uint8_t(0));

  const auto& block = geo.getBlock(0);
  const auto& mesh = block.getMesh();
  const int overlap = block.getOverlap();
  auto& rhoArr = rhoFM.getBlockField(0).getField(0);
  auto& velArr = velFM.getBlockField(0).getField(0);
  auto& flagArr = flagFM.getBlockField(0).getField(0);
  for (int j = 0; j < mesh[1]; ++j) {
    for (int i = 0; i < mesh[0]; ++i) {
      const std::size_t id =
        static_cast<std::size_t>(i) + static_cast<std::size_t>(j) * mesh[0];
      rhoArr[id] = T(1000 + i + 100 * j);
      velArr[id] = Vector<T, 2>{T(i + 0.5), T(j + 0.25)};
      flagArr[id] = static_cast<std::uint8_t>((i + j) % 3 + 1);
    }
  }
  // Make halo cells distinctive so an offset bug shows up.
  rhoArr[0] = T(-999);
  velArr[0] = Vector<T, 2>{T(-1), T(-1)};

  flbsnap::Snapshotter<T, 2> snapshot(geo);
  CHECK_EQ(snapshot.fieldCount(), std::size_t{0});
  snapshot.registerField<RHO<T>>("rho", rhoFM);
  snapshot.registerField<VELOCITY<T, 2>>("velocity", velFM);
  snapshot.registerField<FLAG>("flag", flagFM);
  CHECK_EQ(snapshot.fieldCount(), std::size_t{3});

  CheckSink sink;
  snapshot.capture(7, 1.5, sink);
  CHECK_EQ(sink.begun, 1);
  CHECK_EQ(sink.ended, 1);
  CHECK_EQ(sink.pieces, 1);
  CHECK_EQ(sink.info.step, std::int64_t{7});
  CHECK_NEAR(sink.info.time, 1.5, 0.0);
  CHECK_EQ(sink.info.frameId, std::uint32_t{1});
  CHECK_EQ(sink.meta.rank, 0);
  CHECK_EQ(sink.meta.blockId, 0);
  CHECK_EQ(sink.meta.dim, 2);
  CHECK_EQ(sink.meta.level, 0);
  CHECK_EQ(sink.meta.extent[0], 8);
  CHECK_EQ(sink.meta.extent[1], 6);
  CHECK_EQ(sink.meta.extent[2], 1);
  CHECK_EQ(sink.meta.blockMesh[0], 10);
  CHECK_EQ(sink.meta.blockMesh[1], 8);
  CHECK_EQ(sink.meta.blockMesh[2], 1);
  CHECK_EQ(sink.meta.overlap[0], overlap);
  CHECK_EQ(sink.meta.ownedOffset[0], overlap);
  CHECK_NEAR(sink.meta.origin[0], 0.5, 1e-12);
  CHECK_NEAR(sink.meta.origin[1], 0.5, 1e-12);
  CHECK_NEAR(sink.meta.voxelSize, 1.0, 0.0);
  CHECK_EQ(sink.meta.geometryGeneration, geo.getGeometryGeneration());

  for (int j = 0; j < 6; ++j) {
    for (int i = 0; i < 8; ++i) {
      const std::size_t idx = static_cast<std::size_t>(j) * 8 + i;
      CHECK_NEAR(sink.rho[idx], static_cast<double>(1000 + (i + overlap) + 100 * (j + overlap)),
                 1e-12);
      CHECK_NEAR(sink.velocity[2 * idx], static_cast<double>(i + overlap) + 0.5, 1e-12);
      CHECK_NEAR(sink.velocity[2 * idx + 1], static_cast<double>(j + overlap) + 0.25,
                 1e-12);
      CHECK_EQ(sink.flag[idx],
               static_cast<std::uint8_t>(((i + overlap) + (j + overlap)) % 3 + 1));
    }
  }

  // Check descriptor fields through the stored copies.
  bool sawVelocity = false;
  for (const auto& v : sink.fields) {
    if (v.name && std::strcmp(v.name, "velocity") == 0) {
      sawVelocity = true;
      CHECK_EQ(v.dtype, flbsnap::DType::F64);
      CHECK_EQ(v.components, 2);
      CHECK(v.interleaved);
      CHECK_EQ(v.componentStrideBytes, std::ptrdiff_t(sizeof(double)));
      CHECK_EQ(v.cellStrideBytes[0],
               std::ptrdiff_t(sizeof(Vector<double, 2>)));
      CHECK_EQ(v.cellStrideBytes[1],
               std::ptrdiff_t(sizeof(Vector<double, 2>)) * mesh[0]);
      CHECK_EQ(v.cellStrideBytes[2], std::ptrdiff_t{0});
      CHECK_EQ(v.extent[0], 8);
      CHECK_EQ(v.extent[1], 6);
      CHECK_EQ(v.extent[2], 1);
    }
  }
  CHECK(sawVelocity);

  flbsnap::PackedSink packed;
  snapshot.capture(9, 2.0, packed);
  CHECK_EQ(packed.pieces.size(), std::size_t{1});
  CHECK_EQ(packed.info.step, std::int64_t{9});
  CHECK_EQ(packed.pieces[0].fields.size(), std::size_t{3});
  const auto& packedRho = packed.pieces[0].fields[0];
  const auto& packedVel = packed.pieces[0].fields[1];
  const auto& packedFlag = packed.pieces[0].fields[2];
  CHECK_EQ(packedRho.name, std::string("rho"));
  CHECK_EQ(packedRho.dtype, flbsnap::DType::F64);
  CHECK_EQ(packedRho.bytes.size(), std::size_t(8 * 6 * sizeof(double)));
  CHECK_EQ(packedVel.components, 2);
  CHECK_EQ(packedVel.bytes.size(), std::size_t(8 * 6 * 2 * sizeof(double)));
  CHECK_EQ(packedFlag.dtype, flbsnap::DType::U8);
  CHECK_EQ(packedFlag.bytes.size(), std::size_t(8 * 6));
  for (int j = 0; j < 6; ++j) {
    for (int i = 0; i < 8; ++i) {
      const std::size_t idx = static_cast<std::size_t>(j) * 8 + i;
      const double r = readBytes<double>(packedRho.bytes.data() + idx * sizeof(double));
      const double u =
        readBytes<double>(packedVel.bytes.data() + (2 * idx) * sizeof(double));
      const double v =
        readBytes<double>(packedVel.bytes.data() + (2 * idx + 1) * sizeof(double));
      CHECK_NEAR(r, static_cast<double>(1000 + (i + overlap) + 100 * (j + overlap)),
                 1e-12);
      CHECK_NEAR(u, static_cast<double>(i + overlap) + 0.5, 1e-12);
      CHECK_NEAR(v, static_cast<double>(j + overlap) + 0.25, 1e-12);
      CHECK_EQ(packedFlag.bytes[idx],
               static_cast<std::uint8_t>(((i + overlap) + (j + overlap)) % 3 + 1));
    }
  }

  // FlatOutputSink casts into contiguous destination arrays and applies a
  // flag-bit mask, zeroing masked fields.
  std::vector<float> flatVel(8 * 6 * 2, -1.0f);
  std::vector<float> flatRho(8 * 6, -1.0f);
  std::vector<std::uint8_t> flatMask(8 * 6, 99);
  flbsnap::FlatOutputSink flat;
  flat.addField("velocity", flatVel.data(), flbsnap::DType::F32, 2);
  flat.addField("rho", flatRho.data(), flbsnap::DType::F32, 1);
  flat.setMask("flag", std::uint8_t(1), flatMask.data());
  snapshot.capture(10, 0.0, flat);
  for (int j = 0; j < 6; ++j) {
    for (int i = 0; i < 8; ++i) {
      const std::size_t idx = static_cast<std::size_t>(j) * 8 + i;
      const std::uint8_t fl =
        static_cast<std::uint8_t>(((i + overlap) + (j + overlap)) % 3 + 1);
      const bool masked = (fl & 1) != 0;
      CHECK_EQ(flatMask[idx], masked ? std::uint8_t(1) : std::uint8_t(0));
      if (masked) {
        CHECK_NEAR(flatRho[idx], 0.0, 0.0);
        CHECK_NEAR(flatVel[2 * idx], 0.0, 0.0);
        CHECK_NEAR(flatVel[2 * idx + 1], 0.0, 0.0);
      } else {
        CHECK_NEAR(flatRho[idx],
                   static_cast<float>(1000 + (i + overlap) + 100 * (j + overlap)),
                   1e-5);
        CHECK_NEAR(flatVel[2 * idx],
                   static_cast<float>(i + overlap) + 0.5f, 1e-5);
        CHECK_NEAR(flatVel[2 * idx + 1],
                   static_cast<float>(j + overlap) + 0.25f, 1e-5);
      }
    }
  }

  // A computed provider field uses the same capture path.
  std::vector<double> custom(8 * 6, 0.0);
  for (int j = 0; j < 6; ++j)
    for (int i = 0; i < 8; ++i)
      custom[static_cast<std::size_t>(j) * 8 + i] =
        static_cast<double>(i) + 10.0 * j;
  flbsnap::Snapshotter<T, 2> providerSnap(geo);
  providerSnap.registerProvider(
    "custom", "lattice",
    [&custom](const Block2D<T>&, const flbsnap::PieceMeta& meta,
              std::size_t) {
      flbsnap::FieldView view;
      view.data = custom.data();
      view.dtype = flbsnap::DType::F64;
      view.components = 1;
      view.interleaved = true;
      view.cellStrideBytes = {static_cast<std::ptrdiff_t>(sizeof(double)),
                              static_cast<std::ptrdiff_t>(sizeof(double) * meta.extent[0]),
                              0};
      view.componentStrideBytes = static_cast<std::ptrdiff_t>(sizeof(double));
      view.extent = meta.extent;
      return view;
    });
  struct ProviderSink {
    int pieces = 0;
    double total = 0.0;
    void begin(const flbsnap::FrameInfo&, std::size_t) {}
    void piece(const flbsnap::PieceView& p) {
      ++pieces;
      CHECK_EQ(p.fieldCount, std::size_t{1});
      if (p.fieldCount != 1) return;
      const auto& v = p.fields[0];
      for (int j = 0; j < p.meta.extent[1]; ++j)
        for (int i = 0; i < p.meta.extent[0]; ++i)
          total += readView<double>(v, i, j, 0);
    }
    void end() {}
  } providerSink;
  providerSnap.capture(11, providerSink);
  CHECK_EQ(providerSink.pieces, 1);
  double expectedTotal = 0.0;
  for (double x : custom) expectedTotal += x;
  CHECK_NEAR(providerSink.total, expectedTotal, 1e-12);

  // An empty Snapshotter is a no-op: no sink callbacks.
  flbsnap::Snapshotter<T, 2> empty(geo);
  CheckSink none;
  empty.capture(1, none);
  CHECK_EQ(none.begun, 0);
  CHECK_EQ(none.ended, 0);
  CHECK_EQ(none.pieces, 0);
}

void testFlatOutput() {
  // Same-type packed output: row-contiguous fast path, masked cells, a field
  // that ignores the mask, and direct U8 mask reads.
  const int nx = 4, ny = 3, nz = 1;
  const int rowStride = 6;  // padding after each row exercises cellStrideBytes[1]
  std::vector<float> srcVel(static_cast<std::size_t>(rowStride) * ny * 2, -9.0f);
  std::vector<float> srcRho(static_cast<std::size_t>(rowStride) * ny, -9.0f);
  std::vector<std::uint8_t> srcFlag(static_cast<std::size_t>(rowStride) * ny, 0);
  for (int j = 0; j < ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      const std::size_t p =
        static_cast<std::size_t>(j) * rowStride + i;
      srcVel[2 * p] = static_cast<float>(i) + 10.0f * j;
      srcVel[2 * p + 1] = static_cast<float>(i) - 0.5f * j;
      srcRho[p] = 100.0f + static_cast<float>(i + 10 * j);
      srcFlag[p] = static_cast<std::uint8_t>(
        (j == 2 || (i + j) % 2 == 0) ? 0 : 2);
    }
  }
  flbsnap::FieldView velView;
  velView.name = "velocity";
  velView.data = srcVel.data();
  velView.dtype = flbsnap::DType::F32;
  velView.components = 2;
  velView.interleaved = true;
  velView.cellStrideBytes = {static_cast<std::ptrdiff_t>(2 * sizeof(float)),
                             static_cast<std::ptrdiff_t>(rowStride) * 2 * sizeof(float),
                             0};
  velView.componentStrideBytes = static_cast<std::ptrdiff_t>(sizeof(float));
  velView.extent = {nx, ny, nz};
  flbsnap::FieldView rhoView = velView;
  rhoView.name = "rho";
  rhoView.data = srcRho.data();
  rhoView.components = 1;
  rhoView.cellStrideBytes = {static_cast<std::ptrdiff_t>(sizeof(float)),
                             static_cast<std::ptrdiff_t>(rowStride) * sizeof(float),
                             0};
  flbsnap::FieldView flagView = rhoView;
  flagView.name = "flag";
  flagView.data = srcFlag.data();
  flagView.dtype = flbsnap::DType::U8;
  flagView.cellStrideBytes = {1, rowStride, 0};
  flagView.componentStrideBytes = 1;
  flbsnap::FieldView fields[3] = {velView, rhoView, flagView};
  flbsnap::PieceView piece;
  piece.meta.extent = {nx, ny, nz};
  piece.fields = fields;
  piece.fieldCount = 3;

  std::vector<float> outVel(static_cast<std::size_t>(nx) * ny * 2, -1.0f);
  std::vector<float> outRho(static_cast<std::size_t>(nx) * ny, -1.0f);
  std::vector<float> outKeep(static_cast<std::size_t>(nx) * ny, -1.0f);
  std::vector<std::uint8_t> outMask(static_cast<std::size_t>(nx) * ny, 99);
  flbsnap::FlatOutputSink flat;
  flat.addField("velocity", outVel.data(), flbsnap::DType::F32, 2);
  flat.addField("rho", outRho.data(), flbsnap::DType::F32, 1);
  flat.addField("rho", outKeep.data(), flbsnap::DType::F32, 1, false);
  flat.setMask("flag", std::uint8_t(2), outMask.data());
  flat.begin(flbsnap::FrameInfo{}, 1);
  flat.piece(piece);
  flat.end();
  for (int j = 0; j < ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      const std::size_t src = static_cast<std::size_t>(j) * rowStride + i;
      const std::size_t idx = static_cast<std::size_t>(j) * nx + i;
      const bool masked = (j != 2 && (i + j) % 2 != 0);
      CHECK_EQ(outMask[idx], masked ? std::uint8_t(1) : std::uint8_t(0));
      CHECK_NEAR(outKeep[idx], srcRho[src], 0.0);
      if (masked) {
        CHECK_NEAR(outVel[2 * idx], 0.0f, 0.0);
        CHECK_NEAR(outVel[2 * idx + 1], 0.0f, 0.0);
        CHECK_NEAR(outRho[idx], 0.0f, 0.0);
      } else {
        CHECK_NEAR(outVel[2 * idx], srcVel[2 * src], 0.0);
        CHECK_NEAR(outVel[2 * idx + 1], srcVel[2 * src + 1], 0.0);
        CHECK_NEAR(outRho[idx], srcRho[src], 0.0);
      }
    }
  }

  // Same-type per-cell fast path when cells are not contiguous in x
  // (cellStrideBytes[0] > components * element).
  std::vector<float> padded(4 * 4, 0.0f);  // 2x2 cells, 16-byte cell stride
  for (int j = 0; j < 2; ++j)
    for (int i = 0; i < 2; ++i) {
      float* cell = padded.data() + (j * 2 + i) * 4;
      cell[0] = 1.0f + i;
      cell[1] = 2.0f + j;
    }
  flbsnap::FieldView paddedView = velView;
  paddedView.data = padded.data();
  paddedView.cellStrideBytes = {16, 32, 0};
  paddedView.extent = {2, 2, 1};
  std::vector<float> outPadded(2 * 2 * 2, -1.0f);
  flbsnap::FlatOutputSink paddedSink;
  paddedSink.addField("velocity", outPadded.data(), flbsnap::DType::F32, 2);
  flbsnap::PieceView paddedPiece;
  paddedPiece.meta.extent = {2, 2, 1};
  paddedPiece.fields = &paddedView;
  paddedPiece.fieldCount = 1;
  paddedSink.begin(flbsnap::FrameInfo{}, 1);
  paddedSink.piece(paddedPiece);
  paddedSink.end();
  for (int j = 0; j < 2; ++j)
    for (int i = 0; i < 2; ++i) {
      const std::size_t idx = static_cast<std::size_t>(j) * 2 + i;
      CHECK_NEAR(outPadded[2 * idx], 1.0f + i, 0.0);
      CHECK_NEAR(outPadded[2 * idx + 1], 2.0f + j, 0.0);
    }

  // Non-interleaved components and a non-U8 mask use the generic conversion
  // paths; pieces append at the running cell cursor.
  std::vector<float> planar(2 * 4, 0.0f);  // 2x2 cells, two planes
  for (std::size_t cell = 0; cell < 4; ++cell) {
    planar[cell] = 10.0f + static_cast<float>(cell);
    planar[4 + cell] = 20.0f + static_cast<float>(cell);
  }
  flbsnap::FieldView planarView = paddedView;
  planarView.data = planar.data();
  planarView.interleaved = false;
  planarView.cellStrideBytes = {sizeof(float), 2 * sizeof(float), 0};
  planarView.componentStrideBytes = 4 * sizeof(float);
  planarView.dtype = flbsnap::DType::F32;
  std::vector<double> maskD(2 * 2, 0.0);
  maskD[1] = 1.0;
  maskD[2] = 1.0;
  flbsnap::FieldView maskView = planarView;
  maskView.name = "maskF64";
  maskView.data = maskD.data();
  maskView.dtype = flbsnap::DType::F64;
  maskView.components = 1;
  maskView.cellStrideBytes = {sizeof(double), 2 * sizeof(double), 0};
  maskView.componentStrideBytes = sizeof(double);
  flbsnap::FieldView twoFields[2] = {planarView, maskView};
  flbsnap::PieceView planarPiece;
  planarPiece.meta.extent = {2, 2, 1};
  planarPiece.fields = twoFields;
  planarPiece.fieldCount = 2;
  std::vector<double> outPlanar(2 * 4 * 2, -1.0);
  std::vector<std::uint8_t> outPlanarMask(2 * 4, 99);
  flbsnap::FlatOutputSink planarSink;
  planarSink.addField("velocity", outPlanar.data(), flbsnap::DType::F64, 2);
  planarSink.setMask("maskF64", std::uint8_t(1), outPlanarMask.data());
  // Two identical pieces append into the same output arrays.
  planarSink.begin(flbsnap::FrameInfo{}, 2);
  planarSink.piece(planarPiece);
  planarSink.piece(planarPiece);
  planarSink.end();
  for (std::size_t pieceIdx = 0; pieceIdx < 2; ++pieceIdx) {
    for (std::size_t cell = 0; cell < 4; ++cell) {
      const std::size_t outCell = pieceIdx * 4 + cell;
      const bool masked = cell == 1 || cell == 2;
      CHECK_EQ(outPlanarMask[outCell], masked ? std::uint8_t(1) : std::uint8_t(0));
      if (masked) {
        CHECK_NEAR(outPlanar[2 * outCell], 0.0, 0.0);
        CHECK_NEAR(outPlanar[2 * outCell + 1], 0.0, 0.0);
      } else {
        CHECK_NEAR(outPlanar[2 * outCell],
                   static_cast<double>(10.0f + static_cast<float>(cell)), 0.0);
        CHECK_NEAR(outPlanar[2 * outCell + 1],
                   static_cast<double>(20.0f + static_cast<float>(cell)), 0.0);
      }
    }
  }
}

void test3D() {
  AABB<T, 3> domain(Vector<T, 3>{T(0), T(0), T(0)},
                    Vector<T, 3>{T(4), T(3), T(2)});
  BlockGeometry3D<T> geo(4, 3, 2, 1, domain, T(1), 1);
  BlockFieldManager<RHO<T>, T, 3> rhoFM(geo, T(0));
  BlockFieldManager<VELOCITY<T, 3>, T, 3> velFM(geo, Vector<T, 3>{});
  BlockFieldManager<FLAG, T, 3> flagFM(geo, std::uint8_t(0));

  const auto& block = geo.getBlock(0);
  const auto& mesh = block.getMesh();
  const int overlap = block.getOverlap();
  auto& rhoArr = rhoFM.getBlockField(0).getField(0);
  auto& velArr = velFM.getBlockField(0).getField(0);
  auto& flagArr = flagFM.getBlockField(0).getField(0);
  for (int k = 0; k < mesh[2]; ++k) {
    for (int j = 0; j < mesh[1]; ++j) {
      for (int i = 0; i < mesh[0]; ++i) {
        const std::size_t id =
          static_cast<std::size_t>(i) +
          static_cast<std::size_t>(j) * mesh[0] +
          static_cast<std::size_t>(k) * mesh[0] * mesh[1];
        rhoArr[id] = T(10 + i + 100 * j + 10000 * k);
        velArr[id] = Vector<T, 3>{T(i), T(j), T(k)};
        flagArr[id] = static_cast<std::uint8_t>((i + j + k) % 7 + 1);
      }
    }
  }

  flbsnap::Snapshotter<T, 3> snapshot(geo);
  snapshot.registerField<RHO<T>>("rho", rhoFM);
  snapshot.registerField<VELOCITY<T, 3>>("velocity", velFM);
  snapshot.registerField<FLAG>("flag", flagFM);
  CheckSink sink;
  snapshot.capture(3, 0.0, sink);
  CHECK_EQ(sink.pieces, 1);
  CHECK_EQ(sink.meta.dim, 3);
  CHECK_EQ(sink.meta.extent[0], 4);
  CHECK_EQ(sink.meta.extent[1], 3);
  CHECK_EQ(sink.meta.extent[2], 2);
  CHECK_EQ(sink.meta.blockMesh[0], 6);
  CHECK_EQ(sink.meta.blockMesh[1], 5);
  CHECK_EQ(sink.meta.blockMesh[2], 4);
  CHECK_EQ(sink.meta.overlap[0], overlap);
  CHECK_EQ(sink.meta.overlap[2], overlap);
  for (int k = 0; k < 2; ++k) {
    for (int j = 0; j < 3; ++j) {
      for (int i = 0; i < 4; ++i) {
        const std::size_t idx =
          (static_cast<std::size_t>(k) * 3 + j) * 4 + i;
        CHECK_NEAR(sink.rho[idx],
                   static_cast<double>(10 + (i + overlap) +
                                       100 * (j + overlap) +
                                       10000 * (k + overlap)),
                   1e-12);
        CHECK_NEAR(sink.velocity[3 * idx], static_cast<double>(i + overlap), 1e-12);
        CHECK_NEAR(sink.velocity[3 * idx + 1], static_cast<double>(j + overlap), 1e-12);
        CHECK_NEAR(sink.velocity[3 * idx + 2], static_cast<double>(k + overlap), 1e-12);
        CHECK_EQ(sink.flag[idx],
                 static_cast<std::uint8_t>((i + overlap + j + overlap + k + overlap) % 7 + 1));
      }
    }
  }
  for (const auto& v : sink.fields) {
    if (v.name && std::strcmp(v.name, "velocity") == 0) {
      CHECK_EQ(v.components, 3);
      CHECK_EQ(v.cellStrideBytes[2],
               std::ptrdiff_t(sizeof(Vector<double, 3>)) * mesh[0] * mesh[1]);
    }
  }

  flbsnap::PackedSink packed;
  snapshot.capture(5, 0.0, packed);
  CHECK_EQ(packed.pieces[0].fields[1].bytes.size(),
           std::size_t(4 * 3 * 2 * 3 * sizeof(double)));
  const auto& prow = packed.pieces[0].fields[0].bytes;
  CHECK_NEAR(readBytes<double>(prow.data() + (1 * 4 + 1) * sizeof(double)),
             static_cast<double>(10 + (1 + overlap) + 100 * (1 + overlap) +
                                 10000 * overlap),
             1e-12);
}

}  // namespace

int main() {
  test2D();
  testFlatOutput();
  test3D();
  return flbtest::summary("snapshot");
}
