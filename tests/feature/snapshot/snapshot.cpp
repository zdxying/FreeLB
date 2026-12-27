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
  test3D();
  return flbtest::summary("snapshot");
}
