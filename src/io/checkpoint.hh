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

#pragma once

// checkpoint.hh
// implementation of checkpoint / restart
//
// file layout (one binary per rank):
//   magic "FLBCKPT" | u32 version | i64 step | i32 rank | i32 nranks | u32 dim
//   geometry identity:
//     u8 present
//     if present:
//       u32 nx | u32 ny | u32 nz
//       f64 origin[3] | f64 max[3] | f64 voxelSize | u64 digest
//       u64 nentity { u16 entity[] }          // nx*ny*nz, row-major
//       u32 npatches { u16 entity | u8 kind | u8 pad |
//                      u64 ncells { u64 cell[] } }
//   u64 nblocks { i32 blockid | u8 level | i32 overlap | u32 dim | u32 nmesh |
//                 i32 mesh[nmesh] | u64 n }
//   u64 nfields { u32 index | u32 array_dim | u32 tag | u32 elem_dim | u32 namelen |
//                 char name[] | u64 nblocks { u32 array_dim | u64 counts[] } }
//   payload: in meta field order, per field per block per array, u64 count +
//            raw bytes
//        (a Data<> scalar field has no count prefix; its size comes from
//         tag/elem_dim, and meta marks such fields with array_dim == 0)
//
// Restore assumption: replaying the setup with the same parameters gives a
// block-for-block identical geometry, so only fields and the step count are
// restored; a block-table mismatch is a hard error.  When a geometry identity
// is present, the grid, origin, voxel size and digest are validated too; a
// mismatch is a hard error, and read()/checkCompatible() refuse such a file
// because they cannot validate it.

#include "io/checkpoint.h"
#include "io/checkpoint_detail.hh"
#include "io/checkpoint_records.hh"

#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace flbckpt {

// ---------------------------------------------------------------------------
// public API
// ---------------------------------------------------------------------------
bool readHeader(const std::string& dir, std::int64_t step, CheckpointHeader& hdr) {
  if (step < 0) step = latestStep(dir);
  if (step < 0) {
    IF_MPI_RANK(0) { std::cerr << "[flbckpt] no checkpoint found in " << dir << std::endl; }
    return false;
  }
  const std::string path =
    dir + "/step_" + std::to_string(step) + "/rank" + std::to_string(mpi().getRank()) +
    ".ck";
  std::ifstream is(path, std::ios::binary);
  if (!is) {
    IF_MPI_RANK(0) { std::cerr << "[flbckpt] cannot open " << path << std::endl; }
    return false;
  }
  detail::readHeaderFrom(is, hdr);
  return true;
}

std::int64_t latestStep(const std::string& dir) {
  std::ifstream is(dir + "/latest");
  if (!is) return -1;
  std::int64_t step = -1;
  is >> step;
  return step;
}

// shared implementation; geometry == nullptr writes no identity block (the
// caller has no VoxelGeometry record, e.g. a 2D case)
template <typename... FMs>
void writeImpl(const std::string& dir, std::int64_t step,
               const GeometryRecord* geometry, FMs&... fms) {
  const int rank = mpi().getRank();
  const std::string stepdir = dir + "/step_" + std::to_string(step);
  DirCreator::Create_Dir(dir);
  DirCreator::Create_Dir(stepdir);
  mpi().barrier();

  detail::MetaCollector mc;
  mc.mode = detail::MetaCollector::Mode::Write;
  int dummy[] = {0, (mc.run(fms), 0)...};
  (void)dummy;

  mc.live.step = step;
  mc.live.rank = rank;
  mc.live.nranks = mpi().getSize();
  if (geometry != nullptr) mc.live.geometry = *geometry;

  // write a temporary file and rename it: a crash never leaves a partial
  // snapshot that looks complete
  const std::string tmp = stepdir + "/rank" + std::to_string(rank) + ".ck.tmp";
  const std::string dst = stepdir + "/rank" + std::to_string(rank) + ".ck";
  {
    std::ofstream os(tmp, std::ios::binary);
    if (!os) detail::die("cannot open " + tmp + " for writing");
    detail::writeHeader(os, mc.live);
    for (auto& w : mc.writers) w.second(os);
    os.flush();
    if (!os) detail::die("write failed for " + tmp);
  }
  if (std::rename(tmp.c_str(), dst.c_str()) != 0)
    detail::die("rename failed for " + tmp);
  mpi().barrier();

  // rank 0 writes "latest" last; its presence means this step's snapshot is
  // complete
  if (rank == 0) {
    const std::string latestTmp = dir + "/latest.tmp";
    {
      std::ofstream os(latestTmp, std::ios::trunc);
      os << step << "\n";
    }
    std::rename(latestTmp.c_str(), (dir + "/latest").c_str());
  }
  mpi().barrier();
}

// legacy path: no geometry identity is written
template <typename... FMs>
void write(const std::string& dir, std::int64_t step, FMs&... fms) {
  writeImpl(dir, step, nullptr, fms...);
}

// write the record's identity with the snapshot; readWithGeometry validates it
template <typename Geometry, typename... FMs>
void writeWithGeometry(const std::string& dir, std::int64_t step,
                       const Geometry& geometry, FMs&... fms) {
  const GeometryRecord record = detail::makeGeometryRecord(geometry);
  writeImpl(dir, step, &record, fms...);
}

template <typename... FMs>
std::int64_t readImpl(const std::string& dir, std::int64_t step,
                      const GeometryRecord* expected, FMs&... fms) {
  if (step < 0) step = latestStep(dir);
  if (step < 0) detail::die("no checkpoint found in " + dir);

  // ---- open **every** rank file of this step ----
  // difference from P1: P1 read only this rank's file (same rank count); here we
  // pick our blocks out of every rank file by blockid, so a different rank
  // count or a different decomposition can resume.
  detail::RankFileSet files = detail::openRankFiles(dir, step);

  // ---- geometry identity ----
  // Every rank writes the same record; a disagreement means the ranks built
  // different geometries.  A file that carries an identity must be validated:
  // a caller without a record cannot do that, so refuse rather than resume
  // into a possibly different geometry.
  const GeometryRecord& fileGeometry = files.headers[0].geometry;
  for (std::size_t f = 1; f < files.headers.size(); ++f) {
    if (!detail::sameGeometryRecord(fileGeometry, files.headers[f].geometry))
      detail::die("rank files of checkpoint " + dir + "/step_" +
                  std::to_string(step) + " disagree on the geometry identity");
  }
  if (fileGeometry.present) {
    if (expected == nullptr)
      detail::die("checkpoint " + dir + "/step_" + std::to_string(step) +
                  " carries a geometry identity; restart it with readWithGeometry()");
    const std::string why =
      detail::explainGeometryMismatch(fileGeometry, *expected);
    if (!why.empty())
      detail::die("checkpoint " + dir + "/step_" + std::to_string(step) +
                  " does not match this geometry: " + why);
  } else if (expected != nullptr) {
    IF_MPI_RANK(0) {
      std::cerr << "[flbckpt] warning: checkpoint " << dir << "/step_" << step
                << " has no geometry identity; the digest cannot be validated"
                << std::endl;
    }
  }

  detail::MetaCollector mc;
  mc.mode = detail::MetaCollector::Mode::Read;
  int dummy[] = {0, (mc.run(fms), 0)...};
  (void)dummy;

  // ---- validate and build the "file block -> local block" mapping ----
  std::vector<std::vector<int>> fileToLive;  // [fileIdx][blockIdx] = local block, -1 = not ours
  const std::string why = detail::buildBlockMapping(files, mc.live, fileToLive);
  if (!why.empty())
    detail::die("checkpoint " + dir + "/step_" + std::to_string(step) +
                " does not match this run: " + why);

  // ---- read the payload file by file, field by field, block by block ----
  for (std::size_t f = 0; f < files.streams.size(); ++f) {
    for (const auto& ff : files.headers[f].fields) {
      detail::MetaCollector::BlockReader reader = nullptr;
      for (auto& r : mc.readers)
        if (r.first == ff.index) reader = r.second;
      for (std::size_t b = 0; b < ff.counts.size(); ++b) {
        const int live = fileToLive[f][b];
        if (reader && live >= 0) {
          reader(files.streams[f], static_cast<std::size_t>(live), ff);
        } else {
          if (!reader) {
            IF_MPI_RANK(0) {
              std::cerr << "[flbckpt] warning: checkpoint field '" << ff.name
                        << "' is not present in this build; keeping its initial value"
                        << std::endl;
            }
          }
          detail::skipOneBlock(files.streams[f], ff, b);
        }
      }
    }
    if (!files.streams[f])
      detail::die("payload read failed for " + files.paths[f] + " (truncated file?)");
  }

#ifdef __CUDACC__
  for (auto& fn : mc.postRead) fn();
#endif
  mpi().barrier();
  return files.step;
}

template <typename... FMs>
std::int64_t read(const std::string& dir, std::int64_t step, FMs&... fms) {
  return readImpl(dir, step, nullptr, fms...);
}

template <typename Geometry, typename... FMs>
std::int64_t readWithGeometry(const std::string& dir, std::int64_t step,
                              const Geometry& geometry, FMs&... fms) {
  const GeometryRecord record = detail::makeGeometryRecord(geometry);
  return readImpl(dir, step, &record, fms...);
}

template <typename... FMs>
bool checkCompatibleImpl(const std::string& dir, std::int64_t step,
                         const GeometryRecord* expected, FMs&... fms) {
  if (step < 0) step = latestStep(dir);
  if (step < 0) return false;

  detail::MetaCollector mc;
  mc.mode = detail::MetaCollector::Mode::Check;
  int dummy[] = {0, (mc.run(fms), 0)...};
  (void)dummy;

  // open every rank file and run the same cross-decomposition validation
  // (without reading the payload)
  detail::RankFileSet files = detail::openRankFiles(dir, step, false);

  const GeometryRecord& fileGeometry = files.headers[0].geometry;
  for (std::size_t f = 1; f < files.headers.size(); ++f) {
    if (!detail::sameGeometryRecord(fileGeometry, files.headers[f].geometry)) {
      IF_MPI_RANK(0) {
        std::cerr << "[flbckpt] incompatible checkpoint " << dir << "/step_"
                  << std::to_string(step)
                  << ": rank files disagree on the geometry identity" << std::endl;
      }
      return false;
    }
  }
  if (fileGeometry.present) {
    if (expected == nullptr) {
      IF_MPI_RANK(0) {
        std::cerr << "[flbckpt] checkpoint " << dir << "/step_"
                  << std::to_string(step)
                  << " carries a geometry identity; check it with "
                     "checkCompatibleWithGeometry()" << std::endl;
      }
      return false;
    }
    const std::string why =
      detail::explainGeometryMismatch(fileGeometry, *expected);
    if (!why.empty()) {
      IF_MPI_RANK(0) {
        std::cerr << "[flbckpt] incompatible checkpoint " << dir << "/step_"
                  << std::to_string(step) << ": " << why << std::endl;
      }
      return false;
    }
  } else if (expected != nullptr) {
    IF_MPI_RANK(0) {
      std::cerr << "[flbckpt] warning: checkpoint " << dir << "/step_" << step
                << " has no geometry identity; the digest cannot be validated"
                << std::endl;
    }
  }

  std::vector<std::vector<int>> fileToLive;
  const std::string why = detail::buildBlockMapping(files, mc.live, fileToLive);
  if (!why.empty()) {
    IF_MPI_RANK(0) {
      std::cerr << "[flbckpt] incompatible checkpoint " << dir << "/step_"
                << std::to_string(step) << ": " << why << std::endl;
    }
    return false;
  }
  return true;
}

template <typename... FMs>
bool checkCompatible(const std::string& dir, std::int64_t step, FMs&... fms) {
  return checkCompatibleImpl(dir, step, nullptr, fms...);
}

template <typename Geometry, typename... FMs>
bool checkCompatibleWithGeometry(const std::string& dir, std::int64_t step,
                                 const Geometry& geometry, FMs&... fms) {
  const GeometryRecord record = detail::makeGeometryRecord(geometry);
  return checkCompatibleImpl(dir, step, &record, fms...);
}

}  // namespace flbckpt
