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

// checkpoint_records.hh
// geometry identity, file header and block-mapping helpers for checkpoint.hh

#pragma once

#include "io/checkpoint.h"
#include "io/checkpoint_detail.hh"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
// POSIX directory listing (used to discover rank*.ck files)
#include <dirent.h>
#include <fstream>
#include <map>
#include <string>
#include <vector>

#include "geometry/voxel_geometry.h"

namespace flbckpt {

namespace detail {

// --- geometry identity block ------------------------------------------------
// Optional: present == 0 keeps the file usable for 2D callers that have no
// VoxelGeometry record, but then nothing can be validated on load.
void writeGeometryRecord(std::ostream& os, const GeometryRecord& g) {
  wVal<std::uint8_t>(os, g.present ? std::uint8_t{1} : std::uint8_t{0});
  if (!g.present) return;
  wVal<std::uint32_t>(os, g.nx);
  wVal<std::uint32_t>(os, g.ny);
  wVal<std::uint32_t>(os, g.nz);
  for (int i = 0; i < 3; ++i) wVal<double>(os, g.origin[i]);
  for (int i = 0; i < 3; ++i) wVal<double>(os, g.max[i]);
  wVal<double>(os, g.voxelSize);
  wVal<std::uint64_t>(os, g.digest);
  wVal<std::uint64_t>(os, static_cast<std::uint64_t>(g.entity.size()));
  for (std::uint16_t entity : g.entity) wVal<std::uint16_t>(os, entity);
  wVal<std::uint32_t>(os, static_cast<std::uint32_t>(g.patches.size()));
  for (const GeometryPatchRecord& patch : g.patches) {
    wVal<std::uint16_t>(os, patch.entity);
    wVal<std::uint8_t>(os, patch.kind);
    wVal<std::uint8_t>(os, std::uint8_t{0});
    wVal<std::uint64_t>(os, static_cast<std::uint64_t>(patch.cells.size()));
    for (std::uint64_t cell : patch.cells) wVal<std::uint64_t>(os, cell);
  }
}

void readGeometryRecord(std::istream& is, GeometryRecord& g) {
  std::uint8_t present = 0;
  rVal<std::uint8_t>(is, present);
  if (!is) die("truncated header (geometry presence)");
  g.present = present != 0;
  if (!g.present) return;
  rVal<std::uint32_t>(is, g.nx);
  rVal<std::uint32_t>(is, g.ny);
  rVal<std::uint32_t>(is, g.nz);
  if (g.nx == 0 || g.ny == 0 || g.nz == 0)
    die("geometry identity has a zero grid dimension");
  for (int i = 0; i < 3; ++i) rVal<double>(is, g.origin[i]);
  for (int i = 0; i < 3; ++i) rVal<double>(is, g.max[i]);
  rVal<double>(is, g.voxelSize);
  rVal<std::uint64_t>(is, g.digest);
  const std::uint64_t cells = static_cast<std::uint64_t>(g.nx) * g.ny * g.nz;
  std::uint64_t entityCount = 0;
  rVal<std::uint64_t>(is, entityCount);
  if (entityCount != cells)
    die("geometry identity entity count " + std::to_string(entityCount) +
        " does not match the grid (" + std::to_string(cells) + ")");
  g.entity.resize(static_cast<std::size_t>(entityCount));
  for (std::uint16_t& entity : g.entity) rVal<std::uint16_t>(is, entity);
  std::uint32_t patchCount = 0;
  rVal<std::uint32_t>(is, patchCount);
  if (patchCount > entityCount)
    die("geometry identity patch count " + std::to_string(patchCount) +
        " exceeds the cell count");
  g.patches.resize(patchCount);
  for (GeometryPatchRecord& patch : g.patches) {
    rVal<std::uint16_t>(is, patch.entity);
    rVal<std::uint8_t>(is, patch.kind);
    std::uint8_t pad = 0;
    rVal<std::uint8_t>(is, pad);
    std::uint64_t n = 0;
    rVal<std::uint64_t>(is, n);
    if (n > entityCount)
      die("geometry identity patch holds more cells than the grid");
    patch.cells.resize(static_cast<std::size_t>(n));
    for (std::uint64_t& cell : patch.cells) {
      rVal<std::uint64_t>(is, cell);
      if (cell >= entityCount) die("geometry identity patch cell is outside the grid");
    }
  }
  if (!is) die("truncated geometry identity block");
}

template <typename Geometry>
GeometryRecord makeGeometryRecord(const Geometry& geometry) {
  GeometryRecord record;
  record.present = true;
  record.nx = static_cast<std::uint32_t>(geometry.getNx());
  record.ny = static_cast<std::uint32_t>(geometry.getNy());
  record.nz = static_cast<std::uint32_t>(geometry.getNz());
  const auto& min = geometry.getDomain().getMin();
  const auto& max = geometry.getDomain().getMax();
  for (int i = 0; i < 3; ++i) {
    record.origin[i] = static_cast<double>(min[i]);
    record.max[i] = static_cast<double>(max[i]);
  }
  record.voxelSize = static_cast<double>(geometry.getVoxelSize());
  record.digest = flbgeo::geometryDigest(geometry);
  record.entity.resize(geometry.size());
  for (std::size_t id = 0; id < geometry.size(); ++id) {
    record.entity[id] = geometry.getEntity(id);
  }
  record.patches.resize(geometry.getPatchCount());
  for (std::size_t p = 0; p < geometry.getPatchCount(); ++p) {
    const flbgeo::BoundaryPatch& patch = geometry.getPatch(p);
    GeometryPatchRecord& out = record.patches[p];
    out.entity = patch.Entity;
    out.kind = static_cast<std::uint8_t>(patch.Kind);
    out.cells.assign(patch.Cells.begin(), patch.Cells.end());
  }
  return record;
}

// two rank files must describe the same record; the digest covers
// role/entity/material/patch/band, the rest is the grid and origin
inline bool sameGeometryRecord(const GeometryRecord& a, const GeometryRecord& b) {
  if (a.present != b.present) return false;
  if (!a.present) return true;
  return a.nx == b.nx && a.ny == b.ny && a.nz == b.nz && a.digest == b.digest &&
         a.voxelSize == b.voxelSize && a.origin[0] == b.origin[0] &&
         a.origin[1] == b.origin[1] && a.origin[2] == b.origin[2] &&
         a.max[0] == b.max[0] && a.max[1] == b.max[1] && a.max[2] == b.max[2];
}

// empty string = the live record matches the one in the file
inline std::string explainGeometryMismatch(const GeometryRecord& file,
                                           const GeometryRecord& live) {
  if (!file.present) return "";
  if (file.digest != live.digest)
    return "geometry digest mismatch: the record differs from the one that "
           "wrote this checkpoint";
  if (file.nx != live.nx || file.ny != live.ny || file.nz != live.nz)
    return "geometry grid mismatch: file " + std::to_string(file.nx) + "x" +
           std::to_string(file.ny) + "x" + std::to_string(file.nz) + ", live " +
           std::to_string(live.nx) + "x" + std::to_string(live.ny) + "x" +
           std::to_string(live.nz);
  if (file.voxelSize != live.voxelSize)
    return "geometry voxel size mismatch";
  for (int i = 0; i < 3; ++i) {
    if (file.origin[i] != live.origin[i] || file.max[i] != live.max[i])
      return "geometry domain mismatch (origin or extent)";
  }
  return "";
}

}  // namespace detail

// ---------------------------------------------------------------------------
// file header
// ---------------------------------------------------------------------------
namespace detail {

void writeHeader(std::ostream& os, const CheckpointHeader& h) {
  os.write(kMagic, static_cast<std::streamsize>(std::strlen(kMagic)));
  wVal<std::uint32_t>(os, kFormatVersion);
  wVal<std::int64_t>(os, h.step);
  wVal<std::int32_t>(os, h.rank);
  wVal<std::int32_t>(os, h.nranks);
  wVal<std::uint32_t>(os, h.dim);
  writeGeometryRecord(os, h.geometry);
  wVal<std::uint64_t>(os, static_cast<std::uint64_t>(h.blocks.size()));
  for (const auto& b : h.blocks) {
    wVal<std::int32_t>(os, b.blockid);
    wVal<std::uint8_t>(os, b.level);
    wVal<std::int32_t>(os, b.overlap);
    wVal<std::uint32_t>(os, b.dim);
    wVal<std::uint32_t>(os, static_cast<std::uint32_t>(b.mesh.size()));
    for (int m : b.mesh) wVal<std::int32_t>(os, m);
    wVal<std::uint64_t>(os, b.n);
  }
  wVal<std::uint64_t>(os, static_cast<std::uint64_t>(h.fields.size()));
  for (const auto& f : h.fields) {
    wVal<std::uint32_t>(os, f.index);
    wVal<std::uint32_t>(os, f.array_dim);
    wVal<std::uint32_t>(os, static_cast<std::uint32_t>(f.tag));
    wVal<std::uint32_t>(os, f.elem_dim);
    wStr(os, f.name);
    wVal<std::uint64_t>(os, static_cast<std::uint64_t>(f.counts.size()));
    for (const auto& c : f.counts) {
      wVal<std::uint32_t>(os, static_cast<std::uint32_t>(c.size()));
      for (std::uint64_t v : c) wVal<std::uint64_t>(os, v);
    }
  }
}

void readHeaderFrom(std::istream& is, CheckpointHeader& h) {
  char magic[8] = {0};
  is.read(magic, static_cast<std::streamsize>(std::strlen(kMagic)));
  if (std::memcmp(magic, kMagic, std::strlen(kMagic)) != 0)
    die("not a FreeLB checkpoint file (bad magic)");
  rVal<std::uint32_t>(is, h.version);
  rVal<std::int64_t>(is, h.step);
  rVal<std::int32_t>(is, h.rank);
  rVal<std::int32_t>(is, h.nranks);
  rVal<std::uint32_t>(is, h.dim);
  if (h.version != kFormatVersion)
    die("checkpoint format version " + std::to_string(h.version) +
        " is not supported by this build (expects " + std::to_string(kFormatVersion) +
        "); the file must be re-created");
  readGeometryRecord(is, h.geometry);
  std::uint64_t nb = 0;
  rVal<std::uint64_t>(is, nb);
  h.blocks.resize(static_cast<std::size_t>(nb));
  for (auto& b : h.blocks) {
    rVal<std::int32_t>(is, b.blockid);
    rVal<std::uint8_t>(is, b.level);
    rVal<std::int32_t>(is, b.overlap);
    rVal<std::uint32_t>(is, b.dim);
    std::uint32_t nm = 0;
    rVal<std::uint32_t>(is, nm);
    b.mesh.resize(nm);
    for (auto& m : b.mesh) rVal<std::int32_t>(is, m);
    rVal<std::uint64_t>(is, b.n);
  }
  std::uint64_t nf = 0;
  rVal<std::uint64_t>(is, nf);
  h.fields.resize(static_cast<std::size_t>(nf));
  for (auto& f : h.fields) {
    rVal<std::uint32_t>(is, f.index);
    rVal<std::uint32_t>(is, f.array_dim);
    std::uint32_t tag = 0;
    rVal<std::uint32_t>(is, tag);
    f.tag = static_cast<ElemTag>(tag);
    rVal<std::uint32_t>(is, f.elem_dim);
    f.name = rStr(is);
    std::uint64_t nblk = 0;
    rVal<std::uint64_t>(is, nblk);
    f.counts.resize(static_cast<std::size_t>(nblk));
    for (auto& c : f.counts) {
      std::uint32_t na = 0;
      rVal<std::uint32_t>(is, na);
      c.resize(na);
      for (auto& v : c) rVal<std::uint64_t>(is, v);
    }
  }
}

// Cross-rank restore: map every rank file of this step by blockid.  blockid is
// global and LoadBalancing only changes ownership, so it matches blocks across
// different decompositions.
// NB: no user-declared destructor -- it would suppress the implicit move
// constructor, and std::ifstream is not copyable.
struct RankFileSet {
  std::vector<std::string> paths;
  std::vector<std::ifstream> streams;
  std::vector<CheckpointHeader> headers;
  std::int64_t step = 0;
  std::int32_t nranks = 0;
};

inline RankFileSet openRankFiles(const std::string& dir, std::int64_t step,
                                 bool needPayload = true) {
  RankFileSet set;
  set.step = step;
  const std::string stepdir = dir + "/step_" + std::to_string(step);
  // list rank*.ck under stepdir
  std::vector<std::string> paths;
  if (DIR* d = opendir(stepdir.c_str())) {
    while (dirent* e = readdir(d)) {
      const std::string name = e->d_name;
      if (name.size() > 3 && name.compare(0, 4, "rank") == 0 &&
          name.compare(name.size() - 3, 3, ".ck") == 0)
        paths.push_back(stepdir + "/" + name);
    }
    closedir(d);
  }
  if (paths.empty()) die("no rank*.ck checkpoint files in " + stepdir);
  std::sort(paths.begin(), paths.end());
  const std::size_t nf = paths.size();
  set.paths = paths;
  set.streams.reserve(nf);
  set.headers.resize(nf);
  set.nranks = static_cast<std::int32_t>(nf);
  for (std::size_t i = 0; i < nf; ++i) {
    std::ifstream is(paths[i], std::ios::binary);
    if (!is) die("cannot open " + paths[i]);
    readHeaderFrom(is, set.headers[i]);
    if (set.headers[i].step != step)
      die(paths[i] + " holds step " + std::to_string(set.headers[i].step) +
          ", expected " + std::to_string(step));
    set.streams.push_back(std::move(is));
  }
  return set;
}

// compare two block records for the same block (geometric identity)
inline bool sameBlock(const BlockRecord& a, const BlockRecord& b) {
  return a.blockid == b.blockid && a.level == b.level && a.overlap == b.overlap &&
         a.dim == b.dim && a.mesh == b.mesh && a.n == b.n;
}

// merge the block tables of all rank files and align them with the current
// geometry by blockid:
//   - the file holds one record per block id, matching the geometric record of
//     the rank that owns that block
//   - the total (global) block count must equal the run's; the ownership split
//     may differ, so 2->1, 1->2 and 2->2 restarts are all allowed
// outputs fileToLive[fileIdx][blockIdx] = local block index (-1 if not ours)
std::string buildBlockMapping(const RankFileSet& files, const CheckpointHeader& live,
                              std::vector<std::vector<int>>& fileToLive) {
  std::vector<char> found(live.blocks.size(), 0);
  std::map<std::int32_t, int> occurrences;  // block id -> number of files holding it
  fileToLive.assign(files.headers.size(), std::vector<int>{});
  for (std::size_t f = 0; f < files.headers.size(); ++f) {
    const auto& hdr = files.headers[f];
    fileToLive[f].assign(hdr.blocks.size(), -1);
    for (std::size_t b = 0; b < hdr.blocks.size(); ++b) {
      const std::int32_t blockid = hdr.blocks[b].blockid;
      if (++occurrences[blockid] > 1)
        return "block " + std::to_string(blockid) +
               " appears in more than one rank's checkpoint file";
      for (std::size_t l = 0; l < live.blocks.size(); ++l) {
        if (sameBlock(hdr.blocks[b], live.blocks[l])) {
          found[l] = 1;
          fileToLive[f][b] = static_cast<int>(l);
          break;
        }
      }
    }
  }
  // The files hold the whole block table; a rank file holds its owner's share.
  // Count the distinct ids once locally and the live ids globally, so the
  // comparison does not depend on how many ranks read the same file.
  const std::size_t fileBlocks = occurrences.size();
  unsigned long long localLive = live.blocks.size();
  unsigned long long globalLive = localLive;
#ifdef MPI_ENABLED
  MPI_Allreduce(&localLive, &globalLive, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM,
                MPI_COMM_WORLD);
#endif
  if (fileBlocks != globalLive)
    return "the checkpoint holds " + std::to_string(fileBlocks) +
           " blocks in total, this run has " + std::to_string(globalLive) +
           " (the block table must match; only the rank assignment may differ)";
  for (std::size_t l = 0; l < live.blocks.size(); ++l) {
    if (!found[l])
      return "block " + std::to_string(live.blocks[l].blockid) +
             " (mesh " + meshToString(live.blocks[l].mesh) + ") is missing from the " +
             "checkpoint; the decomposition or the geometry changed";
  }
  // the field metadata must match too (per field, matched by index)
  for (const auto& ff : files.headers[0].fields) {
    const FieldRecord* lf = nullptr;
    for (const auto& l : live.fields)
      if (l.index == ff.index) lf = &l;
    if (lf == nullptr) continue;  // extra field in the file: skip the payload, not an incompatibility
    if (lf->tag != ff.tag)
      return "field '" + ff.name + "' element type mismatch: file " +
             std::string(tagName(ff.tag)) + ", live " + std::string(tagName(lf->tag)) +
             " (rebuilt with different precision flags?)";
    if (lf->elem_dim != ff.elem_dim)
      return "field '" + ff.name + "' element dimension mismatch: file " +
             std::to_string(ff.elem_dim) + ", live " + std::to_string(lf->elem_dim);
    if (lf->name != ff.name)
      return "field " + std::to_string(ff.index) + " type mismatch: file '" + ff.name +
             "', live '" + lf->name + "'";
  }
  return "";
}

// compare the file header with the current geometry item by item and return
// the first mismatch (empty string = compatible)
std::string explainMismatch(const CheckpointHeader& file, const CheckpointHeader& live) {
  if (file.dim != live.dim)
    return "dimension mismatch: file " + std::to_string(file.dim) + "D, live " +
           std::to_string(live.dim) + "D";
  if (file.blocks.size() != live.blocks.size())
    return "block count mismatch: file " + std::to_string(file.blocks.size()) +
           ", live " + std::to_string(live.blocks.size()) +
           " (restart requires the same decomposition and MPI size)";
  for (std::size_t i = 0; i < file.blocks.size(); ++i) {
    const auto& a = file.blocks[i];
    const auto& b = live.blocks[i];
    if (a.blockid != b.blockid)
      return "block " + std::to_string(i) + " id mismatch: file " +
             std::to_string(a.blockid) + ", live " + std::to_string(b.blockid);
    if (a.level != b.level)
      return "block " + std::to_string(a.blockid) + " level mismatch: file " +
             std::to_string(static_cast<int>(a.level)) + ", live " +
             std::to_string(static_cast<int>(b.level));
    if (a.overlap != b.overlap)
      return "block " + std::to_string(a.blockid) + " overlap mismatch: file " +
             std::to_string(a.overlap) + ", live " + std::to_string(b.overlap);
    if (a.n != b.n)
      return "block " + std::to_string(a.blockid) + " cell count mismatch: file " +
             std::to_string(a.n) + ", live " + std::to_string(b.n);
    if (a.mesh != b.mesh)
      return "block " + std::to_string(a.blockid) + " mesh mismatch: file " +
             meshToString(a.mesh) + ", live " + meshToString(b.mesh);
  }
  for (const auto& ff : file.fields) {
    const FieldRecord* lf = nullptr;
    for (const auto& l : live.fields)
      if (l.index == ff.index) lf = &l;
    if (lf == nullptr) continue;  // extra field in the file: skip the payload, not an incompatibility
    if (lf->tag != ff.tag)
      return "field '" + ff.name + "' element type mismatch: file " +
             std::string(tagName(ff.tag)) + ", live " + std::string(tagName(lf->tag)) +
             " (rebuilt with different precision flags?)";
    if (lf->elem_dim != ff.elem_dim)
      return "field '" + ff.name + "' element dimension mismatch: file " +
             std::to_string(ff.elem_dim) + ", live " + std::to_string(lf->elem_dim);
    if (lf->name != ff.name)
      return "field " + std::to_string(ff.index) + " type mismatch: file '" + ff.name +
             "', live '" + lf->name + "'";
    if (lf->counts != ff.counts)
      return "field '" + ff.name + "' array size mismatch (geometry changed?)";
  }
  return "";
}

}  // namespace detail

}  // namespace flbckpt
