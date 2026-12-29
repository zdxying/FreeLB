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
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
 * PARTICULAR PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with FreeLB. If
 * not, see <https://www.gnu.org/licenses/>.
 *
 */

// comm_spawn_util.h
//
// Shared fixture for the tests that compare a single-rank reference against a
// child process launched with MPI_Comm_spawn: per-block checksum dumps, the
// spawn/disconnect sequence and the global sum.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <initializer_list>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "freelb.h"
#include "freelb.hh"

namespace flbtest {

using BlockMap = std::map<int, std::array<double, 3>>;

inline double scalarOf(double v) { return v; }
inline double scalarOf(std::uint8_t v) { return static_cast<double>(v); }
template <typename U, unsigned int D>
inline double scalarOf(const Vector<U, D>& v) {
  double s = 0;
  for (unsigned int d = 0; d < D; ++d) s += static_cast<double>(v[d]);
  return s;
}

inline bool writeBlocks(const std::string& path, const BlockMap& blocks) {
  std::ofstream os(path, std::ios::trunc);
  if (!os) return false;
  os << std::setprecision(17);
  for (const auto& kv : blocks) {
    os << kv.first << " " << kv.second[0] << " " << kv.second[1] << " "
       << kv.second[2] << "\n";
  }
  return true;
}

inline bool readBlocks(const std::string& path, BlockMap& out) {
  std::ifstream is(path);
  if (!is) return false;
  std::string line;
  while (std::getline(is, line)) {
    std::istringstream ls(line);
    int id = -1;
    std::array<double, 3> c{0, 0, 0};
    ls >> id >> c[0] >> c[1] >> c[2];
    if (id >= 0) out[id] = c;
  }
  return true;
}

inline std::string childFile(const std::string& tag, int np, int rank) {
  return "child_" + tag + "_" + std::to_string(np) + "_" + std::to_string(rank) +
         ".txt";
}

// Re-launch this executable `nranks` times with the given child arguments and
// wait until every child has disconnected.  mpi().init() must already have run.
inline bool spawnChildren(const char* exe, int nranks,
                          std::initializer_list<std::string> args) {
#ifdef MPI_ENABLED
  std::string cmd = std::string("./") + exe;
  std::vector<std::string> storage(args);
  std::vector<char*> argv;
  argv.reserve(storage.size() + 1);
  for (auto& s : storage) argv.push_back(const_cast<char*>(s.c_str()));
  argv.push_back(nullptr);

  MPI_Comm inter;
  std::vector<int> errcodes(static_cast<std::size_t>(nranks), 0);
  if (MPI_Comm_spawn(const_cast<char*>(cmd.c_str()), argv.data(), nranks,
                     MPI_INFO_NULL, 0, MPI_COMM_SELF, &inter,
                     errcodes.data()) != MPI_SUCCESS) {
    return false;
  }
  MPI_Barrier(inter);
  MPI_Comm_disconnect(&inter);
  return true;
#else
  (void)exe;
  (void)nranks;
  (void)args;
  return false;
#endif
}

// Child side of MPI_Comm_spawn: release the parent intercomm without
// finalising; MpiManager's destructor owns MPI_Finalize.
inline void disconnectParent() {
#ifdef MPI_ENABLED
  MPI_Comm parent = MPI_COMM_NULL;
  MPI_Comm_get_parent(&parent);
  if (parent != MPI_COMM_NULL) {
    MPI_Barrier(parent);
    MPI_Comm_disconnect(&parent);
  }
#endif
}

inline std::size_t globalSum(std::size_t local) {
#ifdef MPI_ENABLED
  unsigned long long value = local;
  unsigned long long sum = 0;
  MPI_Allreduce(&value, &sum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM,
                MPI_COMM_WORLD);
  return static_cast<std::size_t>(sum);
#else
  return local;
#endif
}

}  // namespace flbtest
