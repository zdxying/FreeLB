/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of
 * the GNU General Public License as published by the Free Software Foundation, either
 * version 3 of the License, or (at your option) any later version.
 *
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
 * PURPOSE. See the GNU General Public License for more details.
 */

// io/util: dependency-free IO helpers, merged from the former io/ini and io/dir
// targets.  Both exercise helpers that the vtk/vtm/vtu writers rely on
// (iniReader for parameter files, DirCreator for output directories), so they
// share one binary.

#include "freelb.h"
#include "freelb.hh"
#include "io/ini_reader.h"

#include <filesystem>
#include <fstream>

#include "../../test_util.h"

using T = float;

int main() {
  // ------------------------------- iniReader -------------------------------
  iniReader reader("test.ini");

  CHECK_EQ(reader.getValue<int>("int", "intx"), 25);
  CHECK_EQ(reader.getValue<std::string>("string", "stringx"), std::string("./output"));
  // T is float here: the parsed value is the nearest float, which is already
  // ~9e-10 away from the decimal spelling of 0.04.
  CHECK_NEAR(reader.getValue<T>("real", "realx"), 0.04, 1e-7);
  CHECK_NEAR(reader.getValue<T>("real", "realy"), 1.5e-4, 1e-7);

  std::vector<int> vec;
  reader.getVector<int>("vector", vec);
  CHECK_EQ(vec.size(), std::size_t(3));
  if (vec.size() == 3) {
    CHECK_EQ(vec[0], 1);
    CHECK_EQ(vec[1], 2);
    CHECK_EQ(vec[2], 3);
  }

  // Inline comments: `;`, `#`, and `//` (the latter only at a token
  // boundary).  Values are trimmed, and a `//` inside a path survives.
  CHECK_EQ(reader.getValue<int>("comments", "semi"), 3);
  CHECK_EQ(reader.getValue<int>("comments", "hash"), 4);
  CHECK_EQ(reader.getValue<int>("comments", "slash"), 5);
  CHECK_EQ(reader.getValue<std::string>("comments", "path"), std::string("./out//box"));

  // A section header may be indented and its name may be padded.
  CHECK_EQ(reader.getValue<int>("spacing", "indented"), 6);
  CHECK_EQ(reader.getValue<int>("indented_section", "key"), 8);

  // getVector follows file order, not map key order.
  std::vector<int> ordered;
  reader.getVector<int>("vector_order", ordered);
  CHECK_EQ(ordered.size(), std::size_t(2));
  if (ordered.size() == 2) {
    CHECK_EQ(ordered[0], 2);
    CHECK_EQ(ordered[1], 1);
  }

  // Alias lookup: first section/name that exists wins.
  CHECK(reader.hasAny({"missing", "legacy"}, {"new_key", "old_key"}));
  CHECK(!reader.hasAny({"missing"}, {"new_key"}));
  CHECK_EQ(reader.getValueAny<int>({"missing", "legacy"}, {"new_key", "old_key"}), 7);
  CHECK_EQ(reader.getValueOrAny<int>({"missing"}, {"new_key"}, 9), 9);

  // Section and key names are case-insensitive; values are not.
  CHECK(reader.hasSection("MiXeDcAsE"));
  CHECK_EQ(reader.getValue<int>("mixedcase", "keyname"), 12);
  CHECK_EQ(reader.getValue<int>("MIXEDCASE", "KEYNAME"), 12);

  // CRLF line endings must not leak a '\r' into a value or a section name.
  {
    std::ofstream crlf("crlf.ini", std::ios::binary);
    crlf << "[crlf]\r\nkey = 11\r\n; comment\r\n";
  }
  iniReader crlf_reader("crlf.ini");
  CHECK_EQ(crlf_reader.getValue<int>("crlf", "key"), 11);
  std::filesystem::remove("crlf.ini");

  // ------------------------------- DirCreator ------------------------------
  // Make the section deterministic: a previous run without `make clean` may
  // have left these directories behind, which would make the error-path check
  // below (which needs ./test to be absent) fail spuriously.
  for (const char* d : {"./test", "./test0", "./test1", "./test2"}) {
    std::filesystem::remove_all(d);
  }

  // parent ./test does not exist yet -> must fail and create nothing
  DirCreator::Create_Dir("./test/error");
  CHECK(!std::filesystem::exists("./test/error"));

  // multiple sibling directories in one call
  DirCreator::Create_Dir("./test0/", "./test1/", "./test2/");
  CHECK(std::filesystem::exists("./test0/"));
  CHECK(std::filesystem::exists("./test1/"));
  CHECK(std::filesystem::exists("./test2/"));

  // nested directories, created in the given order
  DirCreator::Create_Dir("./test/", "./test/sub/", "./test/sub/sub0/", "./test/sub1/");
  CHECK(std::filesystem::exists("./test/"));
  CHECK(std::filesystem::exists("./test/sub/"));
  CHECK(std::filesystem::exists("./test/sub/sub0/"));
  CHECK(std::filesystem::exists("./test/sub1/"));

  return flbtest::summary("io/util");
}
