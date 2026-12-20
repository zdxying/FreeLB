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

// rank_log.h

#pragma once

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <ostream>
#include <streambuf>
#include <string>
#include <utility>

#ifdef MPI_ENABLED
#include <mpi.h>
#endif

namespace flblog {

// Output stream that prefixes every line and writes it in one call.  Each line
// is buffered until '\n', so lines cannot interleave inside one line.
class RankStream : public std::ostream {
  class LineBuf : public std::streambuf {
   public:
    LineBuf(std::ostream& sink, std::string prefix)
        : _sink(sink), _prefix(std::move(prefix)) {}
    ~LineBuf() override { flushLine(); }

   protected:
    int overflow(int ch) override {
      if (ch == traits_type::eof()) {
        flushLine();
        return traits_type::not_eof(ch);
      }
      const char c = static_cast<char>(ch);
      _line.push_back(c);
      if (c == '\n') flushLine();
      return ch;
    }
    std::streamsize xsputn(const char* s, std::streamsize n) override {
      for (std::streamsize i = 0; i < n; ++i) overflow(s[i]);
      return n;
    }
    int sync() override {
      flushLine();
      return 0;
    }

   private:
    void flushLine() {
      if (_line.empty()) return;
      _line.insert(0, _prefix);
      if (_line.back() != '\n') _line.push_back('\n');
      _sink.write(_line.data(), static_cast<std::streamsize>(_line.size()));
      _line.clear();
    }

    std::ostream& _sink;
    std::string _prefix;
    std::string _line;
  };

  static std::ostream& openSink(std::ofstream& file, const std::string& path,
                                std::ostream& fallback) {
    if (path.empty()) return fallback;
    file.open(path, std::ios::out | std::ios::trunc);
    if (!file) {
      fallback << "[flblog] cannot open " << path << ", using fallback\n";
      return fallback;
    }
    return file;
  }

 public:
  // An empty path sends the output to `fallback`.
  RankStream(const std::string& prefix, const std::string& path,
             std::ostream& fallback = std::cerr)
      : std::ostream(nullptr),
        _file(),
        _buf(openSink(_file, path, fallback), prefix) {
    rdbuf(&_buf);
  }
  RankStream(const RankStream&) = delete;
  RankStream& operator=(const RankStream&) = delete;

 private:
  std::ofstream _file;
  LineBuf _buf;
};

inline int rank() {
#ifdef MPI_ENABLED
  int r = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &r);
  return r;
#else
  return 0;
#endif
}

// Read once: the environment is treated as fixed for the run.
inline const char* logEnv() {
  static const char* const value = std::getenv("FLB_LOG");
  return value;
}

// FLB_LOG=<base> selects <base>_<rank>.log; default flblog_<rank>.log.
inline std::string logPath(int r) {
  const char* base = logEnv();
  return std::string(base != nullptr ? base : "flblog") + "_" +
         std::to_string(r) + ".log";
}

// Process-wide log: an MPI build writes flblog_<rank>.log (or FLB_LOG path);
// without MPI it writes to stderr unless FLB_LOG is set.  First use must be
// after MPI init (rank is cached) and on one thread.
inline std::ostream& stream() {
  static const int r = rank();
  static const std::string prefix =
    "[flblog][rank " + std::to_string(r) + "] ";
#ifdef MPI_ENABLED
  static RankStream sink(prefix, logPath(r), std::cerr);
#else
  static RankStream sink(
    prefix, logEnv() != nullptr ? logPath(r) : std::string(), std::cerr);
#endif
  return sink;
}

// Usage: flblog::log << "..." << std::endl;
class Log {
 public:
  template <typename T>
  Log& operator<<(const T& value) {
    stream() << value;
    return *this;
  }
  Log& operator<<(std::ostream& (*manip)(std::ostream&)) {
    stream() << manip;
    return *this;
  }
  Log& operator<<(std::ios_base& (*manip)(std::ios_base&)) {
    stream() << manip;
    return *this;
  }
};

inline Log log;

}  // namespace flblog
