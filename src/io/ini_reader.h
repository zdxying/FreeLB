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

// ini_reader.h

#pragma once

#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// Read an INI file into easy-to-access name/value pairs.
//
//   [section]            ; comment
//   key = value          ; inline comment
//   ; full-line comment
//
// A comment starts at `;`, `#`, or `//` (the latter only at the start of a
// line or after whitespace, so a path such as ./output survives).  Section
// and key names are matched case-insensitively; values are not.  Names and
// values are trimmed of spaces, tabs and CR, so a CRLF file and an indented
// section header behave as expected.  A duplicate key, a malformed line, or a
// value that cannot be converted to the requested type is a hard error naming
// file:line -- a typo must not turn into an uninitialized number.  Values are
// kept in file order; getVector() returns them in that order, not in map key
// order.

class iniReader {
 private:
  struct Entry {
    std::string value;
    int line;
    std::string name;  // original spelling, for diagnostics
  };
  struct Section {
    std::string header;  // original spelling of the first [section] line
    std::map<std::string, Entry> values;  // keyed by the normalised name
    std::vector<std::string> order;       // normalised keys in file order
  };

  std::string _filename;
  std::map<std::string, Section> iniContent;  // keyed by the normalised name
  // Keys actually read, so reportUnused() can point at a typo that would
  // otherwise take a default.  has()/hasAny() probe without consuming.
  mutable std::set<std::pair<std::string, std::string>> _consumed;

  // Section and key names are case-insensitive; values are not.  Normalising
  // once at parse time and once per lookup means an alias list only has to
  // carry semantic aliases (CharU for U_Max), not spelling variants.
  static std::string normalize(const std::string& str) {
    std::string out = str;
    for (char& c : out)
      c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return out;
  }

  void markConsumed(const std::string& section, const std::string& name) const {
    _consumed.emplace(normalize(section), normalize(name));
  }

  static std::string trim(const std::string& str) {
    const char* ws = " \t\r\n\f\v";
    std::size_t first = str.find_first_not_of(ws);
    if (std::string::npos == first) return std::string();
    std::size_t last = str.find_last_not_of(ws);
    return str.substr(first, last - first + 1);
  }

  static bool isCommentLine(const std::string& line) {
    return line.compare(0, 1, ";") == 0 || line.compare(0, 1, "#") == 0 ||
           line.compare(0, 2, "//") == 0;
  }

  static std::string stripInlineComment(const std::string& line) {
    std::size_t cut = std::string::npos;
    for (char c : std::string(";#")) {
      std::size_t p = line.find(c);
      if (p != std::string::npos && p < cut) cut = p;
    }
    // `//` is a comment only at the start of a line or after whitespace;
    // otherwise it would eat a path or a URL.
    std::size_t p = line.find("//");
    while (p != std::string::npos) {
      const bool precededBySpace =
        p == 0 || std::isspace(static_cast<unsigned char>(line[p - 1]));
      if (precededBySpace) {
        if (p < cut) cut = p;
        break;
      }
      p = line.find("//", p + 2);
    }
    return cut == std::string::npos ? line : line.substr(0, cut);
  }

  [[noreturn]] void fail(int line, const std::string& what) const {
    std::cerr << "[iniReader] " << _filename;
    if (line > 0) std::cerr << ":" << line;
    std::cerr << ": " << what << std::endl;
    std::exit(1);
  }

  const Entry* find(const std::string& section, const std::string& name) const {
    auto sec = iniContent.find(normalize(section));
    if (sec == iniContent.end()) return nullptr;
    auto it = sec->second.values.find(normalize(name));
    return it == sec->second.values.end() ? nullptr : &it->second;
  }

  // The spelling the file used for a section, for diagnostics.  Falls back to
  // the requested spelling when the section is absent.
  std::string headerOf(const std::string& section) const {
    auto it = iniContent.find(normalize(section));
    return it == iniContent.end() ? section : it->second.header;
  }

  template <typename T>
  T convert(const std::string& text, int line, const std::string& section,
            const std::string& name) const {
    if constexpr (std::is_same<T, std::string>::value) {
      return text;
    } else {
      std::istringstream is(text);
      T val{};
      is >> val;
      if (!is) {
        fail(line, "[" + section + "] " + name + ": cannot parse '" + text +
                     "' as " + typeName<T>());
      }
      is >> std::ws;
      if (!is.eof()) {
        fail(line, "[" + section + "] " + name + ": trailing characters in '" +
                     text + "'");
      }
      return val;
    }
  }

  template <typename T>
  static const char* typeName() {
    if constexpr (std::is_same<T, int>::value) return "int";
    if constexpr (std::is_same<T, long>::value) return "long";
    if constexpr (std::is_same<T, float>::value) return "float";
    if constexpr (std::is_same<T, double>::value) return "double";
    if constexpr (std::is_same<T, bool>::value) return "bool";
    return "value";
  }

 public:
  explicit iniReader(const std::string& filename) : _filename(filename) {
    std::ifstream file(filename);
    if (!file) fail(0, "can't open file");

    std::string line, section;
    int lineNo = 0;
    bool firstLine = true;
    while (std::getline(file, line)) {
      ++lineNo;
      if (firstLine) {
        firstLine = false;
        // strip a UTF-8 BOM so the first section header still parses
        if (line.size() >= 3 && static_cast<unsigned char>(line[0]) == 0xEF &&
            static_cast<unsigned char>(line[1]) == 0xBB &&
            static_cast<unsigned char>(line[2]) == 0xBF) {
          line.erase(0, 3);
        }
      }

      std::string stripped = trim(line);
      if (stripped.empty() || isCommentLine(stripped)) continue;

      if (stripped[0] == '[') {
        std::size_t close = stripped.find(']');
        if (close == std::string::npos)
          fail(lineNo, "unterminated section header '" + stripped + "'");
        section = trim(stripped.substr(1, close - 1));
        if (section.empty()) fail(lineNo, "empty section name");
        continue;
      }

      // an inline comment owns the rest of the line
      std::string body = trim(stripInlineComment(stripped));
      if (body.empty()) continue;

      std::size_t eq = body.find('=');
      if (eq == std::string::npos)
        fail(lineNo, "expected 'key = value', got '" + body + "'");

      std::string key = trim(body.substr(0, eq));
      std::string value = trim(body.substr(eq + 1));
      if (key.empty()) fail(lineNo, "empty key");
      if (section.empty()) fail(lineNo, "key '" + key + "' outside any [section]");

      Section& sec = iniContent[normalize(section)];
      if (sec.header.empty()) sec.header = section;
      std::string norm_key = normalize(key);
      auto existing = sec.values.find(norm_key);
      if (existing != sec.values.end()) {
        fail(lineNo, "duplicate key '" + key + "' in [" + sec.header +
                       "] (first defined at line " +
                       std::to_string(existing->second.line) + ")");
      }
      sec.values.emplace(norm_key, Entry{value, lineNo, key});
      sec.order.push_back(norm_key);
    }
  }

  // check whether a section exists
  bool hasSection(const std::string& section) const {
    return iniContent.find(normalize(section)) != iniContent.end();
  }
  // check whether a key exists in a section
  bool has(const std::string& section, const std::string& name) const {
    return find(section, name) != nullptr;
  }

  // get value from section and key, with a default when the key is absent.
  // Preferred over getValue() for optional keys: getValue() exits on a missing
  // key, which would break every pre-existing .ini the moment a new key is
  // introduced.
  template <typename T>
  T getValueOr(const std::string& section, const std::string& name,
               const T& defaultval) const {
    const Entry* entry = find(section, name);
    if (!entry) return defaultval;
    markConsumed(section, name);
    return convert<T>(entry->value, entry->line, headerOf(section), entry->name);
  }

  // get value from section and key
  template <typename T>
  T getValue(const std::string& section, const std::string& name) const {
    if (!hasSection(section))
      fail(0, "section [" + section + "] not found");
    const Entry* entry = find(section, name);
    if (!entry) fail(0, "key \"" + name + "\" not found in [" + section + "]");
    markConsumed(section, name);
    return convert<T>(entry->value, entry->line, headerOf(section), entry->name);
  }

  // True if any of `sections` (in order) contains any of `names` (in order).
  bool hasAny(const std::vector<std::string>& sections,
              const std::vector<std::string>& names) const {
    for (const auto& section : sections)
      for (const auto& name : names)
        if (has(section, name)) return true;
    return false;
  }

  // Read the first (section, name) pair that exists, scanning sections first
  // and names second.  Missing is a hard error.
  template <typename T>
  T getValueAny(const std::vector<std::string>& sections,
                const std::vector<std::string>& names) const {
    for (const auto& section : sections)
      for (const auto& name : names) {
        const Entry* entry = find(section, name);
        if (entry) {
          markConsumed(section, name);
          return convert<T>(entry->value, entry->line, headerOf(section),
                            entry->name);
        }
      }
    std::string wanted;
    for (const auto& section : sections) {
      for (const auto& name : names) {
        if (!wanted.empty()) wanted += ", ";
        wanted += "[" + section + "] " + name;
      }
    }
    fail(0, "none of " + wanted + " found");
  }

  // As getValueAny(), returning `defaultval` when nothing matches.
  template <typename T>
  T getValueOrAny(const std::vector<std::string>& sections,
                  const std::vector<std::string>& names,
                  const T& defaultval) const {
    if (!hasAny(sections, names)) return defaultval;
    return getValueAny<T>(sections, names);
  }

  // get all values from a section, in file order
  template <typename T>
  void getVector(const std::string& section, std::vector<T>& vec) const {
    auto sec = iniContent.find(normalize(section));
    if (sec == iniContent.end()) return;
    for (const auto& key : sec->second.order) {
      const Entry& entry = sec->second.values.at(key);
      markConsumed(section, key);
      vec.push_back(
        convert<T>(entry.value, entry.line, sec->second.header, entry.name));
    }
  }

  // Read a comma-separated list, e.g. `U = 0.1, 0, 0`, as one key.  The
  // canonical spelling for the velocity vectors; the indexed keys
  // (U_Ini0..2) remain valid aliases.
  template <typename T>
  std::vector<T> getValueList(const std::string& section,
                              const std::string& name) const {
    const Entry* entry = find(section, name);
    if (!entry) fail(0, "key \"" + name + "\" not found in [" + section + "]");
    markConsumed(section, name);
    const std::string header = headerOf(section);

    std::vector<T> out;
    std::size_t start = 0;
    while (true) {
      std::size_t comma = entry->value.find(',', start);
      std::string token = trim(entry->value.substr(
        start, comma == std::string::npos ? std::string::npos : comma - start));
      if (token.empty())
        fail(entry->line, "[" + header + "] " + entry->name +
                            ": empty list element in '" + entry->value + "'");
      out.push_back(convert<T>(token, entry->line, header, entry->name));
      if (comma == std::string::npos) break;
      start = comma + 1;
    }
    return out;
  }

  // Read the first (section, name) that exists as a comma-separated list.
  // Returns false when none exists; `out` is then unchanged.
  template <typename T>
  bool getListAny(const std::vector<std::string>& sections,
                  const std::vector<std::string>& names,
                  std::vector<T>& out) const {
    for (const auto& section : sections)
      for (const auto& name : names) {
        if (!find(section, name)) continue;
        out = getValueList<T>(section, name);
        return true;
      }
    return false;
  }

  // Print every key that no getter read: section by section, each section's
  // keys in file order.  This is the only way to catch a mistyped optional
  // key: getValueOr() alone would take the default silently.  Returns the
  // number of unused keys.
  std::size_t reportUnused(std::ostream& os = std::cerr) const {
    std::size_t count = 0;
    for (const auto& sec : iniContent) {
      for (const auto& key : sec.second.order) {
        if (_consumed.count({sec.first, key}) != 0) continue;
        const Entry& entry = sec.second.values.at(key);
        os << "[iniReader] " << _filename << ":" << entry.line << ": unused key ["
           << sec.second.header << "] " << entry.name << "\n";
        ++count;
      }
    }
    return count;
  }
};
