/*
Read JSON text with simdjson's On-Demand API, which parses each value when it is
requested. Table appends the values of a table to typed columns in one pass, and
loads reads any other JSON as Python objects.
*/
#pragma once

#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "simdjson.h"

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace pandas_json {

namespace ondemand = simdjson::ondemand;

// Values nested deeper are an error; reading them is recursive.
constexpr int MAX_DEPTH = 1024;

inline char first_char(std::string_view text) {
  return text.empty() ? '\0' : text[0];
}

template <typename Value> void read_null(Value &v) {
  if (!v.is_null().value()) {
    throw simdjson::simdjson_error(simdjson::N_ATOM_ERROR);
  }
}

// ----------------------------------------------------------------------
// Python objects

struct DecRef {
  void operator()(PyObject *obj) const { Py_DECREF(obj); }
};
// An owned reference
using Ref = std::unique_ptr<PyObject, DecRef>;

// Thrown when a Python exception is set, which Cython keeps.
struct PythonError {};

inline Ref check(PyObject *obj) {
  if (obj == nullptr) {
    throw PythonError();
  }
  return Ref(obj);
}

inline Ref to_str(std::string_view s) {
  return check(PyUnicode_DecodeUTF8(s.data(), s.size(), nullptr));
}

// A token that simdjson does not read as a number, for the given error: NaN,
// Infinity, -Infinity, or an integer of more than 64 bits.
inline Ref read_special_number(ondemand::value &v, simdjson::error_code error) {
  std::string text(std::string_view(v.raw_json_token()));
  text.erase(text.find_last_not_of(" \n\r\t") + 1);
  // Move past the token, which a failed get_number does not.
  (void)v.raw_json().value();
  if (text == "NaN" || text == "Infinity" || text == "-Infinity") {
    return check(PyFloat_FromDouble(strtod(text.c_str(), nullptr)));
  }
  // simdjson also gives this error for tokens that are not valid numbers, and
  // Python would accept one with underscores.
  const size_t start = text[0] == '-';
  if (error == simdjson::BIGINT_ERROR &&
      text.find_first_not_of("0123456789", start) == std::string::npos) {
    return check(PyLong_FromString(text.c_str(), nullptr, 10));
  }
  throw simdjson::simdjson_error(error);
}

inline Ref to_python(ondemand::value &v, int depth) {
  if (depth > MAX_DEPTH) {
    PyErr_SetString(PyExc_ValueError, "Reached object decoding depth limit");
    throw PythonError();
  }
  switch (first_char(v.raw_json_token())) {
  case '"':
    return to_str(v.get_string());
  case 't':
  case 'f':
    return check(PyBool_FromLong(v.get_bool().value()));
  case 'n':
    read_null(v);
    return check(Py_NewRef(Py_None));
  case '[': {
    Ref out = check(PyList_New(0));
    for (ondemand::value item : v.get_array()) {
      const Ref obj = to_python(item, depth + 1);
      if (PyList_Append(out.get(), obj.get())) {
        throw PythonError();
      }
    }
    return out;
  }
  case '{': {
    Ref out = check(PyDict_New());
    for (ondemand::field field : v.get_object()) {
      const Ref key = to_str(field.unescaped_key());
      ondemand::value item = field.value();
      const Ref obj = to_python(item, depth + 1);
      if (PyDict_SetItem(out.get(), key.get(), obj.get())) {
        throw PythonError();
      }
    }
    return out;
  }
  }
  ondemand::number number;
  if (const auto error = v.get_number().get(number)) {
    return read_special_number(v, error);
  }
  if (number.is_int64()) {
    return check(PyLong_FromLongLong(number.get_int64()));
  }
  if (number.is_uint64()) {
    return check(PyLong_FromUnsignedLongLong(number.get_uint64()));
  }
  return check(PyFloat_FromDouble(number.get_double()));
}

// Returns a new reference to the array or object in the text.
inline PyObject *loads(const char *data, size_t size) {
  const simdjson::padded_string text(data, size);
  ondemand::parser parser;
  ondemand::document doc = parser.iterate(text);
  ondemand::value value = doc.get_value();
  Ref out = to_python(value, 1);
  if (!doc.at_end()) {
    throw simdjson::simdjson_error(simdjson::TRAILING_CONTENT);
  }
  return out.release();
}

// ----------------------------------------------------------------------
// Tables

// The type of a value; a set of them is the bitwise or.
enum Tag : uint8_t {
  TAG_NULL = 1,   // null in the JSON
  TAG_ABSENT = 2, // NaN, or the row does not have the key
  TAG_BOOL = 4,
  TAG_INT64 = 8,
  TAG_UINT64 = 16, // larger than an int64
  TAG_DOUBLE = 32,
  TAG_STRING = 64,
  TAG_OBJECT = 128, // an array, an object, or an integer of more than 64 bits
};

// Every value is stored together with its type, and the dtype of a column is
// only chosen when all of its values are known. The functions called for every
// value are inlined. Passing the small objects of simdjson to a function in
// memory takes longer than parsing a number.
struct Column {
  // The bits of the value. For a string, a null, and an absent value the end of
  // the last string in chars.
  std::vector<int64_t> data;
  std::vector<uint8_t> tags;
  std::string chars;
  // A list of the TAG_OBJECT values, null if there are none
  Ref objects;
  uint8_t seen = 0;

  size_t size() const { return tags.size(); }

  simdjson_inline void append(ondemand::value v) {
    switch (first_char(v.raw_json_token())) {
    case '"':
      append_string(v.get_string());
      return;
    case 'n':
      read_null(v);
      push(TAG_NULL, chars.size());
      return;
    case 't':
    case 'f':
      push(TAG_BOOL, v.get_bool().value());
      return;
    case '[':
    case '{':
      // the table and its rows are the levels above
      append_object(to_python(v, 3));
      return;
    }
    ondemand::number number;
    const auto error = v.get_number().get(number);
    if (simdjson_unlikely(error)) {
      const Ref obj = read_special_number(v, error);
      if (PyFloat_Check(obj.get())) {
        append_double(PyFloat_AS_DOUBLE(obj.get()));
      } else {
        append_object(obj);
      }
    } else if (number.is_int64()) {
      push(TAG_INT64, number.get_int64());
    } else if (number.is_uint64()) {
      push(TAG_UINT64, static_cast<int64_t>(number.get_uint64()));
    } else {
      append_double(number.get_double());
    }
  }

  void append_string(std::string_view s) {
    chars.append(s);
    push(TAG_STRING, chars.size());
  }

  // Add absent values up to a size of n.
  void pad(size_t n) {
    while (size() < n) {
      push(TAG_ABSENT, chars.size());
    }
  }

  // Write numbers as doubles, and null and absent values as NaN.
  void to_doubles(double *out) const {
    for (size_t i = 0; i < size(); i++) {
      if (tags[i] == TAG_INT64) {
        out[i] = static_cast<double>(data[i]);
      } else if (tags[i] == TAG_UINT64) {
        out[i] = static_cast<double>(static_cast<uint64_t>(data[i]));
      } else if (tags[i] == TAG_DOUBLE) {
        memcpy(&out[i], &data[i], sizeof(double));
      } else {
        out[i] = std::numeric_limits<double>::quiet_NaN();
      }
    }
  }

private:
  simdjson_inline void push(Tag tag, int64_t bits) {
    data.push_back(bits);
    tags.push_back(tag);
    seen |= tag;
  }

  simdjson_inline void append_double(double value) {
    if (simdjson_unlikely(value != value)) {
      push(TAG_ABSENT, chars.size());
      return;
    }
    int64_t bits;
    memcpy(&bits, &value, sizeof(bits));
    push(TAG_DOUBLE, bits);
  }

  void append_object(const Ref &obj) {
    if (!objects) {
      objects = check(PyList_New(0));
    }
    if (PyList_Append(objects.get(), obj.get())) {
      throw PythonError();
    }
    push(TAG_OBJECT, 0);
  }
};

class Table {
public:
  std::vector<Column> columns;
  // The names of the columns as written in the JSON, empty if they have none
  std::vector<std::string> names;
  size_t nrows = 0;
  // The labels of the rows, if the JSON has any
  Column labels;
  bool has_labels = false;
  // The value of "columns", "name", or "schema", null if there is none
  Ref header;

  // Returns false for invalid JSON, and for JSON that is not a regular table.
  // Rows have to be all objects, without duplicate keys, or all arrays of the
  // same length. A row that is null has only absent values. Columns have to be
  // all arrays of the same length, or all objects with the same keys.
  //
  // A Series is read as the values of a single column.
  //
  // For text that is an array, more rows can be added by calling this again
  // with another array, unless it returned false.
  bool read(const char *data, size_t size, const std::string &orient,
            bool is_series) {
    try {
      const simdjson::padded_string text(data, size);
      ondemand::parser parser;
      ondemand::document doc = parser.iterate(text);
      if (orient == "split") {
        read_with_header(doc.get_object(), is_series ? "name" : "columns",
                         is_series);
      } else if (orient == "table") {
        read_with_header(doc.get_object(), "schema", false);
      } else if (is_series) {
        if (doc.type() == ondemand::json_type::array) {
          if (columns.empty()) {
            columns.emplace_back();
          }
          append_values(columns[0], doc.get_array());
          nrows = columns[0].size();
        } else {
          read_column(doc);
        }
      } else if (orient == "index") {
        has_labels = true;
        for (auto field : doc.get_object()) {
          labels.append_string(field.unescaped_key());
          append_row(field.value());
        }
      } else if (doc.type() == ondemand::json_type::array) {
        read_rows(doc.get_array());
      } else {
        for (auto field : doc.get_object()) {
          names.emplace_back(std::string_view(field.escaped_key()));
          ondemand::value column = field.value();
          read_column(column);
        }
      }
      return doc.at_end() && (!has_labels || labels.size() == nrows);
    } catch (const simdjson::simdjson_error &) {
      return false;
    }
  }

private:
  // The first character of the first row that is not null
  char row_type = '\0';
  // The position of each name in names
  std::unordered_map<std::string, size_t> positions;
  // The labels of the first column as written in the JSON. They are views of
  // the text, which only exists in read.
  std::vector<std::string_view> raw_labels;

  [[noreturn]] static void not_a_table() {
    throw simdjson::simdjson_error(simdjson::INCORRECT_TYPE);
  }

  // {header_key: value, "index": [label, ...], "data": [row, ...]}
  void read_with_header(ondemand::object object, std::string_view header_key,
                        bool is_series) {
    for (ondemand::field field : object) {
      const std::string_view key = field.escaped_key();
      ondemand::value value = field.value();
      if (key == header_key) {
        header = to_python(value, 2);
      } else if (key == "data" && columns.empty()) {
        if (is_series) {
          append_values(columns.emplace_back(), value.get_array());
          nrows = columns[0].size();
        } else {
          read_rows(value.get_array());
        }
      } else if (key == "index" && !has_labels) {
        has_labels = true;
        append_values(labels, value.get_array());
      } else {
        not_a_table();
      }
    }
  }

  void append_values(Column &out, ondemand::array values) {
    for (ondemand::value value : values) {
      out.append(value);
    }
  }

  // [value, ...] or {label: value, ...}
  template <typename Value> void read_column(Value &values) {
    const bool is_first = columns.empty();
    Column &out = columns.emplace_back();
    const bool is_array = values.type() == ondemand::json_type::array;
    if (!is_first && is_array == has_labels) {
      not_a_table();
    }
    if (is_array) {
      append_values(out, values.get_array());
    } else {
      has_labels = true;
      for (auto field : values.get_object()) {
        const std::string_view raw = field.escaped_key();
        const size_t i = out.size();
        if (is_first) {
          raw_labels.push_back(raw);
          labels.append_string(field.unescaped_key());
        } else if (i >= raw_labels.size() || raw != raw_labels[i]) {
          not_a_table();
        }
        out.append(field.value());
      }
    }
    if (is_first) {
      nrows = out.size();
    } else if (out.size() != nrows) {
      not_a_table();
    }
  }

  void read_rows(ondemand::array rows) {
    for (ondemand::value row : rows) {
      append_row(row);
    }
  }

  // {name: value, ...}, [value, ...], or null
  simdjson_inline void append_row(ondemand::value row) {
    const char type = first_char(row.raw_json_token());
    bool is_first = false;
    if (simdjson_unlikely(type != row_type)) {
      if (type == 'n') {
        read_null(row);
        nrows++;
        for (Column &column : columns) {
          column.pad(nrows);
        }
        return;
      }
      if (row_type != '\0') {
        not_a_table();
      }
      is_first = true;
      row_type = type;
    }
    if (type == '{') {
      append_named(row.get_object());
    } else {
      size_t j = 0;
      for (ondemand::value value : row.get_array()) {
        if (is_first) {
          columns.emplace_back().pad(nrows);
        } else if (j == columns.size()) {
          not_a_table();
        }
        columns[j++].append(value);
      }
      if (j < columns.size()) {
        not_a_table();
      }
    }
    nrows++;
  }

  // It has a function of its own to keep the iterators in registers, inlining
  // it is 10% slower.
  simdjson_never_inline void append_named(ondemand::object row) {
    size_t expected = 0, filled = 0;
    // Converting to ondemand::field would copy every field, which is slow.
    for (auto field : row) {
      const std::string_view raw = field.escaped_key();
      size_t j = expected;
      if (j >= columns.size() || raw != names[j]) {
        j = find(raw);
      }
      if (columns[j].size() > nrows) {
        // a duplicate key
        not_a_table();
      }
      columns[j].append(field.value());
      expected = j + 1;
      filled++;
    }
    if (filled < columns.size()) {
      for (Column &column : columns) {
        column.pad(nrows + 1);
      }
    }
  }

  simdjson_never_inline size_t find(std::string_view raw) {
    const auto [it, is_new] =
        positions.try_emplace(std::string(raw), columns.size());
    if (is_new) {
      columns.emplace_back().pad(nrows);
      names.emplace_back(raw);
    }
    return it->second;
  }
};

} // namespace pandas_json
