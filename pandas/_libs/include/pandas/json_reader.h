/*
Read JSON text with simdjson's On-Demand API, which parses each value when it is
requested. The values of a table are appended to typed columns in one pass,
without creating a Python object per value.
*/
#pragma once

#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "simdjson.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pandas_json {

namespace ondemand = simdjson::ondemand;

// Values nested deeper are an error; reading them is recursive.
constexpr int MAX_DEPTH = 1024;

// Thrown for JSON that cannot be read into typed columns.
struct Unsupported {};
// Thrown for text that is not a JSON value.
struct InvalidValue {
  const char *location;
};
// Thrown when a Python exception is set.
struct PythonError {};

inline PyObject *check(PyObject *obj) {
  if (obj == nullptr) {
    throw PythonError();
  }
  return obj;
}

inline PyObject *to_str(std::string_view s) {
  return check(PyUnicode_DecodeUTF8(s.data(), s.size(), nullptr));
}

// ----------------------------------------------------------------------
// Scalars

struct Number {
  enum Type { INT64, UINT64, DOUBLE, BIG_INTEGER } type;
  union {
    int64_t i;
    uint64_t u;
    double d;
  };
  std::string_view text;
};

// Whether text is a number according to the JSON grammar.
inline bool is_number(std::string_view text, bool *is_integer) {
  size_t i = 0;
  auto skip_digits = [&] {
    const size_t start = i;
    while (i < text.size() && text[i] >= '0' && text[i] <= '9') {
      i++;
    }
    return i > start;
  };
  if (i < text.size() && text[i] == '-') {
    i++;
  }
  const size_t start = i;
  if (!skip_digits() || (text[start] == '0' && i > start + 1)) {
    return false;
  }
  *is_integer = i == text.size();
  if (i < text.size() && text[i] == '.') {
    i++;
    if (!skip_digits()) {
      return false;
    }
  }
  if (i < text.size() && (text[i] == 'e' || text[i] == 'E')) {
    i++;
    if (i < text.size() && (text[i] == '+' || text[i] == '-')) {
      i++;
    }
    if (!skip_digits()) {
      return false;
    }
  }
  return i == text.size();
}

// The text of a scalar, without whitespace after it.
template <typename Value> std::string_view token(Value &v) {
  std::string_view text = v.raw_json_token();
  while (!text.empty() && (text.back() == ' ' || text.back() == '\n' ||
                           text.back() == '\r' || text.back() == '\t')) {
    text.remove_suffix(1);
  }
  return text;
}

// NaN, Infinity, -Infinity or a number that simdjson has no type for
inline Number read_special_number(std::string_view text) {
  constexpr double inf = std::numeric_limits<double>::infinity();
  Number out;
  bool is_integer = false;
  out.type = Number::DOUBLE;
  if (text == "NaN") {
    out.d = std::numeric_limits<double>::quiet_NaN();
  } else if (text == "Infinity") {
    out.d = inf;
  } else if (text == "-Infinity") {
    out.d = -inf;
  } else if (!is_number(text, &is_integer)) {
    throw InvalidValue{text.data()};
  } else if (is_integer) {
    out.type = Number::BIG_INTEGER;
    out.text = text;
  } else {
    // simdjson only rejects a valid number if it is too large for a double
    out.d = text[0] == '-' ? -inf : inf;
  }
  return out;
}

template <typename Value> simdjson_inline Number read_number(Value &v) {
  Number out;
  ondemand::number number;
  const auto error = v.get_number().get(number);
  if (simdjson_unlikely(error)) {
    out = read_special_number(token(v));
    // Move past the token, which a failed get_number does not.
    (void)v.raw_json().value();
  } else if (number.is_int64()) {
    out.type = Number::INT64;
    out.i = number.get_int64();
  } else if (number.is_uint64()) {
    out.type = Number::UINT64;
    out.u = number.get_uint64();
  } else {
    out.type = Number::DOUBLE;
    out.d = number.get_double();
  }
  return out;
}

inline PyObject *to_python(const Number &number) {
  switch (number.type) {
  case Number::INT64:
    return check(PyLong_FromLongLong(number.i));
  case Number::UINT64:
    return check(PyLong_FromUnsignedLongLong(number.u));
  case Number::DOUBLE:
    return check(PyFloat_FromDouble(number.d));
  default:
    return check(
        PyLong_FromString(std::string(number.text).c_str(), nullptr, 10));
  }
}

template <typename Value> simdjson_inline bool read_bool(Value &v) {
  const std::string_view text = v.raw_json_token();
  bool value = false;
  if (simdjson_unlikely(v.get_bool().get(value))) {
    throw InvalidValue{text.data()};
  }
  return value;
}

template <typename Value> void read_null(Value &v) {
  const std::string_view text = v.raw_json_token();
  bool is_null = false;
  if (v.is_null().get(is_null) || !is_null) {
    throw InvalidValue{text.data()};
  }
}

// ----------------------------------------------------------------------
// Python objects

// Value is an ondemand::value, or an ondemand::document for the outermost one.
template <typename Value> PyObject *to_python(Value &v, int depth) {
  const std::string_view text = v.raw_json_token();
  switch (text.empty() ? '\0' : text[0]) {
  case '"':
    return to_str(v.get_string());
  case 't':
  case 'f':
    return PyBool_FromLong(read_bool(v));
  case 'n':
    read_null(v);
    Py_RETURN_NONE;
  case '[': {
    if (depth >= MAX_DEPTH) {
      PyErr_SetString(PyExc_ValueError, "Reached object decoding depth limit");
      throw PythonError();
    }
    PyObject *out = check(PyList_New(0));
    try {
      for (ondemand::value item : v.get_array()) {
        PyObject *obj = to_python(item, depth + 1);
        const int error = PyList_Append(out, obj);
        Py_DECREF(obj);
        if (error) {
          throw PythonError();
        }
      }
    } catch (...) {
      Py_DECREF(out);
      throw;
    }
    return out;
  }
  case '{': {
    if (depth >= MAX_DEPTH) {
      PyErr_SetString(PyExc_ValueError, "Reached object decoding depth limit");
      throw PythonError();
    }
    PyObject *out = check(PyDict_New());
    try {
      for (ondemand::field field : v.get_object()) {
        PyObject *key = to_str(field.unescaped_key());
        PyObject *obj = nullptr;
        try {
          ondemand::value item = field.value();
          obj = to_python(item, depth + 1);
        } catch (...) {
          Py_DECREF(key);
          throw;
        }
        const int error = PyDict_SetItem(out, key, obj);
        Py_DECREF(key);
        Py_DECREF(obj);
        if (error) {
          throw PythonError();
        }
      }
    } catch (...) {
      Py_DECREF(out);
      throw;
    }
    return out;
  }
  default:
    return to_python(read_number(v));
  }
}

// ----------------------------------------------------------------------
// Typed columns
//
// The functions called for every value are inlined. Passing the small objects
// of simdjson to a function in memory takes longer than parsing a number.

// A growing array in memory from malloc, which NumPy can take over.
template <typename T> class Buffer {
public:
  Buffer() = default;
  Buffer(Buffer &&other) noexcept
      : values(std::exchange(other.values, nullptr)),
        count(std::exchange(other.count, 0)),
        capacity(std::exchange(other.capacity, 0)) {}
  Buffer(const Buffer &) = delete;
  ~Buffer() { free(values); }

  T *data() const { return values; }
  size_t size() const { return count; }
  T &operator[](size_t i) const { return values[i]; }

  void push_back(T value) {
    reserve(1);
    values[count++] = value;
  }

  void append(std::string_view s) {
    if (s.empty()) {
      return;
    }
    reserve(s.size());
    memcpy(values + count, s.data(), s.size());
    count += s.size();
  }

  void clear() {
    free(values);
    values = nullptr;
    count = capacity = 0;
  }

  // Give up the memory, which the caller has to free.
  T *release() {
    T *out = values;
    if (void *shrunk =
            realloc(values, std::max<size_t>(count, 1) * sizeof(T))) {
      out = static_cast<T *>(shrunk);
    } else if (out == nullptr) {
      throw std::bad_alloc();
    }
    values = nullptr;
    count = capacity = 0;
    return out;
  }

private:
  T *values = nullptr;
  size_t count = 0;
  size_t capacity = 0;

  void reserve(size_t extra) {
    if (extra <= capacity - count) {
      return;
    }
    const size_t new_capacity =
        std::max<size_t>({2 * capacity, count + extra, 64});
    void *grown = realloc(values, new_capacity * sizeof(T));
    if (grown == nullptr) {
      throw std::bad_alloc();
    }
    values = static_cast<T *>(grown);
    capacity = new_capacity;
  }
};

enum Kind : int {
  KIND_EMPTY, // no value that is not missing
  KIND_BOOL,
  KIND_INT64,
  KIND_UINT64,
  KIND_DOUBLE,
  KIND_STRING,
  KIND_OBJECT,
};

enum State : uint8_t {
  VALID,
  IS_NULL, // null in the JSON
  ABSENT,  // the row does not have the key
};

class Column {
public:
  Kind kind = KIND_EMPTY;
  // One entry per row. For KIND_DOUBLE, the bytes of the double, NaN if
  // missing. For KIND_STRING, the end of the string in chars.
  Buffer<int64_t> data;
  Buffer<char> chars;
  // Entries are created with the first missing value.
  std::vector<uint8_t> states;

  Column() = default;
  Column(Column &&other) noexcept = default;
  Column(const Column &) = delete;
  ~Column() {
    for (PyObject *obj : objects) {
      Py_DECREF(obj);
    }
  }

  Py_ssize_t size() const {
    return kind == KIND_OBJECT ? objects.size() : data.size();
  }
  bool has_missing() const { return !states.empty(); }
  bool has_absent() const {
    return std::find(states.begin(), states.end(), ABSENT) != states.end();
  }
  bool is_valid(Py_ssize_t i) const {
    return states.empty() || states[i] == VALID;
  }

  void append_missing(State state) {
    if (kind == KIND_OBJECT) {
      objects.push_back(missing_object(state));
      return;
    }
    if (kind == KIND_UINT64) {
      throw Unsupported();
    }
    states.resize(data.size(), VALID);
    states.push_back(state);
    if (kind == KIND_DOUBLE) {
      data.push_back(to_bits(std::numeric_limits<double>::quiet_NaN()));
    } else {
      data.push_back(kind == KIND_STRING ? chars.size() : 0);
    }
  }

  simdjson_inline void append(ondemand::value v) {
    const std::string_view text = v.raw_json_token();
    const char c = text.empty() ? '\0' : text[0];
    if (c == 'n') {
      read_null(v);
      append_missing(IS_NULL);
      return;
    }
    if (kind == KIND_OBJECT) {
      append_object(v);
      return;
    }
    switch (c) {
    case '"':
      if (!start(KIND_STRING)) {
        append_object(v);
        return;
      }
      chars.append(v.get_string());
      push(chars.size());
      return;
    case 't':
    case 'f':
      if (!start(KIND_BOOL)) {
        append_object(v);
        return;
      }
      push(read_bool(v));
      return;
    case '[':
    case '{':
      append_object(v);
      return;
    default:
      if (kind == KIND_BOOL || kind == KIND_STRING) {
        append_object(v);
        return;
      }
      const Number number = read_number(v);
      if (kind == KIND_INT64 && number.type == Number::INT64) {
        negative |= number.i < 0;
        push(number.i);
      } else if (kind == KIND_DOUBLE && number.type == Number::DOUBLE) {
        push(to_bits(number.d));
      } else {
        append_number(number);
      }
    }
  }

  // A new reference to the value of a row as a Python object
  PyObject *object_at(Py_ssize_t i) const {
    if (kind == KIND_OBJECT) {
      return Py_NewRef(objects[i]);
    }
    if (!is_valid(i)) {
      return missing_object(static_cast<State>(states[i]));
    }
    switch (kind) {
    case KIND_BOOL:
      return PyBool_FromLong(data[i]);
    case KIND_STRING: {
      const int64_t begin = i ? data[i - 1] : 0;
      return to_str(
          {chars.data() + begin, static_cast<size_t>(data[i] - begin)});
    }
    case KIND_DOUBLE: {
      double value;
      memcpy(&value, &data[i], sizeof(value));
      return check(PyFloat_FromDouble(value));
    }
    case KIND_UINT64:
      return check(PyLong_FromUnsignedLongLong(data[i]));
    default:
      return check(PyLong_FromLongLong(data[i]));
    }
  }

  // Turn the integers in data into doubles, and missing values into NaN.
  void convert_to_double() {
    for (size_t i = 0; i < data.size(); i++) {
      data[i] = to_bits(is_valid(i) ? static_cast<double>(data[i])
                                    : std::numeric_limits<double>::quiet_NaN());
    }
    kind = KIND_DOUBLE;
  }

private:
  std::vector<PyObject *> objects;
  // Whether integers were converted to KIND_DOUBLE or are negative
  bool converted = false;
  bool negative = false;

  static int64_t to_bits(double value) {
    int64_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return bits;
  }

  static PyObject *missing_object(State state) {
    if (state == IS_NULL) {
      Py_RETURN_NONE;
    }
    return check(PyFloat_FromDouble(std::numeric_limits<double>::quiet_NaN()));
  }

  // Set the kind if there is none. Returns whether it is new_kind.
  bool start(Kind new_kind) {
    if (kind == KIND_EMPTY) {
      kind = new_kind;
    }
    return kind == new_kind;
  }

  simdjson_inline void push(int64_t value) {
    data.push_back(value);
    if (has_missing()) {
      states.push_back(VALID);
    }
  }

  simdjson_never_inline void append_object(ondemand::value v) {
    if (kind != KIND_OBJECT) {
      if (converted || kind == KIND_UINT64) {
        // which values were integers is not known, or pandas infers the dtype
        throw Unsupported();
      }
      std::vector<PyObject *> converted_objects;
      converted_objects.reserve(data.size() + 1);
      for (size_t i = 0; i < data.size(); i++) {
        converted_objects.push_back(object_at(i));
      }
      objects = std::move(converted_objects);
      kind = KIND_OBJECT;
      data.clear();
      chars.clear();
      states.clear();
    }
    objects.reserve(objects.size() + 1);
    objects.push_back(to_python(v, 2));
  }

  void append_number(const Number number) {
    switch (number.type) {
    case Number::BIG_INTEGER:
      throw Unsupported();
    case Number::INT64:
      if (kind == KIND_DOUBLE) {
        converted = true;
        push(to_bits(static_cast<double>(number.i)));
        return;
      }
      negative |= number.i < 0;
      if (kind == KIND_UINT64 && negative) {
        throw Unsupported();
      }
      if (kind == KIND_EMPTY) {
        kind = KIND_INT64;
      }
      push(number.i);
      return;
    case Number::UINT64:
      if (kind == KIND_DOUBLE || negative || has_missing()) {
        throw Unsupported();
      }
      kind = KIND_UINT64;
      push(static_cast<int64_t>(number.u));
      return;
    case Number::DOUBLE:
      if (kind == KIND_UINT64) {
        throw Unsupported();
      }
      if (kind != KIND_DOUBLE) {
        converted = kind == KIND_INT64;
        convert_to_double();
      }
      push(to_bits(number.d));
    }
  }
};

// The columns of a table, found by their name
class Table {
public:
  std::vector<Column> columns;
  std::vector<std::string> names;
  Py_ssize_t nrows = 0;

  explicit Table(const ondemand::parser *parser) : parser(parser) {}

  // Read {name: value, ...}
  simdjson_inline void append_row(ondemand::object row) {
    size_t expected = 0, filled = 0;
    // Converting to ondemand::field would copy every field, which is slow.
    for (auto field : row) {
      const std::string_view raw = field.escaped_key();
      size_t j = expected;
      if (j >= columns.size() || raw != raw_names[j]) {
        j = find(field.key(), raw);
      }
      if (columns[j].size() != nrows) {
        // a duplicate key, of which the last value is used
        throw Unsupported();
      }
      columns[j].append(field.value());
      expected = j + 1;
      filled++;
    }
    nrows++;
    if (filled < columns.size()) {
      for (Column &column : columns) {
        if (column.size() < nrows) {
          column.append_missing(ABSENT);
        }
      }
    }
  }

  // Read [value, ...], which must have as many values as the first row
  simdjson_inline void append_row(ondemand::array row) {
    size_t j = 0;
    for (ondemand::value value : row) {
      if (j == columns.size()) {
        if (nrows > 0) {
          throw Unsupported();
        }
        columns.emplace_back();
      }
      columns[j].append(value);
      j++;
    }
    if (j != columns.size()) {
      throw Unsupported();
    }
    nrows++;
  }

private:
  const ondemand::parser *parser;
  // The names as written in the JSON. An escaped name can be written in several
  // ways, this is the last one seen.
  std::vector<std::string_view> raw_names;
  std::unordered_map<std::string, size_t> positions;

  size_t find(ondemand::raw_json_string key, std::string_view raw) {
    std::string buffer(raw.size() + simdjson::SIMDJSON_PADDING, '\0');
    auto *end = reinterpret_cast<uint8_t *>(buffer.data());
    std::string name(std::string_view(parser->unescape(key, end)));
    const auto [it, is_new] = positions.try_emplace(name, columns.size());
    if (is_new) {
      columns.emplace_back();
      for (Py_ssize_t i = 0; i < nrows; i++) {
        columns.back().append_missing(ABSENT);
      }
      names.push_back(std::move(name));
      raw_names.push_back(raw);
    } else {
      raw_names[it->second] = raw;
    }
    return it->second;
  }
};

// ----------------------------------------------------------------------
// Documents

class Reader {
public:
  Table table{&parser};
  std::vector<std::string> labels;
  Column index;
  PyObject *names = nullptr;
  bool has_index = false;

  Reader() = default;
  Reader(const Reader &) = delete;
  ~Reader() { Py_XDECREF(names); }

  // The methods return -1 with a Python exception set for an error, and the
  // ones for typed columns 0 if they do not support the document.

  int open(const char *data, size_t size) {
    return guard([&] {
      simdjson::error_code error;
      Py_BEGIN_ALLOW_THREADS;
      text = simdjson::padded_string(data, size);
      error = parser.iterate(text).get(doc);
      Py_END_ALLOW_THREADS;
      if (error) {
        throw simdjson::simdjson_error(error);
      }
      is_open = true;
    });
  }

  int is_array() {
    int out = 0;
    if (guard([&] {
          out = doc.type() == ondemand::json_type::array;
          doc.rewind();
        }) < 0) {
      return -1;
    }
    return out;
  }

  PyObject *to_python() {
    PyObject *out = nullptr;
    if (guard([&] {
          doc.rewind();
          out = pandas_json::to_python(doc, 0);
          check_end();
        }) == 1) {
      return out;
    }
    Py_XDECREF(out);
    if (!PyErr_Occurred()) {
      PyErr_SetString(PyExc_ValueError, "Invalid JSON: unexpected type");
    }
    return nullptr;
  }

  // [{name: value, ...}, ...]
  int read_records() {
    return guard([&] {
      for (ondemand::value row : doc.get_array()) {
        table.append_row(as_object(row));
      }
      check_end();
    });
  }

  // {"columns": [...], "index": [...], "data": [[...], ...]}
  int read_split() {
    return guard([&] {
      bool has_data = false;
      for (ondemand::field field : doc.get_object()) {
        const std::string_view key = field.unescaped_key();
        ondemand::value value = field.value();
        if (value.type() != ondemand::json_type::array) {
          throw Unsupported();
        }
        if (key == "columns" && names == nullptr) {
          names = pandas_json::to_python(value, 1);
        } else if (key == "index" && !has_index) {
          has_index = true;
          for (ondemand::value label : value.get_array()) {
            const auto type = label.type().value();
            if (type == ondemand::json_type::array ||
                type == ondemand::json_type::object) {
              throw Unsupported();
            }
            index.append(label);
          }
        } else if (key == "data" && !has_data) {
          has_data = true;
          for (ondemand::value row : value.get_array()) {
            table.append_row(as_array(row));
          }
        } else {
          // an unknown or a duplicate key
          throw Unsupported();
        }
      }
      check_end();
      if (names == nullptr || !has_data ||
          (has_index && index.size() != table.nrows)) {
        throw Unsupported();
      }
      if (table.nrows == 0) {
        for (Py_ssize_t j = 0; j < PyList_GET_SIZE(names); j++) {
          table.columns.emplace_back();
        }
      }
      if (PyList_GET_SIZE(names) !=
          static_cast<Py_ssize_t>(table.columns.size())) {
        throw Unsupported();
      }
    });
  }

  // {name: {label: value, ...}, ...}. Every column must have the labels of the
  // first one, in the same order.
  int read_columns() {
    return guard([&] {
      std::vector<std::string_view> raw_labels;
      for (ondemand::field column : doc.get_object()) {
        const bool is_first = table.columns.empty();
        table.names.emplace_back(std::string_view(column.unescaped_key()));
        table.columns.emplace_back();
        size_t i = 0;
        for (auto field : as_object(column.value())) {
          const std::string_view raw = field.escaped_key();
          if (is_first) {
            raw_labels.push_back(raw);
            labels.emplace_back(std::string_view(field.unescaped_key()));
          } else if (i >= raw_labels.size() || raw != raw_labels[i]) {
            throw Unsupported();
          }
          table.columns.back().append(field.value());
          i++;
        }
        if (i != raw_labels.size()) {
          throw Unsupported();
        }
      }
      table.nrows = labels.size();
      check_end();
    });
  }

private:
  // doc refers to text and parser
  simdjson::padded_string text;
  ondemand::parser parser;
  ondemand::document doc;
  bool is_open = false;

  // Set a ValueError. location is a position in text, or null if not known.
  void raise_invalid(const char *message, const char *location) {
    const char *begin = text.data();
    if (location == nullptr || location < begin ||
        location > begin + text.size()) {
      PyErr_Format(PyExc_ValueError, "Invalid JSON: %s", message);
      return;
    }
    // Count characters, not the bytes of UTF-8.
    const auto position = std::count_if(
        begin, location, [](char c) { return (c & 0xC0) != 0x80; });
    PyErr_Format(PyExc_ValueError, "Invalid JSON: %s at position %zd", message,
                 static_cast<Py_ssize_t>(position));
  }

  void raise_invalid(simdjson::error_code error) {
    const char *location = nullptr;
    switch (error) {
    case simdjson::TAPE_ERROR:
      if (is_open && doc.current_location().get(location)) {
        location = nullptr;
      }
      raise_invalid("missing or unexpected punctuation", location);
      return;
    // There is no reliable position for the others.
    case simdjson::INCOMPLETE_ARRAY_OR_OBJECT:
    case simdjson::TRAILING_CONTENT:
      raise_invalid("unclosed array or object, or text after the end", nullptr);
      return;
    case simdjson::STRING_ERROR:
      raise_invalid("invalid escape sequence in a string", nullptr);
      return;
    case simdjson::UNCLOSED_STRING:
      raise_invalid("unclosed string", nullptr);
      return;
    case simdjson::UNESCAPED_CHARS:
      raise_invalid("unescaped control character in a string", nullptr);
      return;
    case simdjson::EMPTY:
      raise_invalid("no value found", nullptr);
      return;
    case simdjson::CAPACITY:
      raise_invalid("text of more than 4 GB is not supported", nullptr);
      return;
    default:
      raise_invalid(simdjson::error_message(error), nullptr);
    }
  }

  static ondemand::object as_object(ondemand::value v) {
    if (v.type() != ondemand::json_type::object) {
      throw Unsupported();
    }
    return v.get_object();
  }

  static ondemand::array as_array(ondemand::value v) {
    if (v.type() != ondemand::json_type::array) {
      throw Unsupported();
    }
    return v.get_array();
  }

  void check_end() {
    if (!doc.at_end()) {
      throw simdjson::simdjson_error(simdjson::TRAILING_CONTENT);
    }
  }

  template <typename Function> int guard(Function function) {
    try {
      function();
      return 1;
    } catch (const Unsupported &) {
      return 0;
    } catch (const PythonError &) {
      return -1;
    } catch (const InvalidValue &err) {
      raise_invalid("unexpected value", err.location);
      return -1;
    } catch (const std::bad_alloc &) {
      PyErr_NoMemory();
      return -1;
    } catch (const simdjson::simdjson_error &err) {
      if (err.error() == simdjson::INCORRECT_TYPE) {
        // the document is not the array or object that was asked for
        return 0;
      }
      if (err.error() == simdjson::MEMALLOC) {
        PyErr_NoMemory();
      } else {
        raise_invalid(err.error());
      }
      return -1;
    }
  }
};

} // namespace pandas_json
