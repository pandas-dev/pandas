/*
Write numbers as JSON text. Each function returns the end of the text in out.
*/
#pragma once

#include "dragonbox/dragonbox.h"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>

namespace pandas_json {

// At most 20 characters
inline char *write_uint64(uint64_t value, char *out) {
  return std::to_chars(out, out + 20, value).ptr;
}

/*
Write the shortest representation of a finite value that round-trips exactly,
laid out the same way as orjson: positional notation when the decimal exponent
is in [-5, 16) ([-6, 13) for float32), and scientific notation otherwise. When
is_float32 is true, value must hold a float32 value, and the result is the
shortest representation that round-trips to that float32 value. The text
has at most 25 characters, but out must have space for 48.
*/
inline char *write_double_shortest(double value, bool is_float32, char *out) {
  if (std::signbit(value)) {
    *out++ = '-';
    value = -value;
  }
  // Integers below 2**53 (2**24 for float32) are exact, so their shortest
  // representation is their digits
  const double exact_limit = is_float32 ? 16777216.0 : 9007199254740992.0;
  if (value < exact_limit &&
      value == static_cast<double>(static_cast<uint64_t>(value))) {
    out = write_uint64(static_cast<uint64_t>(value), out);
    memcpy(out, ".0", 2);
    return out + 2;
  }

  // value is significand * 10**exponent, without trailing zeros
  uint64_t significand;
  int exponent;
  const auto set_decimal = [&](auto decimal) {
    significand = decimal.significand;
    exponent = decimal.exponent;
  };
  const auto policy = jkj::dragonbox::policy::sign::ignore;
  if (is_float32) {
    set_decimal(jkj::dragonbox::to_decimal(static_cast<float>(value), policy));
  } else {
    set_decimal(jkj::dragonbox::to_decimal(value, policy));
  }
  // Copies have a fixed size, which is faster than copying only the digits
  char digits[48];
  const int ndigits =
      static_cast<int>(write_uint64(significand, digits) - digits);
  // value is digits[0].digits[1:] * 10**exponent
  exponent += ndigits - 1;

  const int min_positional = is_float32 ? -6 : -5;
  const int max_positional = is_float32 ? 12 : 15;
  if (exponent < 0 && exponent >= min_positional) {
    memcpy(out, "0.000000", 8);
    out += 1 - exponent;
    memcpy(out, digits, 20);
    return out + ndigits;
  }
  const bool scientific = exponent < 0 || exponent > max_positional;
  const int whole = scientific ? 1 : exponent + 1;
  if (ndigits > whole) {
    memcpy(out, digits, 20);
    out[whole] = '.';
    memcpy(out + whole + 1, digits + whole, 20);
    out += ndigits + 1;
  } else {
    memset(digits + ndigits, '0', 20);
    memcpy(out, digits, 20);
    out += whole;
    if (!scientific) {
      memcpy(out, ".0", 2);
      out += 2;
    }
  }
  if (scientific) {
    *out++ = 'e';
    *out++ = exponent < 0 ? '-' : '+';
    out = write_uint64(std::abs(exponent), out);
  }
  return out;
}

} // namespace pandas_json
