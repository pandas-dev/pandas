/*
Thin C++ wrapper exposing jkj::dragonbox::to_decimal with C linkage.
Dragonbox finds the shortest decimal representation of a double that
round-trips exactly.
*/
#include "dragonbox/dragonbox.h"

#include <cstdint>

extern "C" {

// value must be finite and nonzero; its sign is ignored. Sets value to
// significand * 10**exponent, where significand has no trailing zeros.
void dragonbox_to_decimal(double value, uint64_t *significand, int *exponent) {
  auto result =
      jkj::dragonbox::to_decimal(value, jkj::dragonbox::policy::sign::ignore);
  *significand = result.significand;
  *exponent = result.exponent;
}

// Same as dragonbox_to_decimal, for float32 values.
void dragonbox_to_decimal_float(float value, uint64_t *significand,
                                int *exponent) {
  auto result =
      jkj::dragonbox::to_decimal(value, jkj::dragonbox::policy::sign::ignore);
  *significand = result.significand;
  *exponent = result.exponent;
}

} // extern "C"
