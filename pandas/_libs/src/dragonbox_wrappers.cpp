/*
Thin C++ wrapper exposing pandas/json_number.h with C linkage.
*/
#include "pandas/json_number.h"

extern "C" char *pandas_write_double_shortest(double value, int is_float32,
                                              char *out) {
  return pandas_json::write_double_shortest(value, is_float32 != 0, out);
}
