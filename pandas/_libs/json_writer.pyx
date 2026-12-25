"""
Write DataFrame columns as JSON text, without a third-party JSON library.
"""
cimport cython
from cython cimport Py_ssize_t

from decimal import Decimal
import operator

import numpy as np

from cpython.bytes cimport PyBytes_FromStringAndSize
from cpython.datetime cimport (
    PyDate_Check,
    PyDateTime_Check,
    PyDelta_Check,
    PyTime_Check,
    date,
    datetime,
    import_datetime,
    timedelta,
)
from cpython.mem cimport (
    PyMem_Free,
    PyMem_Malloc,
    PyMem_Realloc,
)
from cpython.object cimport PyObject
from cpython.unicode cimport PyUnicode_DecodeUTF8
from libc.math cimport (
    isfinite,
    signbit,
)
from libc.stdint cimport (
    INT64_MAX,
    int64_t,
    uint8_t,
    uint32_t,
    uint64_t,
)
from libc.stdio cimport snprintf
from libc.string cimport (
    memcpy,
    memset,
)
from numpy cimport ndarray

from pandas._libs.missing cimport (
    C_NA,
    checknull,
)
from pandas._libs.tslibs.nattype cimport c_NaT
from pandas._libs.tslibs.np_datetime cimport (
    NPY_DATETIME_NAT,
    NPY_DATETIMEUNIT,
    NPY_FR_ms,
    NPY_FR_ns,
    NPY_FR_s,
    NPY_FR_us,
    import_pandas_datetime,
    npy_datetimestruct,
    npy_datetimestruct_to_datetime,
    pandas_datetime_to_datetimestruct,
    pandas_timedelta_to_timedeltastruct,
    pandas_timedeltastruct,
    pydate_to_dt64,
    pydatetime_to_dt64,
)

from pandas._libs.interval import Interval
from pandas._libs.tslibs.np_datetime import (
    OutOfBoundsDatetime,
    OutOfBoundsTimedelta,
    astype_overflowsafe,
)

from pandas.core.dtypes.generic import (
    ABCDataFrame,
    ABCIndex,
    ABCSeries,
)

from pandas._libs.tslibs.timedeltas cimport _Timedelta
from pandas._libs.tslibs.timestamps cimport _Timestamp

import_datetime()
import_pandas_datetime()


cdef extern from *:
    """
    void dragonbox_to_decimal(double value, uint64_t *significand, int *exponent);
    void dragonbox_to_decimal_float(float value, uint64_t *significand,
                                    int *exponent);
    """
    void dragonbox_to_decimal(
        double value, uint64_t* significand, int* exponent
    ) noexcept nogil
    void dragonbox_to_decimal_float(
        float value, uint64_t* significand, int* exponent
    ) noexcept nogil


cdef extern from "Python.h":
    int PyUnicode_KIND(object)
    void* PyUnicode_DATA(object)
    Py_ssize_t PyUnicode_GET_LENGTH(object)
    bint PyUnicode_IS_ASCII(object)
    Py_UCS4 PyUnicode_READ(int kind, void* data, Py_ssize_t index) noexcept nogil


# Column kinds
cdef enum:
    K_INT64 = 0
    K_UINT64 = 1
    K_FLOAT64 = 2
    K_FLOAT32 = 3
    K_BOOL = 4
    K_DATETIME = 5
    K_TIMEDELTA = 6
    K_OBJECT = 7
    K_UTF8 = 8

cdef const char* DIGIT_PAIRS = (
    b"00010203040506070809"
    b"10111213141516171819"
    b"20212223242526272829"
    b"30313233343536373839"
    b"40414243444546474849"
    b"50515253545556575859"
    b"60616263646566676869"
    b"70717273747576777879"
    b"80818283848586878889"
    b"90919293949596979899"
)
cdef const char* HEX_DIGITS = b"0123456789abcdef"

# For each ASCII character: 0 if it is copied as is, otherwise the character
# written after a backslash ("u" for the \u00XX form).
cdef char ESCAPE_TABLE[128]


cdef void _init_escape_table():
    cdef int c
    for c in range(128):
        ESCAPE_TABLE[c] = 0
    for c in range(32):
        ESCAPE_TABLE[c] = b"u"
    ESCAPE_TABLE[ord('"')] = b'"'
    ESCAPE_TABLE[ord("\\")] = b"\\"
    ESCAPE_TABLE[ord("\b")] = b"b"
    ESCAPE_TABLE[ord("\f")] = b"f"
    ESCAPE_TABLE[ord("\n")] = b"n"
    ESCAPE_TABLE[ord("\r")] = b"r"
    ESCAPE_TABLE[ord("\t")] = b"t"


_init_escape_table()


cdef NPY_DATETIMEUNIT _parse_unit(str unit) except? NPY_FR_ns:
    if unit == "s":
        return NPY_FR_s
    if unit == "ms":
        return NPY_FR_ms
    if unit == "us":
        return NPY_FR_us
    if unit == "ns":
        return NPY_FR_ns
    raise ValueError(f"Invalid value '{unit}' for option 'date_unit'")


cdef inline int64_t _per_second(NPY_DATETIMEUNIT unit) noexcept nogil:
    if unit == NPY_FR_s:
        return 1
    if unit == NPY_FR_ms:
        return 1_000
    if unit == NPY_FR_us:
        return 1_000_000
    return 1_000_000_000


# ----------------------------------------------------------------------
# Number and date formatting into a caller-provided buffer.
# Each function returns the number of bytes written.

cdef inline Py_ssize_t _write_uint64(char* out, uint64_t value) noexcept nogil:
    cdef:
        char tmp[20]
        int pos = 20
        uint64_t q, r
    while value >= 100:
        q = value // 100
        r = (value - q * 100) * 2
        pos -= 2
        tmp[pos] = DIGIT_PAIRS[r]
        tmp[pos + 1] = DIGIT_PAIRS[r + 1]
        value = q
    if value >= 10:
        pos -= 2
        tmp[pos] = DIGIT_PAIRS[value * 2]
        tmp[pos + 1] = DIGIT_PAIRS[value * 2 + 1]
    else:
        pos -= 1
        tmp[pos] = <char>(48 + value)
    memcpy(out, tmp + pos, 20 - pos)
    return 20 - pos


cdef inline Py_ssize_t _write_int64(char* out, int64_t value) noexcept nogil:
    if value < 0:
        out[0] = b"-"
        return 1 + _write_uint64(out + 1, <uint64_t>0 - <uint64_t>value)
    return _write_uint64(out, <uint64_t>value)


cdef Py_ssize_t _write_float(char* out, double value, bint is_float32) noexcept nogil:
    """
    Shortest round-trip representation of a finite value, laid out like main's
    ujson encoder (and orjson): positional notation when the decimal exponent
    is in [-5, 16) ([-6, 13) for float32), scientific notation otherwise.
    """
    cdef:
        char* w = out
        double limit
        uint64_t whole, significand
        int exponent, ndigits, whole_digits, min_exp, max_exp
        char digits[20]

    if signbit(value):
        w[0] = b"-"
        w += 1
        value = -value

    limit = 16777216.0 if is_float32 else 9007199254740992.0
    if value < limit and value == <double>(<uint64_t>value):
        whole = <uint64_t>value
        w += _write_uint64(w, whole)
        w[0] = b"."
        w[1] = b"0"
        return (w + 2) - out

    if is_float32:
        dragonbox_to_decimal_float(<float>value, &significand, &exponent)
    else:
        dragonbox_to_decimal(value, &significand, &exponent)

    ndigits = <int>_write_uint64(digits, significand)
    exponent = exponent + ndigits - 1

    min_exp = -6 if is_float32 else -5
    max_exp = 12 if is_float32 else 15
    if 0 <= exponent <= max_exp:
        whole_digits = exponent + 1
        if ndigits > whole_digits:
            memcpy(w, digits, whole_digits)
            w[whole_digits] = b"."
            memcpy(
                w + whole_digits + 1, digits + whole_digits, ndigits - whole_digits
            )
            w += ndigits + 1
        else:
            memcpy(w, digits, ndigits)
            memset(w + ndigits, b"0", whole_digits - ndigits)
            memcpy(w + whole_digits, b".0", 2)
            w += whole_digits + 2
    elif min_exp <= exponent < 0:
        memset(w, b"0", 1 - exponent)
        w[1] = b"."
        w += 1 - exponent
        memcpy(w, digits, ndigits)
        w += ndigits
    else:
        w[0] = digits[0]
        w += 1
        if ndigits > 1:
            w[0] = b"."
            memcpy(w + 1, digits + 1, ndigits - 1)
            w += ndigits
        w[0] = b"e"
        w += 1
        if exponent > 0:
            w[0] = b"+"
            w += 1
        w += _write_int64(w, exponent)
    return w - out


cdef inline void _write_padded(char* out, int64_t value, int width) noexcept nogil:
    cdef int i
    for i in range(width - 1, -1, -1):
        out[i] = <char>(48 + value % 10)
        value //= 10


cdef Py_ssize_t _write_iso_datetime(
    char* out, int64_t value, NPY_DATETIMEUNIT value_unit,
    NPY_DATETIMEUNIT out_unit, bint utc
) noexcept nogil:
    """ISO 8601 string, quoted."""
    cdef:
        npy_datetimestruct dts
        Py_ssize_t n

    pandas_datetime_to_datetimestruct(value, value_unit, &dts)
    out[0] = b'"'
    if 0 <= dts.year <= 9999:
        _write_padded(out + 1, dts.year, 4)
        n = 5
    else:
        n = 1 + snprintf(out + 1, 24, "%lld", <long long>dts.year)
    out[n] = b"-"
    _write_padded(out + n + 1, dts.month, 2)
    out[n + 3] = b"-"
    _write_padded(out + n + 4, dts.day, 2)
    out[n + 6] = b"T"
    _write_padded(out + n + 7, dts.hour, 2)
    out[n + 9] = b":"
    _write_padded(out + n + 10, dts.min, 2)
    out[n + 12] = b":"
    _write_padded(out + n + 13, dts.sec, 2)
    n += 15
    if out_unit == NPY_FR_ms:
        out[n] = b"."
        _write_padded(out + n + 1, dts.us // 1000, 3)
        n += 4
    elif out_unit == NPY_FR_us:
        out[n] = b"."
        _write_padded(out + n + 1, dts.us, 6)
        n += 7
    elif out_unit == NPY_FR_ns:
        out[n] = b"."
        _write_padded(out + n + 1, dts.us, 6)
        _write_padded(out + n + 7, dts.ps // 1000, 3)
        n += 10
    if utc:
        out[n] = b"Z"
        n += 1
    out[n] = b'"'
    return n + 1


cdef Py_ssize_t _write_iso_duration(
    char* out, int64_t value, NPY_DATETIMEUNIT unit
) noexcept nogil:
    """
    ISO 8601 duration, quoted. Fractional seconds are written in groups of
    three digits, as main's ujson encoder does.
    """
    cdef:
        pandas_timedeltastruct tds
        Py_ssize_t n

    pandas_timedelta_to_timedeltastruct(value, unit, &tds)
    out[0] = b'"'
    out[1] = b"P"
    n = 2 + _write_int64(out + 2, tds.days)
    out[n] = b"D"
    out[n + 1] = b"T"
    n += 2
    n += _write_int64(out + n, tds.hrs)
    out[n] = b"H"
    n += 1
    n += _write_int64(out + n, tds.min)
    out[n] = b"M"
    n += 1
    n += _write_int64(out + n, tds.sec)
    if tds.ms or tds.us or tds.ns:
        out[n] = b"."
        _write_padded(out + n + 1, tds.ms, 3)
        n += 4
        if tds.us or tds.ns:
            _write_padded(out + n, tds.us, 3)
            n += 3
        if tds.ns:
            _write_padded(out + n, tds.ns, 3)
            n += 3
    out[n] = b"S"
    out[n + 1] = b'"'
    return n + 2


cdef inline Py_ssize_t _write_epoch(
    char* out, int64_t value, NPY_DATETIMEUNIT value_unit,
    NPY_DATETIMEUNIT out_unit
) noexcept nogil:
    """Epoch value in ``out_unit``; -1 if it does not fit in int64."""
    cdef int64_t a = _per_second(value_unit), b = _per_second(out_unit), factor
    if a > b:
        value = value // (a // b)
    elif a < b:
        factor = b // a
        if value > INT64_MAX // factor or value < -(INT64_MAX // factor):
            return -1
        value = value * factor
    return _write_int64(out, value)


cdef int64_t _value_as_ns(object obj) except? -1:
    """The ``_value`` of ``obj`` in nanoseconds, according to its ``_creso``."""
    cdef int64_t value = obj._value
    creso = obj._creso
    if not isinstance(creso, int):
        raise TypeError("_creso must be an integer")
    return value * _per_second(NPY_FR_ns) // _per_second(<NPY_DATETIMEUNIT>creso)


cdef int64_t _subclass_to_us(object obj) except? -1:
    """
    Microseconds since the epoch of a ``datetime.date`` subclass, read from its
    attributes.
    """
    cdef npy_datetimestruct dts
    memset(&dts, 0, sizeof(dts))
    dts.year = operator.index(obj.year)
    dts.month = operator.index(obj.month)
    dts.day = operator.index(obj.day)
    if all(
        hasattr(obj, name) for name in ("hour", "minute", "second", "microsecond")
    ):
        dts.hour = operator.index(obj.hour)
        dts.min = operator.index(obj.minute)
        dts.sec = operator.index(obj.second)
        dts.us = operator.index(obj.microsecond)
    return npy_datetimestruct_to_datetime(NPY_FR_us, &dts)


cdef int64_t _timedelta_to_us(timedelta td) except? -1:
    # int64 microseconds hold 106_751_991 days
    if not -106_751_991 < td.days < 106_751_991:
        raise OutOfBoundsTimedelta(
            f"{td!r} does not fit in int64 with unit='us'"
        )
    return (td.days * 86_400 + <int64_t>td.seconds) * 1_000_000 + td.microseconds


def to_supported_unit(values):
    """
    Convert a datetime64 or timedelta64 array to one of the units s, ms, us and ns.
    """
    kind = values.dtype.kind
    unit, count = np.datetime_data(values.dtype)
    if unit == "generic" or (kind == "m" and unit in ("Y", "M")):
        raise TypeError(f"{values.dtype} is not JSON serializable, use another unit")
    if count != 1:
        # e.g. datetime64[10s]
        values = values.astype(f"{kind}8[{unit}]")
    if unit in ("s", "ms", "us", "ns"):
        return values
    unit = "ns" if unit in ("ps", "fs", "as") else "s"
    return astype_overflowsafe(values, np.dtype(f"{kind}8[{unit}]"), round_ok=True)


# ----------------------------------------------------------------------
# Columns

@cython.final
cdef class Column:
    """
    One array to be written as JSON values, viewed as raw memory.

    With ``offsets``, ``values`` is a uint8 buffer of valid UTF-8 and ``offsets``
    holds the ``length + 1`` start offsets of the strings in it, as in an Arrow
    large_string array. Otherwise, the dtype of ``values`` determines how they are
    written; dtypes without a representation of their own are converted to object.
    """
    cdef:
        int kind
        object values
        object mask_arr
        const char* data
        const uint8_t* mask
        PyObject** objs
        object offsets_arr
        const int64_t* offsets
        NPY_DATETIMEUNIT unit
        bint utc
        Py_ssize_t length

    def __cinit__(
        self, ndarray values, ndarray mask=None, bint utc=False, ndarray offsets=None,
    ):
        cdef str kind = values.dtype.kind
        dtype = values.dtype
        self.unit = NPY_FR_ns
        if offsets is not None:
            self.kind = K_UTF8
        elif kind == "i":
            self.kind = K_INT64
            dtype = np.int64
        elif kind == "u":
            self.kind = K_UINT64
            dtype = np.uint64
        elif kind == "f" and dtype.itemsize <= 4:
            self.kind = K_FLOAT32
            dtype = np.float32
        elif kind == "f":
            self.kind = K_FLOAT64
            dtype = np.float64
        elif kind == "b":
            self.kind = K_BOOL
        elif kind == "M" or kind == "m":
            self.kind = K_DATETIME if kind == "M" else K_TIMEDELTA
            self.unit = _parse_unit(np.datetime_data(dtype)[0])
        else:
            self.kind = K_OBJECT
            dtype = object
        values = np.ascontiguousarray(values, dtype=dtype)
        self.values = values
        self.data = <const char*>values.data
        self.objs = <PyObject**>values.data
        self.length = values.shape[0]
        self.offsets_arr = offsets
        self.offsets = NULL
        if offsets is not None:
            if offsets.dtype != np.int64 or not offsets.flags.c_contiguous:
                raise ValueError("offsets must be C-contiguous int64")
            self.offsets = <const int64_t*>offsets.data
            self.length = offsets.shape[0] - 1
        self.mask = NULL
        if mask is not None:
            self.set_mask(mask)
        self.utc = utc

    def set_mask(self, ndarray mask):
        """
        Write null where ``mask`` is True. It must be a C-contiguous bool array.
        """
        if (
            not mask.flags.c_contiguous or mask.dtype.itemsize != 1
            or mask.shape[0] != self.length
        ):
            raise ValueError("mask must be C-contiguous with one bool per value")
        self.mask_arr = mask
        self.mask = <const uint8_t*>mask.data


# ----------------------------------------------------------------------
# Writer

@cython.final
cdef class JSONWriter:
    cdef:
        char* buf
        Py_ssize_t pos
        Py_ssize_t cap
        bint force_ascii
        bint escape_slash
        # For each byte of UTF-8 input: 0 to copy it, otherwise how to
        # escape it (see ESCAPE_TABLE; b"x" starts a multi-byte character
        # that is written as \u escapes).
        char escapes[256]
        bint iso_dates
        NPY_DATETIMEUNIT date_unit
        object default_handler
        # Function returning the JSON text of a pandas object or an array
        # stored inside an object column
        object nested
        Py_ssize_t indent

    def __cinit__(
        self, bint force_ascii=True, bint escape_slash=True, bint iso_dates=True,
        str date_unit="ms", object default_handler=None, object nested=None,
        Py_ssize_t indent=0,
    ):
        self.cap = 1 << 16
        self.buf = <char*>PyMem_Malloc(self.cap)
        if self.buf == NULL:
            raise MemoryError
        self.pos = 0
        self.force_ascii = force_ascii
        self.escape_slash = escape_slash
        memcpy(self.escapes, ESCAPE_TABLE, 128)
        memset(self.escapes + 128, b"x" if force_ascii else 0, 128)
        if escape_slash:
            self.escapes[ord("/")] = b"/"
        self.iso_dates = iso_dates
        self.date_unit = _parse_unit(date_unit)
        self.default_handler = default_handler
        self.nested = nested
        self.indent = indent

    def __dealloc__(self):
        if self.buf != NULL:
            PyMem_Free(self.buf)

    cdef inline int reserve(self, Py_ssize_t n) except -1:
        cdef:
            Py_ssize_t new_cap
            char* new_buf
        if self.pos + n <= self.cap:
            return 0
        new_cap = self.cap * 2
        while new_cap < self.pos + n:
            new_cap *= 2
        new_buf = <char*>PyMem_Realloc(self.buf, new_cap)
        if new_buf == NULL:
            raise MemoryError
        self.buf = new_buf
        self.cap = new_cap
        return 0

    cdef inline void put(self, char c) noexcept:
        # Callers reserve space first.
        self.buf[self.pos] = c
        self.pos += 1

    cdef inline int append(self, const char* data, Py_ssize_t n) except -1:
        self.reserve(n)
        memcpy(self.buf + self.pos, data, n)
        self.pos += n
        return 0

    cdef inline int append_bytes(self, bytes data) except -1:
        return self.append(<const char*>data, len(data))

    cdef str getvalue(self):
        if self.indent > 0:
            self._indent_document()
        return PyUnicode_DecodeUTF8(self.buf, self.pos, NULL)

    cdef bytes getbytes(self):
        return PyBytes_FromStringAndSize(self.buf, self.pos)

    cdef int _newline(self, Py_ssize_t level) except -1:
        cdef Py_ssize_t n = level * self.indent
        self.reserve(n + 1)
        self.put(b"\n")
        memset(self.buf + self.pos, b" ", n)
        self.pos += n
        return 0

    cdef int _indent_document(self) except -1:
        """
        Rewrite the compact document in the buffer with one item per line.
        """
        cdef:
            bytes source = self.getbytes()
            const char* text = source
            Py_ssize_t i = 0, start, n = len(source), level = 0
            char c
        self.pos = 0
        while i < n:
            c = text[i]
            if c == b'"':
                # copy the whole string, its content is not structure
                start = i
                i += 1
                while i < n and text[i] != b'"':
                    i += 2 if text[i] == b"\\" else 1
                i += 1
                self.append(text + start, i - start)
                continue
            i += 1
            if c == b"{" or c == b"[":
                self.append(&c, 1)
                if text[i] == b"}" or text[i] == b"]":
                    # an empty container is written with an empty line in it
                    self._newline(0)
                    self._newline(level)
                    self.append(text + i, 1)
                    i += 1
                else:
                    level += 1
                    self._newline(level)
            elif c == b"}" or c == b"]":
                level -= 1
                self._newline(level)
                self.append(&c, 1)
            elif c == b",":
                self.append(&c, 1)
                self._newline(level)
            else:
                self.append(&c, 1)
        return 0

    # -- strings -------------------------------------------------------

    cdef int write_str(self, str s) except -1:
        cdef:
            Py_ssize_t n = PyUnicode_GET_LENGTH(s), i
            int kind = PyUnicode_KIND(s)
            void* data = PyUnicode_DATA(s)
            uint32_t c
            char* w

        if PyUnicode_IS_ASCII(s):
            return self.write_utf8(<const unsigned char*>data, n)
        # Worst case per character: 12 bytes (a surrogate pair of \u escapes).
        self.reserve(12 * n + 2)
        w = self.buf + self.pos
        w[0] = b'"'
        w += 1
        for i in range(n):
            c = PyUnicode_READ(kind, data, i)
            if c < 128:
                if self.escapes[c] == 0:
                    w[0] = <char>c
                    w += 1
                else:
                    w = self._escape_ascii(w, <unsigned char>c)
            elif 0xD800 <= c <= 0xDFFF:
                # raises UnicodeEncodeError
                s.encode("utf-8")
            elif self.force_ascii:
                if c > 0xFFFF:
                    c -= 0x10000
                    w = _write_u_escape(w, 0xD800 + (c >> 10))
                    w = _write_u_escape(w, 0xDC00 + (c & 0x3FF))
                else:
                    w = _write_u_escape(w, c)
            elif c < 0x800:
                w[0] = <char>(0xC0 | (c >> 6))
                w[1] = <char>(0x80 | (c & 0x3F))
                w += 2
            elif c < 0x10000:
                w[0] = <char>(0xE0 | (c >> 12))
                w[1] = <char>(0x80 | ((c >> 6) & 0x3F))
                w[2] = <char>(0x80 | (c & 0x3F))
                w += 3
            else:
                w[0] = <char>(0xF0 | (c >> 18))
                w[1] = <char>(0x80 | ((c >> 12) & 0x3F))
                w[2] = <char>(0x80 | ((c >> 6) & 0x3F))
                w[3] = <char>(0x80 | (c & 0x3F))
                w += 4
        w[0] = b'"'
        w += 1
        self.pos = w - self.buf
        return 0

    cdef int write_utf8(self, const unsigned char* data, Py_ssize_t n) except -1:
        """Write valid UTF-8 ``data`` as a JSON string."""
        cdef:
            Py_ssize_t i = 0, run
            unsigned char b
            uint32_t c
            char* w

        # Worst case per input byte: 6 bytes (\u00XX, or a \u escape for
        # every two bytes of a character, a surrogate pair for four).
        self.reserve(6 * n + 2)
        w = self.buf + self.pos
        w[0] = b'"'
        w += 1
        while i < n:
            run = i
            while run < n and self.escapes[data[run]] == 0:
                run += 1
            if run > i:
                memcpy(w, data + i, run - i)
                w += run - i
                i = run
            if i == n:
                break
            b = data[i]
            if b < 128:
                w = self._escape_ascii(w, b)
                i += 1
            elif b < 0xE0:
                c = ((b & 0x1F) << 6) | (data[i + 1] & 0x3F)
                w = _write_u_escape(w, c)
                i += 2
            elif b < 0xF0:
                c = (
                    ((b & 0x0F) << 12) | ((data[i + 1] & 0x3F) << 6)
                    | (data[i + 2] & 0x3F)
                )
                w = _write_u_escape(w, c)
                i += 3
            else:
                c = (
                    ((b & 0x07) << 18) | ((data[i + 1] & 0x3F) << 12)
                    | ((data[i + 2] & 0x3F) << 6) | (data[i + 3] & 0x3F)
                ) - 0x10000
                w = _write_u_escape(w, 0xD800 + (c >> 10))
                w = _write_u_escape(w, 0xDC00 + (c & 0x3FF))
                i += 4
        w[0] = b'"'
        w += 1
        self.pos = w - self.buf
        return 0

    cdef inline char* _escape_ascii(self, char* w, unsigned char c) noexcept:
        cdef char esc = self.escapes[c]
        if esc == b"u":
            return _write_u_escape(w, c)
        w[0] = b"\\"
        w[1] = esc
        return w + 2

    # -- scalars -------------------------------------------------------

    cdef inline int write_null(self) except -1:
        return self.append(b"null", 4)

    cdef int write_datetime(
        self, int64_t value, NPY_DATETIMEUNIT unit, bint utc
    ) except -1:
        self.reserve(64)
        if value == NPY_DATETIME_NAT:
            memcpy(self.buf + self.pos, b"null", 4)
            self.pos += 4
        elif self.iso_dates:
            self.pos += _write_iso_datetime(
                self.buf + self.pos, value, unit, self.date_unit, utc
            )
        else:
            self.write_epoch(value, unit, False)
        return 0

    cdef int write_epoch(
        self, int64_t value, NPY_DATETIMEUNIT unit, bint is_timedelta
    ) except -1:
        cdef Py_ssize_t n = _write_epoch(
            self.buf + self.pos, value, unit, self.date_unit
        )
        if n < 0:
            if is_timedelta:
                raise OutOfBoundsTimedelta(
                    "Timedelta value is out of bounds for the requested date_unit"
                )
            raise OutOfBoundsDatetime(
                "Datetime value is out of bounds for the requested date_unit"
            )
        self.pos += n
        return 0

    cdef int write_timedelta(self, int64_t value, NPY_DATETIMEUNIT unit) except -1:
        self.reserve(64)
        if value == NPY_DATETIME_NAT:
            memcpy(self.buf + self.pos, b"null", 4)
            self.pos += 4
        elif self.iso_dates:
            self.pos += _write_iso_duration(self.buf + self.pos, value, unit)
        else:
            self.write_epoch(value, unit, True)
        return 0

    cdef int write_cell(self, Column col, Py_ssize_t i) except -1:
        cdef double fval
        if col.mask != NULL and col.mask[i]:
            return self.write_null()
        if col.kind == K_UTF8:
            return self.write_utf8(
                <const unsigned char*>col.data + col.offsets[i],
                col.offsets[i + 1] - col.offsets[i],
            )
        if col.kind == K_OBJECT:
            return self.write_object(<object>col.objs[i], 0)
        if col.kind == K_DATETIME:
            return self.write_datetime((<const int64_t*>col.data)[i], col.unit, col.utc)
        if col.kind == K_TIMEDELTA:
            return self.write_timedelta((<const int64_t*>col.data)[i], col.unit)
        self.reserve(32)
        if col.kind == K_INT64:
            self.pos += _write_int64(self.buf + self.pos, (<const int64_t*>col.data)[i])
        elif col.kind == K_FLOAT64:
            fval = (<const double*>col.data)[i]
            if isfinite(fval):
                self.pos += _write_float(self.buf + self.pos, fval, False)
            else:
                memcpy(self.buf + self.pos, b"null", 4)
                self.pos += 4
        elif col.kind == K_BOOL:
            if col.data[i]:
                memcpy(self.buf + self.pos, b"true", 4)
                self.pos += 4
            else:
                memcpy(self.buf + self.pos, b"false", 5)
                self.pos += 5
        elif col.kind == K_UINT64:
            self.pos += _write_uint64(
                self.buf + self.pos, (<const uint64_t*>col.data)[i]
            )
        elif col.kind == K_FLOAT32:
            fval = (<const float*>col.data)[i]
            if isfinite(fval):
                self.pos += _write_float(self.buf + self.pos, fval, True)
            else:
                memcpy(self.buf + self.pos, b"null", 4)
                self.pos += 4
        return 0

    cdef int write_pydatetime(self, object obj) except -1:
        """Timezone-aware values are written in UTC."""
        cdef:
            npy_datetimestruct dts
            int64_t value
            object offset = None
        if type(obj) is datetime:
            value = pydatetime_to_dt64(obj, &dts, NPY_FR_us)
        elif type(obj) is date:
            return self.write_datetime(
                pydate_to_dt64(obj, &dts, NPY_FR_s), NPY_FR_s, False
            )
        else:
            value = _subclass_to_us(obj)
        if PyDateTime_Check(obj):
            offset = obj.utcoffset()
        if offset is not None:
            value -= _timedelta_to_us(offset)
        return self.write_datetime(value, NPY_FR_us, offset is not None)

    cdef int write_datetime64(self, object obj) except -1:
        """Write a ``np.datetime64`` or ``np.timedelta64``."""
        if np.isnat(obj):
            return self.write_null()
        values = to_supported_unit(np.array([obj]))
        value = int(values.view("i8")[0])
        unit = _parse_unit(np.datetime_data(values.dtype)[0])
        if values.dtype.kind == "M":
            return self.write_datetime(value, unit, False)
        return self.write_timedelta(value, unit)

    cdef int write_object(self, object obj, int depth) except -1:
        cdef double fval
        if depth > 1024:
            raise ValueError(
                "Unable to serialize object to JSON: encountered an "
                "unsupported object type; convert the column to a supported "
                "type (e.g. str) before calling to_json."
            )
        if isinstance(obj, str):
            return self.write_str(<str>obj)
        if obj is None or obj is C_NA or obj is c_NaT:
            return self.write_null()
        if isinstance(obj, bool):
            if obj:
                return self.append(b"true", 4)
            return self.append(b"false", 5)
        if isinstance(obj, float):
            fval = obj
            self.reserve(32)
            if isfinite(fval):
                self.pos += _write_float(self.buf + self.pos, fval, False)
            else:
                memcpy(self.buf + self.pos, b"null", 4)
                self.pos += 4
            return 0
        if isinstance(obj, int):
            if -INT64_MAX <= obj <= INT64_MAX:
                self.reserve(24)
                self.pos += _write_int64(self.buf + self.pos, obj)
                return 0
            return self.append_bytes(str(int(obj)).encode("ascii"))
        if isinstance(obj, dict):
            return self.write_dict(<dict>obj, depth)
        if isinstance(obj, (list, tuple)):
            return self.write_sequence(obj, depth)
        if isinstance(obj, _Timestamp):
            return self.write_datetime(
                (<_Timestamp>obj)._value, (<_Timestamp>obj)._creso,
                obj.tz is not None,
            )
        if isinstance(obj, _Timedelta):
            return self.write_timedelta(
                (<_Timedelta>obj)._value, (<_Timedelta>obj)._creso
            )
        if PyDate_Check(obj):
            return self.write_pydatetime(obj)
        if PyDelta_Check(obj):
            if hasattr(obj, "_value"):
                return self.write_timedelta(_value_as_ns(obj), NPY_FR_ns)
            return self.write_timedelta(_timedelta_to_us(obj), NPY_FR_us)
        if PyTime_Check(obj):
            return self.write_str(obj.isoformat())
        if isinstance(obj, bytes):
            return self.write_str(obj.decode("utf-8"))
        if isinstance(obj, np.generic):
            if isinstance(obj, (np.datetime64, np.timedelta64)):
                return self.write_datetime64(obj)
            if isinstance(obj, (np.float32, np.float16)):
                fval = obj
                if not isfinite(fval):
                    return self.write_null()
                self.reserve(32)
                self.pos += _write_float(self.buf + self.pos, fval, True)
                return 0
            if isinstance(obj, (np.integer, np.bool_)):
                return self.write_object(obj.item(), depth)
            if isinstance(obj, np.floating):
                return self.write_object(float(obj), depth)
            if isinstance(obj, np.complexfloating):
                return self.write_unknown(complex(obj), depth)
        if isinstance(obj, Decimal):
            if obj != obj:
                return self.write_null()
            return self.write_str(format(obj, "f"))
        if isinstance(obj, (set, frozenset)):
            return self.write_sequence(obj, depth)
        if isinstance(obj, np.ndarray) and obj.ndim and obj.dtype.kind in "biuO":
            return self.write_sequence(obj.tolist(), depth)
        if isinstance(obj, (np.ndarray, ABCSeries, ABCIndex, ABCDataFrame)):
            return self.append_bytes(self.nested(obj).encode("utf-8"))
        return self.write_unknown(obj, depth)

    cdef int write_unknown(self, object obj, int depth) except -1:
        """
        Write an object of a type without a JSON representation, using its
        ``toDict`` method or ``default_handler``. Without them, only complex
        numbers and intervals are supported.
        """
        if hasattr(obj, "toDict"):
            result = obj.toDict()
            if not isinstance(result, dict):
                raise TypeError(
                    f"{type(obj).__name__}.toDict() must return a dict, got "
                    f"{type(result).__name__}"
                )
            return self.write_dict(result, depth)
        if self.default_handler is not None:
            return self.write_object(self.default_handler(obj), depth + 1)
        if isinstance(obj, complex):
            return self.write_dict({"imag": obj.imag, "real": obj.real}, depth)
        if isinstance(obj, Interval):
            return self.write_dict(
                {"left": obj.left, "right": obj.right, "closed": obj.closed}, depth
            )
        raise TypeError(f"{type(obj).__name__} is not JSON serializable")

    cdef int write_dict(self, dict obj, int depth) except -1:
        cdef bint first = True
        self.append(b"{", 1)
        for key, value in obj.items():
            if not first:
                self.append(b",", 1)
            first = False
            if isinstance(key, bytes):
                key = key.decode("utf-8")
            elif not isinstance(key, str):
                key = str(key)
            self.write_str(<str>key)
            self.append(b":", 1)
            self.write_object(value, depth + 1)
        return self.append(b"}", 1)

    cdef int write_sequence(self, object obj, int depth) except -1:
        cdef bint first = True
        self.append(b"[", 1)
        for value in obj:
            if not first:
                self.append(b",", 1)
            first = False
            self.write_object(value, depth + 1)
        return self.append(b"]", 1)

    # -- keys ----------------------------------------------------------

    def keys(self, Column col, bint nan_is_missing=True):
        """
        Each value of ``col`` as an object key followed by ``:``, as bytes.

        Datetimes and timedeltas are written as they are as values, missing values
        as ``"null"``, and everything else as ``str(value)``. ``nan_is_missing`` is
        whether NaN is a missing value in a float column, otherwise it is ``"NaN"``.
        """
        cdef:
            Py_ssize_t i, start
            list out = []
        for i in range(col.length):
            start = self.pos
            self.write_label(col, i, nan_is_missing)
            self.reserve(3)
            if self.buf[start] == b'"':
                self.put(b":")
                out.append(PyBytes_FromStringAndSize(
                    self.buf + start, self.pos - start
                ))
            else:
                self.put(b'"')
                self.put(b":")
                out.append(
                    b'"' + PyBytes_FromStringAndSize(
                        self.buf + start, self.pos - start
                    )
                )
            self.pos = start
        return out

    cdef int write_label(
        self, Column col, Py_ssize_t i, bint nan_is_missing
    ) except -1:
        cdef object obj
        if col.mask != NULL and col.mask[i]:
            return self.write_null()
        if col.kind == K_OBJECT:
            obj = <object>col.objs[i]
            if checknull(obj):
                return self.write_null()
            if isinstance(obj, (np.datetime64, np.timedelta64)):
                return self.write_datetime64(obj)
            if (
                (PyDate_Check(obj) or PyDelta_Check(obj))
                and not isinstance(obj, (_Timestamp, _Timedelta))
                and hasattr(obj, "_value")
            ):
                return self.write_value_label(obj)
            if PyDate_Check(obj) or PyDelta_Check(obj):
                return self.write_object(obj, 0)
        elif col.kind == K_BOOL:
            obj = col.data[i] != 0
        elif col.kind == K_FLOAT64:
            obj = (<const double*>col.data)[i]
            if obj != obj:
                return self.write_null() if nan_is_missing else self.write_str("NaN")
        elif col.kind == K_FLOAT32:
            obj = np.float32((<const float*>col.data)[i])
            if obj != obj:
                return self.write_null() if nan_is_missing else self.write_str("NaN")
        else:
            return self.write_cell(col, i)
        return self.write_str(str(obj))

    cdef int write_value_label(self, object obj) except -1:
        """
        A label of a ``datetime.date`` or ``datetime.timedelta`` subclass with a
        ``_value`` attribute, which is used like the one of a Timestamp.
        """
        cdef int64_t value = _value_as_ns(obj)
        if value == NPY_DATETIME_NAT:
            return self.write_null()
        if not self.iso_dates:
            self.reserve(32)
            return self.write_epoch(value, NPY_FR_ns, PyDelta_Check(obj))
        if PyDelta_Check(obj):
            return self.write_timedelta(value, NPY_FR_ns)
        return self.write_pydatetime(obj)

    # -- documents -----------------------------------------------------

    @cython.boundscheck(False)
    @cython.wraparound(False)
    cdef int _records(
        self, list columns, list keys, list labels, Py_ssize_t nrows, bint lines
    ) except -1:
        cdef:
            Py_ssize_t i, j, ncols = len(columns)
            Column col
        _check_lengths(columns, labels, nrows)
        if not lines:
            self.append(b"{" if labels is not None else b"[", 1)
        for i in range(nrows):
            if i:
                self.append(b"\n" if lines else b",", 1)
            if labels is not None:
                self.append_bytes(<bytes>labels[i])
            self.append(b"{", 1)
            for j in range(ncols):
                if j:
                    self.append(b",", 1)
                self.append_bytes(<bytes>keys[j])
                col = <Column>columns[j]
                self.write_cell(col, i)
            self.append(b"}", 1)
        if lines:
            return self.append(b"\n", 1)
        return self.append(b"}" if labels is not None else b"]", 1)

    def records(
        self, list columns, list keys, Py_ssize_t nrows, list labels=None,
        bint lines=False,
    ):
        """
        ``[{key: value, ...}, ...]``, or ``{label: {key: value, ...}, ...}``
        when ``labels`` is given (``orient="index"``).

        With ``lines``, which excludes ``labels`` and ``indent``, one
        ``{key: value, ...}`` per line.
        """
        self.pos = 0
        self._records(columns, keys, labels, nrows, lines)
        return self.getvalue()

    def table(self, dict schema, list columns, list keys, Py_ssize_t nrows):
        """``{"schema": {...}, "data": [{key: value, ...}, ...]}``"""
        self.pos = 0
        self.append(b'{"schema":', 10)
        self.write_object(schema, 0)
        self.append(b',"data":', 8)
        self._records(columns, keys, None, nrows, False)
        self.append(b"}", 1)
        return self.getvalue()

    @cython.boundscheck(False)
    @cython.wraparound(False)
    def columns(self, list columns, list keys, list labels):
        """``{key: {label: value, ...}, ...}``"""
        cdef:
            Py_ssize_t i, j, ncols = len(columns), nrows = len(labels)
            Column col
        _check_lengths(columns, labels, nrows)
        self.pos = 0
        self.append(b"{", 1)
        for j in range(ncols):
            if j:
                self.append(b",", 1)
            self.append_bytes(<bytes>keys[j])
            self.append(b"{", 1)
            col = <Column>columns[j]
            for i in range(nrows):
                if i:
                    self.append(b",", 1)
                self.append_bytes(<bytes>labels[i])
                self.write_cell(col, i)
            self.append(b"}", 1)
        self.append(b"}", 1)
        return self.getvalue()

    cdef int _rows(self, list columns, Py_ssize_t nrows) except -1:
        cdef:
            Py_ssize_t i, j, ncols = len(columns)
            Column col
        _check_lengths(columns, None, nrows)
        self.append(b"[", 1)
        for i in range(nrows):
            if i:
                self.append(b",", 1)
            self.append(b"[", 1)
            for j in range(ncols):
                if j:
                    self.append(b",", 1)
                col = <Column>columns[j]
                self.write_cell(col, i)
            self.append(b"]", 1)
        return self.append(b"]", 1)

    cdef int _array(self, Column col) except -1:
        cdef Py_ssize_t i
        self.append(b"[", 1)
        for i in range(col.length):
            if i:
                self.append(b",", 1)
            self.write_cell(col, i)
        return self.append(b"]", 1)

    def values(self, list columns, Py_ssize_t nrows):
        """``[[value, ...], ...]``"""
        self.pos = 0
        self._rows(columns, nrows)
        return self.getvalue()

    def split(self, Column names, Column index, list columns, Py_ssize_t nrows):
        """``{"columns": [...], "index": [...], "data": [[...], ...]}``"""
        self.pos = 0
        self.append(b'{"columns":', 11)
        self._array(names)
        if index is not None:
            self.append(b',"index":', 9)
            self._array(index)
        self.append(b',"data":', 8)
        self._rows(columns, nrows)
        self.append(b"}", 1)
        return self.getvalue()

    def array(self, Column col):
        """``[value, ...]``"""
        self.pos = 0
        self._array(col)
        return self.getvalue()

    def mapping(self, list labels, Column col):
        """``{label: value, ...}``"""
        cdef Py_ssize_t i
        if len(labels) != col.length:
            raise ValueError("labels must have one entry per value")
        self.pos = 0
        self.append(b"{", 1)
        for i in range(col.length):
            if i:
                self.append(b",", 1)
            self.append_bytes(<bytes>labels[i])
            self.write_cell(col, i)
        self.append(b"}", 1)
        return self.getvalue()

    def series_split(self, object name, Column index, Column values):
        """``{"name": name, "index": [...], "data": [...]}``"""
        self.pos = 0
        self.append(b'{"name":', 8)
        self.write_object(name, 0)
        if index is not None:
            self.append(b',"index":', 9)
            self._array(index)
        self.append(b',"data":', 8)
        self._array(values)
        self.append(b"}", 1)
        return self.getvalue()


cdef inline char* _write_u_escape(char* w, uint32_t c) noexcept:
    w[0] = b"\\"
    w[1] = b"u"
    w[2] = HEX_DIGITS[(c >> 12) & 0xF]
    w[3] = HEX_DIGITS[(c >> 8) & 0xF]
    w[4] = HEX_DIGITS[(c >> 4) & 0xF]
    w[5] = HEX_DIGITS[c & 0xF]
    return w + 6


cdef int _check_lengths(list columns, list labels, Py_ssize_t nrows) except -1:
    cdef Column col
    for col in columns:
        if col.length != nrows:
            raise ValueError("all columns must have one entry per row")
    if labels is not None and len(labels) != nrows:
        raise ValueError("labels must have one entry per row")
    return 0
