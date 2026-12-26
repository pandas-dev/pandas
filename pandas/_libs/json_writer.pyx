"""
Write DataFrame columns as JSON text, without a third-party JSON library.
"""
cimport cython
from cython cimport Py_ssize_t

from decimal import Decimal

import numpy as np

cimport numpy as cnp
from cpython.bytes cimport PyBytes_FromStringAndSize
from cpython.datetime cimport (
    PyDate_Check,
    PyDateTime_Check,
    PyDelta_Check,
    PyTime_Check,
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
from libc.math cimport isfinite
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
    pandas_datetime_to_datetimestruct,
    pandas_timedelta_to_timedeltastruct,
    pandas_timedeltastruct,
    pydate_to_dt64,
    pydatetime_to_dt64,
)
from pandas._libs.tslibs.timedeltas cimport _Timedelta
from pandas._libs.tslibs.timestamps cimport _Timestamp
from pandas._libs.tslibs.util cimport (
    is_array,
    is_bool_object,
    is_complex_object,
    is_float_object,
    is_integer_object,
)

from pandas._libs.interval import Interval
from pandas._libs.tslibs import (
    OutOfBoundsDatetime,
    OutOfBoundsTimedelta,
    Timedelta,
    Timestamp,
)

from pandas.core.dtypes.generic import (
    ABCDataFrame,
    ABCIndex,
    ABCSeries,
)

cnp.import_array()
import_datetime()
import_pandas_datetime()


cdef extern from "pandas/json_number.h" namespace "pandas_json":
    char* write_uint64(uint64_t value, char* out) noexcept nogil
    char* write_double_shortest(
        double value, bint is_float32, char* out
    ) noexcept nogil


cdef extern from "Python.h":
    PyObject* PyList_GET_ITEM(object, Py_ssize_t)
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

cdef const char* HEX_DIGITS = b"0123456789abcdef"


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
    return write_uint64(value, out) - out


cdef inline Py_ssize_t _write_int64(char* out, int64_t value) noexcept nogil:
    if value < 0:
        out[0] = b"-"
        return 1 + _write_uint64(out + 1, <uint64_t>0 - <uint64_t>value)
    return _write_uint64(out, <uint64_t>value)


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


cdef int64_t _timedelta_to_us(timedelta td) except? -1:
    # int64 microseconds hold 106_751_991 days
    if not -106_751_991 < td.days < 106_751_991:
        raise OutOfBoundsTimedelta(
            f"{td!r} does not fit in int64 with unit='us'"
        )
    return (td.days * 86_400 + <int64_t>td.seconds) * 1_000_000 + td.microseconds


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
        # For each byte of UTF-8 input: 0 to copy it, b"x" if it starts a
        # multi-byte character that is written as \u escapes, otherwise the
        # character written after a backslash (b"u" for the \u00XX form).
        char escapes[256]
        bint iso_dates
        NPY_DATETIMEUNIT date_unit
        object default_handler
        # Called with this writer and a pandas object or an array stored inside an
        # object column, to write the latter
        object nested
        Py_ssize_t indent
        int depth

    def __cinit__(
        self, bint force_ascii=True, bint iso_dates=True,
        str date_unit="ms", object default_handler=None, object nested=None,
        Py_ssize_t indent=0,
    ):
        self.cap = 1 << 16
        self.buf = <char*>PyMem_Malloc(self.cap)
        if self.buf == NULL:
            raise MemoryError
        self.pos = 0
        self.force_ascii = force_ascii
        memset(self.escapes, b"u", 32)
        memset(self.escapes + 32, 0, 96)
        memset(self.escapes + 128, b"x" if force_ascii else 0, 128)
        for c, escape in zip(b'\b\f\n\r\t"\\/', b'bfnrt"\\/'):
            self.escapes[<int>c] = escape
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

    def getvalue(self) -> str:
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

    cdef inline int write_bool(self, bint value) except -1:
        self.reserve(5)
        if value:
            memcpy(self.buf + self.pos, b"true", 4)
            self.pos += 4
        else:
            memcpy(self.buf + self.pos, b"false", 5)
            self.pos += 5
        return 0

    cdef inline int write_float(self, double value, bint is_float32) except -1:
        if not isfinite(value):
            return self.write_null()
        self.reserve(48)
        self.pos = (
            write_double_shortest(value, is_float32, self.buf + self.pos) - self.buf
        )
        return 0

    cdef int write_datetime(
        self, int64_t value, NPY_DATETIMEUNIT unit, bint utc
    ) except -1:
        if value == NPY_DATETIME_NAT:
            return self.write_null()
        if not self.iso_dates:
            return self.write_epoch(value, unit, False)
        self.reserve(64)
        self.pos += _write_iso_datetime(
            self.buf + self.pos, value, unit, self.date_unit, utc
        )
        return 0

    cdef int write_timedelta(self, int64_t value, NPY_DATETIMEUNIT unit) except -1:
        if value == NPY_DATETIME_NAT:
            return self.write_null()
        if not self.iso_dates:
            return self.write_epoch(value, unit, True)
        self.reserve(64)
        self.pos += _write_iso_duration(self.buf + self.pos, value, unit)
        return 0

    cdef int write_epoch(
        self, int64_t value, NPY_DATETIMEUNIT unit, bint is_timedelta
    ) except -1:
        cdef int64_t a = _per_second(unit), b = _per_second(self.date_unit)
        if a > b:
            value //= a // b
        elif -(INT64_MAX // (b // a)) <= value <= INT64_MAX // (b // a):
            value *= b // a
        else:
            error = OutOfBoundsTimedelta if is_timedelta else OutOfBoundsDatetime
            raise error("Value is out of bounds for the requested date_unit")
        self.reserve(20)
        self.pos += _write_int64(self.buf + self.pos, value)
        return 0

    cdef int write_cell(self, Column col, Py_ssize_t i) except -1:
        if col.mask != NULL and col.mask[i]:
            return self.write_null()
        if col.kind == K_INT64:
            self.reserve(20)
            self.pos += _write_int64(self.buf + self.pos, (<const int64_t*>col.data)[i])
        elif col.kind == K_UINT64:
            self.reserve(20)
            self.pos += _write_uint64(
                self.buf + self.pos, (<const uint64_t*>col.data)[i]
            )
        elif col.kind == K_FLOAT64:
            self.write_float((<const double*>col.data)[i], False)
        elif col.kind == K_FLOAT32:
            self.write_float((<const float*>col.data)[i], True)
        elif col.kind == K_BOOL:
            self.write_bool(col.data[i])
        elif col.kind == K_DATETIME:
            self.write_datetime((<const int64_t*>col.data)[i], col.unit, col.utc)
        elif col.kind == K_TIMEDELTA:
            self.write_timedelta((<const int64_t*>col.data)[i], col.unit)
        elif col.kind == K_UTF8:
            self.write_utf8(
                <const unsigned char*>col.data + col.offsets[i],
                col.offsets[i + 1] - col.offsets[i],
            )
        else:
            self.write_object(<object>col.objs[i])
        return 0

    cdef int write_pydatetime(self, object obj) except -1:
        """Timezone-aware values are written in UTC."""
        cdef:
            npy_datetimestruct dts
            int64_t value
            object offset
        if not PyDateTime_Check(obj):
            return self.write_datetime(
                pydate_to_dt64(obj, &dts, NPY_FR_s), NPY_FR_s, False
            )
        value = pydatetime_to_dt64(obj, &dts, NPY_FR_us)
        offset = obj.utcoffset()
        if offset is not None:
            value -= _timedelta_to_us(offset)
        return self.write_datetime(value, NPY_FR_us, offset is not None)

    cdef int write_object(self, object obj) except -1:
        if isinstance(obj, str):
            return self.write_str(<str>obj)
        if obj is None or obj is C_NA or obj is c_NaT:
            return self.write_null()
        if isinstance(obj, bool):
            return self.write_bool(obj)
        if isinstance(obj, float):
            return self.write_float(obj, False)
        if isinstance(obj, int):
            if -INT64_MAX <= obj <= INT64_MAX:
                self.reserve(24)
                self.pos += _write_int64(self.buf + self.pos, obj)
                return 0
            return self.append_bytes(str(int(obj)).encode("ascii"))
        if isinstance(obj, (dict, list, tuple)):
            return self.write_container(obj)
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
            return self.write_timedelta(_timedelta_to_us(obj), NPY_FR_us)
        if PyTime_Check(obj):
            return self.write_str(obj.isoformat())
        if isinstance(obj, bytes):
            return self.write_str(obj.decode("utf-8"))
        # NumPy scalars. np.float64 is a float, and is written above.
        if is_float_object(obj):
            return self.write_float(obj, obj.itemsize < 8)
        if is_integer_object(obj) or is_bool_object(obj):
            return self.write_object(obj.item())
        if cnp.is_datetime64_object(obj):
            return self.write_object(Timestamp(obj))
        if cnp.is_timedelta64_object(obj):
            return self.write_object(Timedelta(obj))
        if isinstance(obj, Decimal):
            if obj != obj:
                return self.write_null()
            return self.write_str(format(obj, "f"))
        return self.write_container(obj)

    cdef int write_container(self, object obj) except -1:
        # not decreased when an exception is raised, the writer is not used after it
        self.depth += 1
        if self.depth > 1024:
            raise ValueError(
                "Unable to serialize object to JSON: encountered an "
                "unsupported object type; convert the column to a supported "
                "type (e.g. str) before calling to_json."
            )
        if isinstance(obj, dict):
            self.write_dict(<dict>obj)
        elif isinstance(obj, (list, tuple, set, frozenset)):
            self.write_sequence(obj)
        elif is_array(obj) and obj.ndim and (
            obj.dtype.kind in "biuO" or obj.dtype == np.float64
        ):
            self.write_sequence(obj.tolist())
        elif isinstance(obj, (np.ndarray, ABCSeries, ABCIndex, ABCDataFrame)):
            self.nested(self, obj)
        else:
            self.write_unknown(obj)
        self.depth -= 1
        return 0

    cdef int write_unknown(self, object obj) except -1:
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
            return self.write_dict(result)
        if self.default_handler is not None:
            return self.write_object(self.default_handler(obj))
        if is_complex_object(obj):
            return self.write_dict({"imag": obj.imag, "real": obj.real})
        if isinstance(obj, Interval):
            return self.write_dict(
                {"left": obj.left, "right": obj.right, "closed": obj.closed}
            )
        raise TypeError(f"{type(obj).__name__} is not JSON serializable")

    cdef int write_dict(self, dict obj) except -1:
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
            self.write_object(value)
        return self.append(b"}", 1)

    cdef int write_sequence(self, object obj) except -1:
        cdef bint first = True
        self.append(b"[", 1)
        for value in obj:
            if not first:
                self.append(b",", 1)
            first = False
            self.write_object(value)
        return self.append(b"]", 1)

    # -- keys ----------------------------------------------------------

    def keys(self, Column col, str missing="nan"):
        """
        Each value of ``col`` as an object key followed by ``:``, as bytes.

        Datetimes and timedeltas are written as they are as values, and everything
        else as ``str(value)``. ``missing`` is the key for a masked value, and for
        NaT in a datetime or timedelta column.
        """
        cdef:
            Py_ssize_t i, start, end = self.pos
            list out = []
        for i in range(col.length):
            # write the key at the end of the document, copy it, and remove it
            start = end
            self.append(b'"', 1)
            self.write_label(col, i, missing)
            if self.buf[end + 1] == b'"':
                start += 1
            else:
                # a number
                self.append(b'"', 1)
            self.append(b":", 1)
            out.append(
                PyBytes_FromStringAndSize(self.buf + start, self.pos - start)
            )
            self.pos = end
        return out

    cdef int write_label(self, Column col, Py_ssize_t i, str missing) except -1:
        cdef object obj
        if (col.mask != NULL and col.mask[i]) or (
            col.kind in (K_DATETIME, K_TIMEDELTA)
            and (<const int64_t*>col.data)[i] == NPY_DATETIME_NAT
        ):
            return self.write_str(missing)
        if col.kind == K_OBJECT:
            obj = <object>col.objs[i]
            if not checknull(obj) and (
                PyDate_Check(obj)
                or PyDelta_Check(obj)
                or cnp.is_datetime64_object(obj)
                or cnp.is_timedelta64_object(obj)
            ):
                return self.write_object(obj)
        elif col.kind == K_FLOAT64:
            obj = (<const double*>col.data)[i]
        elif col.kind in (K_BOOL, K_FLOAT32):
            obj = col.values[i]
        else:
            return self.write_cell(col, i)
        return self.write_str(str(obj))

    # -- documents, see pandas/io/json/_writer.py ----------------------

    def raw(self, bytes text):
        self.append_bytes(text)

    def value(self, object obj):
        self.write_object(obj)

    @cython.boundscheck(False)
    @cython.wraparound(False)
    def column(self, Column col, list labels=None, bint lines=False):
        """
        ``[value,...]``, or ``{label:value,...}`` with ``labels``. With ``lines``,
        one value per line.
        """
        cdef Py_ssize_t i
        if labels is not None and len(labels) != col.length:
            raise ValueError("labels must have one entry per value")
        if not lines:
            self.append(b"[" if labels is None else b"{", 1)
        for i in range(col.length):
            if i:
                self.append(b"\n" if lines else b",", 1)
            if labels is not None:
                self.append_bytes(<bytes>labels[i])
            self.write_cell(col, i)
        self.append(b"\n" if lines else b"]" if labels is None else b"}", 1)

    @cython.boundscheck(False)
    @cython.wraparound(False)
    def rows(
        self, list columns, Py_ssize_t nrows, list keys=None, list labels=None,
        bint lines=False,
    ):
        """
        ``[value,...],...``, or ``{key:value,...},...`` with ``keys``. With
        ``labels``, ``label:`` is before each row. With ``lines``, the rows are
        separated by newlines.
        """
        cdef:
            Py_ssize_t i, j, ncols = len(columns)
            Column col
            bint has_keys = keys is not None
            char separator = b"\n" if lines else b","
            char opening = b"{" if has_keys else b"["
            char closing = b"}" if has_keys else b"]"
        for col in columns:
            if col.length != nrows:
                raise ValueError("all columns must have one entry per row")
        if has_keys and len(keys) != ncols:
            raise ValueError("keys must have one entry per column")
        if labels is not None and len(labels) != nrows:
            raise ValueError("labels must have one entry per row")
        for i in range(nrows):
            self.reserve(2)
            if i:
                self.put(separator)
            if labels is not None:
                self.append_bytes(<bytes>labels[i])
                self.reserve(1)
            self.put(opening)
            for j in range(ncols):
                if j:
                    self.append(b",", 1)
                if has_keys:
                    self.append_bytes(<bytes>keys[j])
                self.write_cell(<Column>PyList_GET_ITEM(columns, j), i)
            self.reserve(1)
            self.put(closing)


cdef inline char* _write_u_escape(char* w, uint32_t c) noexcept:
    w[0] = b"\\"
    w[1] = b"u"
    w[2] = HEX_DIGITS[(c >> 12) & 0xF]
    w[3] = HEX_DIGITS[(c >> 8) & 0xF]
    w[4] = HEX_DIGITS[(c >> 4) & 0xF]
    w[5] = HEX_DIGITS[c & 0xF]
    return w + 6
