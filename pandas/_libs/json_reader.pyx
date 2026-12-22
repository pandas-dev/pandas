"""
Parse JSON text into DataFrame columns with yyjson, without creating a Python
object per value.
"""
cimport cython
from cython cimport Py_ssize_t

import numpy as np

cimport numpy as cnp
from cpython.bytes cimport PyBytes_FromStringAndSize
from cpython.mem cimport (
    PyMem_Free,
    PyMem_Malloc,
)
from cpython.unicode cimport PyUnicode_DecodeUTF8
from libc.math cimport (
    INFINITY,
    pow,
)
from libc.stdint cimport (
    INT64_MAX,
    UINT64_MAX,
    int64_t,
    uint8_t,
    uint32_t,
    uint64_t,
)
from libc.string cimport (
    memcmp,
    memcpy,
)
from numpy cimport ndarray

cnp.import_array()


cdef extern from "Python.h":
    const char* PyUnicode_AsUTF8AndSize(object s, Py_ssize_t* size) except NULL


cdef extern from "yyjson.h" nogil:
    ctypedef struct yyjson_doc:
        pass
    ctypedef struct yyjson_val:
        pass
    ctypedef uint32_t yyjson_read_flag
    ctypedef uint32_t yyjson_read_code
    ctypedef struct yyjson_read_err:
        yyjson_read_code code
        const char* msg
        size_t pos
    ctypedef struct yyjson_alc:
        pass
    ctypedef struct yyjson_arr_iter:
        pass
    ctypedef struct yyjson_obj_iter:
        pass

    const yyjson_read_flag YYJSON_READ_ALLOW_INVALID_UNICODE
    const yyjson_read_flag YYJSON_READ_BIGNUM_AS_RAW
    const yyjson_read_flag YYJSON_READ_NUMBER_AS_RAW
    const uint8_t YYJSON_TYPE_RAW
    const uint8_t YYJSON_TYPE_NULL
    const uint8_t YYJSON_TYPE_BOOL
    const uint8_t YYJSON_TYPE_NUM
    const uint8_t YYJSON_TYPE_STR
    const uint8_t YYJSON_TYPE_ARR
    const uint8_t YYJSON_TYPE_OBJ
    const uint8_t YYJSON_SUBTYPE_UINT
    const uint8_t YYJSON_SUBTYPE_SINT
    const uint8_t YYJSON_SUBTYPE_REAL

    yyjson_doc* yyjson_read_opts(
        char* dat, size_t len, yyjson_read_flag flg, const yyjson_alc* alc,
        yyjson_read_err* err,
    )
    yyjson_val* yyjson_doc_get_root(yyjson_doc* doc)
    void yyjson_doc_free(yyjson_doc* doc)
    uint8_t yyjson_get_type(yyjson_val* val)
    uint8_t yyjson_get_subtype(yyjson_val* val)
    bint yyjson_is_true(yyjson_val* val)
    uint64_t yyjson_get_uint(yyjson_val* val)
    int64_t yyjson_get_sint(yyjson_val* val)
    double yyjson_get_real(yyjson_val* val)
    const char* yyjson_get_str(yyjson_val* val)
    const char* yyjson_get_raw(yyjson_val* val)
    size_t yyjson_get_len(yyjson_val* val)
    size_t yyjson_arr_size(yyjson_val* arr)
    size_t yyjson_obj_size(yyjson_val* obj)
    bint yyjson_arr_iter_init(yyjson_val* arr, yyjson_arr_iter* iter)
    yyjson_val* yyjson_arr_iter_next(yyjson_arr_iter* iter)
    bint yyjson_obj_iter_init(yyjson_val* obj, yyjson_obj_iter* iter)
    yyjson_val* yyjson_obj_iter_next(yyjson_obj_iter* iter)
    yyjson_val* yyjson_obj_iter_get_val(yyjson_val* key)


class Unsupported(Exception):
    """
    The document has a shape the ``parse_*`` functions do not handle; use
    ``Document.to_python``.
    """


# ----------------------------------------------------------------------
# Python objects, for values that cannot go into a typed column

cdef enum:
    # Values nested deeper are an error; converting them is recursive.
    MAX_DEPTH = 1024


cdef inline bint _is_integer(const char* text, size_t n) noexcept nogil:
    cdef size_t i
    for i in range(n):
        if text[i] == b"." or text[i] == b"e" or text[i] == b"E":
            return False
    return True


cdef double[16] _NEGATIVE_POWERS
_NEGATIVE_POWERS[:] = [
    1.0, 0.1, 0.01, 0.001, 0.0001, 0.00001, 0.000001, 0.0000001, 0.00000001,
    0.000000001, 0.0000000001, 0.00000000001, 0.000000000001, 0.0000000000001,
    0.00000000000001, 0.000000000000001,
]


cdef double _imprecise_float(str text):
    """
    A number with a fraction or an exponent for ``precise_float=False``, which
    is not always the closest float.
    """
    cdef:
        const char* s
        Py_ssize_t n, i = 0
        bint negative
        uint64_t integer = 0, limit = UINT64_MAX
        double fraction = 0, exponent = 0, result
        int decimals = 0, digit, exponent_sign = 1
    s = PyUnicode_AsUTF8AndSize(text, &n)
    negative = s[0] == b"-"
    if negative:
        i = 1
        limit = <uint64_t>INT64_MAX + 1
    while i < n and b"0" <= s[i] <= b"9":
        digit = s[i] - 48
        if integer > (limit - digit) // 10:
            # the integer part does not fit into 64 bits
            return float(text)
        integer = integer * 10 + digit
        i += 1
    if i < n and s[i] == b".":
        i += 1
        while i < n and b"0" <= s[i] <= b"9":
            if decimals < 15:
                fraction = fraction * 10.0 + (s[i] - 48)
                decimals += 1
            i += 1
    result = <double>integer + fraction * _NEGATIVE_POWERS[decimals]
    if negative:
        result = -result
    if i < n:
        i += 1
        if s[i] == b"-" or s[i] == b"+":
            exponent_sign = -1 if s[i] == b"-" else 1
            i += 1
        while i < n:
            exponent = exponent * 10.0 + (s[i] - 48)
            i += 1
        result = result * pow(10.0, exponent * exponent_sign)
    return result


cdef object _raw_number(yyjson_val* val, bint precise_float):
    cdef:
        const char* raw = yyjson_get_raw(val)
        size_t n = yyjson_get_len(val)
        str text = PyUnicode_DecodeUTF8(raw, n, NULL)
    if _is_integer(raw, n):
        return int(text)
    if precise_float:
        return float(text)
    return _imprecise_float(text)


cdef object _to_python(yyjson_val* val, int depth, bint precise_float=True):
    """
    ``depth`` is the number of arrays and objects around ``val``.
    """
    cdef:
        uint8_t typ = yyjson_get_type(val), sub
        yyjson_arr_iter ait
        yyjson_obj_iter oit
        yyjson_val* item
        yyjson_val* key
        list out_list
        dict out_dict
    if typ == YYJSON_TYPE_STR:
        return PyUnicode_DecodeUTF8(
            yyjson_get_str(val), yyjson_get_len(val), "surrogatepass"
        )
    if typ == YYJSON_TYPE_NUM:
        sub = yyjson_get_subtype(val)
        if sub == YYJSON_SUBTYPE_SINT:
            return yyjson_get_sint(val)
        if sub == YYJSON_SUBTYPE_UINT:
            return yyjson_get_uint(val)
        return yyjson_get_real(val)
    if typ == YYJSON_TYPE_NULL:
        return None
    if typ == YYJSON_TYPE_BOOL:
        return bool(yyjson_is_true(val))
    if typ == YYJSON_TYPE_RAW:
        return _raw_number(val, precise_float)
    if depth >= MAX_DEPTH:
        raise ValueError("Reached object decoding depth limit")
    if typ == YYJSON_TYPE_ARR:
        out_list = []
        yyjson_arr_iter_init(val, &ait)
        item = yyjson_arr_iter_next(&ait)
        while item != NULL:
            out_list.append(_to_python(item, depth + 1, precise_float))
            item = yyjson_arr_iter_next(&ait)
        return out_list
    if typ == YYJSON_TYPE_OBJ:
        out_dict = {}
        yyjson_obj_iter_init(val, &oit)
        key = yyjson_obj_iter_next(&oit)
        while key != NULL:
            out_dict[_to_python(key, depth + 1)] = _to_python(
                yyjson_obj_iter_get_val(key), depth + 1, precise_float
            )
            key = yyjson_obj_iter_next(&oit)
        return out_dict
    raise ValueError("unexpected JSON value")


# ----------------------------------------------------------------------
# Typed columns

cdef enum:
    F_NULL = 1
    F_BOOL = 2
    F_INT = 4
    F_BIGUINT = 8
    F_REAL = 16
    F_STR = 32
    F_OTHER = 64


@cython.boundscheck(False)
@cython.wraparound(False)
cdef object _build_column(yyjson_val** vals, Py_ssize_t n, bint arrow_strings):
    """
    One column from ``n`` parsed values (NULL for a missing value), typed the
    way pandas infers a column from the equivalent Python objects.

    Returns an ndarray, or for strings with ``arrow_strings`` a tuple
    ``(data, offsets, validity, null_count)`` of Arrow large_string buffers.
    """
    cdef:
        Py_ssize_t i, total = 0, nulls = 0
        int flags = 0
        uint8_t typ, sub
        yyjson_val* v
        ndarray out
        int64_t* ip
        double* dp
        uint8_t* bp
        int64_t* offsets
        char* data
        uint8_t* validity
        size_t length

    for i in range(n):
        v = vals[i]
        if v == NULL:
            flags |= F_NULL
            continue
        typ = yyjson_get_type(v)
        if typ == YYJSON_TYPE_NUM:
            sub = yyjson_get_subtype(v)
            if sub == YYJSON_SUBTYPE_REAL:
                flags |= F_REAL
            elif (
                sub == YYJSON_SUBTYPE_UINT
                and yyjson_get_uint(v) > <uint64_t>INT64_MAX
            ):
                flags |= F_BIGUINT
            else:
                flags |= F_INT
        elif typ == YYJSON_TYPE_STR:
            flags |= F_STR
            total += yyjson_get_len(v)
        elif typ == YYJSON_TYPE_NULL:
            flags |= F_NULL
        elif typ == YYJSON_TYPE_BOOL:
            flags |= F_BOOL
        elif typ == YYJSON_TYPE_RAW:
            if _is_integer(yyjson_get_raw(v), yyjson_get_len(v)):
                # does not fit into 64 bits
                raise Unsupported
            # too large for a float
            flags |= F_REAL
        else:
            flags |= F_OTHER

    if flags & F_BIGUINT and flags & ~(F_BIGUINT | F_INT):
        raise Unsupported

    if flags == F_INT:
        out = np.empty(n, dtype=np.int64)
        ip = <int64_t*>out.data
        for i in range(n):
            ip[i] = yyjson_get_sint(vals[i])
        return out

    if flags and (flags & ~(F_INT | F_REAL | F_NULL)) == 0 and flags != F_NULL:
        out = np.empty(n, dtype=np.float64)
        dp = <double*>out.data
        for i in range(n):
            v = vals[i]
            if v == NULL or yyjson_get_type(v) == YYJSON_TYPE_NULL:
                dp[i] = np.nan
            elif yyjson_get_type(v) == YYJSON_TYPE_RAW:
                dp[i] = -INFINITY if yyjson_get_raw(v)[0] == b"-" else INFINITY
            elif yyjson_get_subtype(v) == YYJSON_SUBTYPE_REAL:
                dp[i] = yyjson_get_real(v)
            else:
                dp[i] = <double>yyjson_get_sint(v)
        return out

    if flags == F_BIGUINT or flags == (F_BIGUINT | F_INT):
        out = np.empty(n, dtype=np.uint64)
        for i in range(n):
            if yyjson_get_subtype(vals[i]) == YYJSON_SUBTYPE_SINT:
                # A negative value next to values above INT64_MAX.
                return _object_column(vals, n)
            (<uint64_t*>out.data)[i] = yyjson_get_uint(vals[i])
        return out

    if flags == F_BOOL:
        out = np.empty(n, dtype=np.bool_)
        bp = <uint8_t*>out.data
        for i in range(n):
            bp[i] = yyjson_is_true(vals[i])
        return out

    if arrow_strings and (flags | F_NULL) == (F_STR | F_NULL):
        data_arr = np.empty(total, dtype=np.uint8)
        offsets_arr = np.empty(n + 1, dtype=np.int64)
        validity_arr = np.zeros((n + 7) // 8, dtype=np.uint8)
        data = <char*>(<ndarray>data_arr).data
        offsets = <int64_t*>(<ndarray>offsets_arr).data
        validity = <uint8_t*>(<ndarray>validity_arr).data
        total = 0
        for i in range(n):
            offsets[i] = total
            v = vals[i]
            if v == NULL or yyjson_get_type(v) != YYJSON_TYPE_STR:
                nulls += 1
                continue
            length = yyjson_get_len(v)
            memcpy(data + total, yyjson_get_str(v), length)
            total += length
            validity[i >> 3] |= <uint8_t>(1 << (i & 7))
        offsets[n] = total
        return (data_arr, offsets_arr, validity_arr, nulls)

    return _object_column(vals, n)


cdef ndarray _object_column(yyjson_val** vals, Py_ssize_t n):
    cdef:
        Py_ssize_t i
        ndarray out = np.empty(n, dtype=object)
        object[:] op = out
    for i in range(n):
        op[i] = None if vals[i] == NULL else _to_python(vals[i], 2)
    return out


# ----------------------------------------------------------------------
# Documents

@cython.final
cdef class Document:
    """
    Parsed JSON text.
    """
    cdef:
        yyjson_doc* doc
        bint precise_float
        # Whether a string may contain a lone surrogate
        bint surrogates

    def __cinit__(self, str text, bint precise_float=True):
        cdef:
            Py_ssize_t size
            const char* data = PyUnicode_AsUTF8AndSize(text, &size)
            yyjson_read_err err
            yyjson_read_flag flags = YYJSON_READ_BIGNUM_AS_RAW
            bytes repaired
        if not precise_float:
            flags |= YYJSON_READ_NUMBER_AS_RAW
        self.precise_float = precise_float
        self.surrogates = False
        with nogil:
            self.doc = yyjson_read_opts(<char*>data, size, flags, NULL, &err)
        if self.doc != NULL:
            return

        repaired, self.surrogates = _repair(data, size, precise_float)
        if repaired == data[:size]:
            raise ValueError(f"{err.msg.decode()} at position {err.pos}")
        data = repaired
        size = len(repaired)
        if self.surrogates:
            flags |= YYJSON_READ_ALLOW_INVALID_UNICODE
        with nogil:
            self.doc = yyjson_read_opts(<char*>data, size, flags, NULL, &err)
        if self.doc == NULL:
            # the position is one in the repaired text
            raise ValueError(err.msg.decode())

    def __dealloc__(self):
        if self.doc != NULL:
            yyjson_doc_free(self.doc)

    cdef yyjson_val* root(self):
        return yyjson_doc_get_root(self.doc)

    @property
    def is_array(self) -> bool:
        return yyjson_get_type(self.root()) == YYJSON_TYPE_ARR

    def to_python(self):
        """
        The document as Python objects.
        """
        return _to_python(self.root(), 0, self.precise_float)


cdef inline bint _is_digit(char c) noexcept nogil:
    return b"0" <= c <= b"9"


cdef inline bint _is_space(char c) noexcept nogil:
    return c == b" " or c == b"\t" or c == b"\n" or c == b"\r"


cdef inline char _hex_digit(int digit) noexcept nogil:
    # 48 is "0", 97 is "a"
    return <char>(48 + digit if digit < 10 else 97 + digit - 10)


cdef int _hex4(const char* s) noexcept nogil:
    """The value of four hexadecimal digits, or -1."""
    cdef:
        int i, value = 0
        char c
    for i in range(4):
        c = s[i]
        if b"0" <= c <= b"9":
            value = value * 16 + (c - 48)
        elif b"a" <= c <= b"f":
            value = value * 16 + (c - 97) + 10
        elif b"A" <= c <= b"F":
            value = value * 16 + (c - 65) + 10
        else:
            return -1
    return value


@cython.boundscheck(False)
@cython.wraparound(False)
cdef tuple _repair(const char* s, Py_ssize_t n, bint precise_float):
    """
    Rewrite JSON that is accepted although it is not valid as valid JSON.

    This is only called for text yyjson rejects. Anything that remains invalid is
    copied, such that parsing the result raises.

    - ``NaN`` is read as null, and ``Infinity`` as a float.
    - Numbers can have leading zeros, and no digits after ``-``, ``.`` or ``e``, but
      need a digit somewhere before ``e`` unless ``precise_float`` is False.
    - An object can end with a comma.
    - Strings can contain control characters. An escaped high surrogate without a
      low surrogate is dropped, a low surrogate without a high one is kept.

    Returns the text and whether it contains surrogates, encoded like in Python's
    ``surrogatepass``.
    """
    cdef:
        Py_ssize_t i = 0, j, start
        # The largest growth is that of a control character, to six bytes.
        char* out = <char*>PyMem_Malloc(6 * n + 16)
        char* w = out
        char c, last = 0
        int code, high
        bint surrogates = False
    if out == NULL:
        raise MemoryError
    try:
        while i < n:
            c = s[i]
            if _is_space(c):
                w[0] = c
                w += 1
                i += 1
                continue

            if c == b'"':
                high = -1
                w[0] = c
                w += 1
                i += 1
                while i < n and s[i] != b'"':
                    c = s[i]
                    if c == 0:
                        # An error, but not with ALLOW_INVALID_UNICODE.
                        return s[:n], False
                    if 0 < c < 0x20:
                        memcpy(w, b"\\u00", 4)
                        w[4] = <char>(48 + (c >> 4))
                        w[5] = _hex_digit(c & 15)
                        w += 6
                        i += 1
                    elif c != b"\\" or i + 1 == n:
                        w[0] = c
                        w += 1
                        i += 1
                    elif s[i + 1] != b"u" or i + 6 > n:
                        w[0] = c
                        w[1] = s[i + 1]
                        w += 2
                        i += 2
                    else:
                        code = _hex4(s + i + 2)
                        if high == -1 and 0xD800 <= code < 0xDC00:
                            # Other characters may be between the two escapes of
                            # a pair.
                            high = code
                        elif high != -1 and 0xDC00 <= code < 0xE000:
                            memcpy(w, b"\\u", 2)
                            _write_hex4(w + 2, high)
                            memcpy(w + 6, s + i, 6)
                            w += 12
                            high = -1
                        elif high == -1 and 0xDC00 <= code < 0xE000:
                            w[0] = <char>0xED
                            w[1] = <char>(0x80 | ((code >> 6) & 0x3F))
                            w[2] = <char>(0x80 | (code & 0x3F))
                            w += 3
                            surrogates = True
                        elif high != -1:
                            # An error. Copy the high surrogate, which is one.
                            memcpy(w, b"\\u", 2)
                            _write_hex4(w + 2, high)
                            memcpy(w + 6, s + i, 6)
                            w += 12
                            high = -1
                        else:
                            memcpy(w, s + i, 6)
                            w += 6
                        i += 6
                if i < n:
                    w[0] = b'"'
                    w += 1
                    i += 1
                last = b'"'
                continue

            if _is_digit(c) or c == b"-":
                if n - i >= 9 and memcmp(s + i, b"-Infinity", 9) == 0:
                    memcpy(w, b"-1e999 ", 7)
                    w += 7
                    i += 9
                    last = b"0"
                    continue
                if c == b"-":
                    w[0] = c
                    w += 1
                    i += 1
                start = i
                while i < n and _is_digit(s[i]):
                    i += 1
                j = start
                while j < i - 1 and s[j] == b"0":
                    j += 1
                if j == i:
                    if precise_float and i + 1 < n and (
                        s[i] == b"e" or s[i] == b"E"
                        or (s[i] == b"." and not _is_digit(s[i + 1]))
                    ):
                        # no digits at all, an error
                        continue
                    w[0] = b"0"
                    w += 1
                else:
                    memcpy(w, s + j, i - j)
                    w += i - j
                if i < n and s[i] == b".":
                    w[0] = b"."
                    w += 1
                    i += 1
                    start = i
                    while i < n and _is_digit(s[i]):
                        w[0] = s[i]
                        w += 1
                        i += 1
                    if i == start:
                        w[0] = b"0"
                        w += 1
                if i < n and (s[i] == b"e" or s[i] == b"E"):
                    w[0] = b"e"
                    w += 1
                    i += 1
                    if i < n and (s[i] == b"+" or s[i] == b"-"):
                        w[0] = s[i]
                        w += 1
                        i += 1
                    start = i
                    while i < n and _is_digit(s[i]):
                        w[0] = s[i]
                        w += 1
                        i += 1
                    if i == start:
                        w[0] = b"0"
                        w += 1
                last = b"0"
                continue

            if c == b"N" and n - i >= 3 and memcmp(s + i, b"NaN", 3) == 0:
                memcpy(w, b"null", 4)
                w += 4
                i += 3
                last = b"0"
                continue
            if c == b"I" and n - i >= 8 and memcmp(s + i, b"Infinity", 8) == 0:
                # The spaces keep digits next to it from becoming part of it.
                memcpy(w, b" 1e999 ", 7)
                w += 7
                i += 8
                last = b"0"
                continue
            if c == b"," and last != b"{" and last != b"," and last != b":":
                j = i + 1
                while j < n and _is_space(s[j]):
                    j += 1
                if j < n and s[j] == b"}":
                    i = j
                    continue
            w[0] = c
            w += 1
            i += 1
            last = c
        return PyBytes_FromStringAndSize(out, w - out), surrogates
    finally:
        PyMem_Free(out)


cdef void _write_hex4(char* w, int value) noexcept nogil:
    cdef int i
    for i in range(4):
        w[i] = _hex_digit((value >> (12 - 4 * i)) & 15)


def loads(str text, bint precise_float=True):
    """
    Parse ``text`` into Python objects.
    """
    return Document(text, precise_float).to_python()


cdef inline bint _same_key(yyjson_val* a, yyjson_val* b) noexcept nogil:
    cdef size_t n = yyjson_get_len(a)
    return n == yyjson_get_len(b) and memcmp(
        yyjson_get_str(a), yyjson_get_str(b), n
    ) == 0


cdef int _check_unique(list keys) except -1:
    # the last value of a duplicate key is used
    if len(set(keys)) != len(keys):
        raise Unsupported
    return 0


cdef list _columns_from_cells(
    yyjson_val** cells, Py_ssize_t ncols, Py_ssize_t nrows, bint arrow_strings
):
    cdef Py_ssize_t j
    return [
        _build_column(cells + j * nrows, nrows, arrow_strings) for j in range(ncols)
    ]


cdef yyjson_val** _alloc_cells(Py_ssize_t ncols, Py_ssize_t nrows) except NULL:
    cdef yyjson_val** cells = <yyjson_val**>PyMem_Malloc(
        max(ncols * nrows, 1) * sizeof(yyjson_val*)
    )
    if cells == NULL:
        raise MemoryError
    return cells


@cython.boundscheck(False)
@cython.wraparound(False)
def parse_records(Document doc not None, bint arrow_strings):
    """
    ``[{key: value, ...}, ...]`` -> (keys, columns). Every row must have the
    keys of the first row, in the same order.
    """
    cdef:
        yyjson_val* root = doc.root()
        yyjson_val* row
        yyjson_val* first
        yyjson_val* key
        yyjson_val** first_keys = NULL
        yyjson_val** cells = NULL
        yyjson_arr_iter rows
        yyjson_obj_iter it
        Py_ssize_t i = 0, j, nrows, ncols
        list keys = []
    if doc.surrogates or yyjson_get_type(root) != YYJSON_TYPE_ARR:
        raise Unsupported
    nrows = yyjson_arr_size(root)
    if nrows == 0:
        raise Unsupported
    yyjson_arr_iter_init(root, &rows)
    first = yyjson_arr_iter_next(&rows)
    if yyjson_get_type(first) != YYJSON_TYPE_OBJ:
        raise Unsupported
    ncols = yyjson_obj_size(first)
    if ncols == 0:
        raise Unsupported
    first_keys = <yyjson_val**>PyMem_Malloc(ncols * sizeof(yyjson_val*))
    cells = _alloc_cells(ncols, nrows)
    try:
        yyjson_obj_iter_init(first, &it)
        for j in range(ncols):
            key = yyjson_obj_iter_next(&it)
            first_keys[j] = key
            keys.append(_to_python(key, 2))
        _check_unique(keys)
        yyjson_arr_iter_init(root, &rows)
        row = yyjson_arr_iter_next(&rows)
        while row != NULL:
            if (
                yyjson_get_type(row) != YYJSON_TYPE_OBJ
                or <Py_ssize_t>yyjson_obj_size(row) != ncols
            ):
                raise Unsupported
            yyjson_obj_iter_init(row, &it)
            for j in range(ncols):
                key = yyjson_obj_iter_next(&it)
                if not _same_key(key, first_keys[j]):
                    raise Unsupported
                cells[j * nrows + i] = yyjson_obj_iter_get_val(key)
            i += 1
            row = yyjson_arr_iter_next(&rows)
        return keys, _columns_from_cells(cells, ncols, nrows, arrow_strings)
    finally:
        PyMem_Free(first_keys)
        PyMem_Free(cells)


cdef yyjson_val* _obj_get(yyjson_val* obj, const char* name, size_t n):
    cdef:
        yyjson_obj_iter it
        yyjson_val* key
    yyjson_obj_iter_init(obj, &it)
    key = yyjson_obj_iter_next(&it)
    while key != NULL:
        if yyjson_get_len(key) == n and memcmp(yyjson_get_str(key), name, n) == 0:
            return yyjson_obj_iter_get_val(key)
        key = yyjson_obj_iter_next(&it)
    return NULL


@cython.boundscheck(False)
@cython.wraparound(False)
def parse_split(Document doc not None, bint arrow_strings):
    """
    ``{"columns": [...], "index": [...], "data": [[...], ...]}`` ->
    (column labels, index column or None, columns).
    """
    cdef:
        yyjson_val* root = doc.root()
        yyjson_val* names
        yyjson_val* index
        yyjson_val* data
        yyjson_val* row
        yyjson_val** cells = NULL
        yyjson_val** index_cells = NULL
        yyjson_arr_iter rows, items
        Py_ssize_t i = 0, j, nrows, ncols
    if doc.surrogates or yyjson_get_type(root) != YYJSON_TYPE_OBJ:
        raise Unsupported
    names = _obj_get(root, b"columns", 7)
    index = _obj_get(root, b"index", 5)
    data = _obj_get(root, b"data", 4)
    if (
        names == NULL or data == NULL
        # an unknown or a duplicate key
        or yyjson_obj_size(root) != (3 if index != NULL else 2)
        or yyjson_get_type(names) != YYJSON_TYPE_ARR
        or yyjson_get_type(data) != YYJSON_TYPE_ARR
        or (index != NULL and yyjson_get_type(index) != YYJSON_TYPE_ARR)
    ):
        raise Unsupported
    ncols = yyjson_arr_size(names)
    nrows = yyjson_arr_size(data)
    if index != NULL and <Py_ssize_t>yyjson_arr_size(index) != nrows:
        raise Unsupported
    cells = _alloc_cells(ncols, nrows)
    try:
        yyjson_arr_iter_init(data, &rows)
        row = yyjson_arr_iter_next(&rows)
        while row != NULL:
            if (
                yyjson_get_type(row) != YYJSON_TYPE_ARR
                or <Py_ssize_t>yyjson_arr_size(row) != ncols
            ):
                raise Unsupported
            yyjson_arr_iter_init(row, &items)
            for j in range(ncols):
                cells[j * nrows + i] = yyjson_arr_iter_next(&items)
            i += 1
            row = yyjson_arr_iter_next(&rows)
        columns = _columns_from_cells(cells, ncols, nrows, arrow_strings)
        labels = _to_python(names, 1)
        index_col = None
        if index != NULL:
            index_cells = _alloc_cells(1, nrows)
            yyjson_arr_iter_init(index, &items)
            for i in range(nrows):
                index_cells[i] = yyjson_arr_iter_next(&items)
                if yyjson_get_type(index_cells[i]) in (
                    YYJSON_TYPE_ARR, YYJSON_TYPE_OBJ
                ):
                    raise Unsupported
            index_col = _build_column(index_cells, nrows, False)
        return labels, index_col, columns
    finally:
        PyMem_Free(cells)
        PyMem_Free(index_cells)


@cython.boundscheck(False)
@cython.wraparound(False)
def parse_columns(Document doc not None, bint arrow_strings):
    """
    ``{key: {label: value, ...}, ...}`` -> (keys, labels, columns). Every
    inner object must have the labels of the first, in the same order.
    """
    cdef:
        yyjson_val* root = doc.root()
        yyjson_val* col
        yyjson_val* key
        yyjson_val* label
        yyjson_val** first_labels = NULL
        yyjson_val** cells = NULL
        yyjson_obj_iter outer, inner
        Py_ssize_t i, j = 0, nrows, ncols
        list keys = [], labels = []
    if doc.surrogates or yyjson_get_type(root) != YYJSON_TYPE_OBJ:
        raise Unsupported
    ncols = yyjson_obj_size(root)
    if ncols == 0:
        raise Unsupported
    yyjson_obj_iter_init(root, &outer)
    key = yyjson_obj_iter_next(&outer)
    col = yyjson_obj_iter_get_val(key)
    if yyjson_get_type(col) != YYJSON_TYPE_OBJ:
        raise Unsupported
    nrows = yyjson_obj_size(col)
    if nrows == 0:
        raise Unsupported
    first_labels = <yyjson_val**>PyMem_Malloc(nrows * sizeof(yyjson_val*))
    cells = _alloc_cells(ncols, nrows)
    try:
        yyjson_obj_iter_init(col, &inner)
        for i in range(nrows):
            label = yyjson_obj_iter_next(&inner)
            first_labels[i] = label
            labels.append(_to_python(label, 2))
        _check_unique(labels)
        yyjson_obj_iter_init(root, &outer)
        key = yyjson_obj_iter_next(&outer)
        while key != NULL:
            col = yyjson_obj_iter_get_val(key)
            if (
                yyjson_get_type(col) != YYJSON_TYPE_OBJ
                or <Py_ssize_t>yyjson_obj_size(col) != nrows
            ):
                raise Unsupported
            keys.append(_to_python(key, 1))
            yyjson_obj_iter_init(col, &inner)
            for i in range(nrows):
                label = yyjson_obj_iter_next(&inner)
                if not _same_key(label, first_labels[i]):
                    raise Unsupported
                cells[j * nrows + i] = yyjson_obj_iter_get_val(label)
            j += 1
            key = yyjson_obj_iter_next(&outer)
        _check_unique(keys)
        return keys, labels, _columns_from_cells(cells, ncols, nrows, arrow_strings)
    finally:
        PyMem_Free(first_labels)
        PyMem_Free(cells)
