"""
Parse JSON text into DataFrame columns with yyjson, without creating a Python
object per value.
"""
cimport cython
from cython cimport Py_ssize_t

import numpy as np

cimport numpy as cnp
from cpython.mem cimport (
    PyMem_Free,
    PyMem_Malloc,
)
from cpython.unicode cimport PyUnicode_DecodeUTF8
from libc.stdint cimport (
    INT64_MAX,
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

    const yyjson_read_flag YYJSON_READ_ALLOW_INF_AND_NAN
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
    """The input has a shape the fast path does not handle; use the slow path."""


# ----------------------------------------------------------------------
# Python objects, for values that cannot go into a typed column

cdef object _to_python(yyjson_val* val):
    cdef:
        uint8_t typ = yyjson_get_type(val), sub
        yyjson_arr_iter ait
        yyjson_obj_iter oit
        yyjson_val* item
        yyjson_val* key
        list out_list
        dict out_dict
    if typ == YYJSON_TYPE_STR:
        return PyUnicode_DecodeUTF8(yyjson_get_str(val), yyjson_get_len(val), NULL)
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
    if typ == YYJSON_TYPE_ARR:
        out_list = []
        yyjson_arr_iter_init(val, &ait)
        item = yyjson_arr_iter_next(&ait)
        while item != NULL:
            out_list.append(_to_python(item))
            item = yyjson_arr_iter_next(&ait)
        return out_list
    if typ == YYJSON_TYPE_OBJ:
        out_dict = {}
        yyjson_obj_iter_init(val, &oit)
        key = yyjson_obj_iter_next(&oit)
        while key != NULL:
            out_dict[_to_python(key)] = _to_python(yyjson_obj_iter_get_val(key))
            key = yyjson_obj_iter_next(&oit)
        return out_dict
    if typ == YYJSON_TYPE_RAW:
        return int(PyUnicode_DecodeUTF8(yyjson_get_raw(val), yyjson_get_len(val), NULL))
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
        else:
            flags |= F_OTHER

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

    if arrow_strings and flags and (flags & ~(F_STR | F_NULL)) == 0 and (
        flags & F_STR
    ):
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
        op[i] = None if vals[i] == NULL else _to_python(vals[i])
    return out


# ----------------------------------------------------------------------
# Documents

cdef class _Doc:
    cdef:
        yyjson_doc* doc
        object text

    def __cinit__(self, str text):
        cdef:
            Py_ssize_t size
            const char* data = PyUnicode_AsUTF8AndSize(text, &size)
            yyjson_read_err err
        self.text = text
        with nogil:
            self.doc = yyjson_read_opts(
                <char*>data, size, YYJSON_READ_ALLOW_INF_AND_NAN, NULL, &err
            )
        if self.doc == NULL:
            raise ValueError(f"{err.msg.decode()} at position {err.pos}")

    def __dealloc__(self):
        if self.doc != NULL:
            yyjson_doc_free(self.doc)

    cdef yyjson_val* root(self):
        return yyjson_doc_get_root(self.doc)


cdef inline bint _same_key(yyjson_val* a, yyjson_val* b) noexcept nogil:
    cdef size_t n = yyjson_get_len(a)
    return n == yyjson_get_len(b) and memcmp(
        yyjson_get_str(a), yyjson_get_str(b), n
    ) == 0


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
def parse_records(str text, bint arrow_strings):
    """
    ``[{key: value, ...}, ...]`` -> (keys, columns). Every row must have the
    keys of the first row, in the same order.
    """
    cdef:
        _Doc doc = _Doc(text)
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
    if yyjson_get_type(root) != YYJSON_TYPE_ARR:
        raise Unsupported
    nrows = yyjson_arr_size(root)
    if nrows == 0:
        raise Unsupported
    yyjson_arr_iter_init(root, &rows)
    first = yyjson_arr_iter_next(&rows)
    if yyjson_get_type(first) != YYJSON_TYPE_OBJ:
        raise Unsupported
    ncols = yyjson_obj_size(first)
    first_keys = <yyjson_val**>PyMem_Malloc(max(ncols, 1) * sizeof(yyjson_val*))
    cells = _alloc_cells(ncols, nrows)
    try:
        yyjson_obj_iter_init(first, &it)
        for j in range(ncols):
            key = yyjson_obj_iter_next(&it)
            first_keys[j] = key
            keys.append(_to_python(key))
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
def parse_split(str text, bint arrow_strings):
    """
    ``{"columns": [...], "index": [...], "data": [[...], ...]}`` ->
    (column labels, index column or None, columns).
    """
    cdef:
        _Doc doc = _Doc(text)
        yyjson_val* root = doc.root()
        yyjson_val* names
        yyjson_val* index
        yyjson_val* data
        yyjson_val* row
        yyjson_val** cells = NULL
        yyjson_val** index_cells = NULL
        yyjson_arr_iter rows, items
        Py_ssize_t i = 0, j, nrows, ncols
    if yyjson_get_type(root) != YYJSON_TYPE_OBJ or yyjson_obj_size(root) > 3:
        raise Unsupported
    names = _obj_get(root, b"columns", 7)
    index = _obj_get(root, b"index", 5)
    data = _obj_get(root, b"data", 4)
    if (
        names == NULL or data == NULL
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
        labels = _to_python(names)
        index_col = None
        if index != NULL:
            index_cells = _alloc_cells(1, nrows)
            yyjson_arr_iter_init(index, &items)
            for i in range(nrows):
                index_cells[i] = yyjson_arr_iter_next(&items)
            index_col = _build_column(index_cells, nrows, False)
        return labels, index_col, columns
    finally:
        PyMem_Free(cells)
        PyMem_Free(index_cells)


@cython.boundscheck(False)
@cython.wraparound(False)
def parse_columns(str text, bint arrow_strings):
    """
    ``{key: {label: value, ...}, ...}`` -> (keys, labels, columns). Every
    inner object must have the labels of the first, in the same order.
    """
    cdef:
        _Doc doc = _Doc(text)
        yyjson_val* root = doc.root()
        yyjson_val* col
        yyjson_val* key
        yyjson_val* label
        yyjson_val** first_labels = NULL
        yyjson_val** cells = NULL
        yyjson_obj_iter outer, inner
        Py_ssize_t i, j = 0, nrows, ncols
        list keys = [], labels = []
    if yyjson_get_type(root) != YYJSON_TYPE_OBJ:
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
    first_labels = <yyjson_val**>PyMem_Malloc(max(nrows, 1) * sizeof(yyjson_val*))
    cells = _alloc_cells(ncols, nrows)
    try:
        yyjson_obj_iter_init(col, &inner)
        for i in range(nrows):
            label = yyjson_obj_iter_next(&inner)
            first_labels[i] = label
            labels.append(_to_python(label))
        yyjson_obj_iter_init(root, &outer)
        key = yyjson_obj_iter_next(&outer)
        while key != NULL:
            col = yyjson_obj_iter_get_val(key)
            if (
                yyjson_get_type(col) != YYJSON_TYPE_OBJ
                or <Py_ssize_t>yyjson_obj_size(col) != nrows
            ):
                raise Unsupported
            keys.append(_to_python(key))
            yyjson_obj_iter_init(col, &inner)
            for i in range(nrows):
                label = yyjson_obj_iter_next(&inner)
                if not _same_key(label, first_labels[i]):
                    raise Unsupported
                cells[j * nrows + i] = yyjson_obj_iter_get_val(label)
            j += 1
            key = yyjson_obj_iter_next(&outer)
        return keys, labels, _columns_from_cells(cells, ncols, nrows, arrow_strings)
    finally:
        PyMem_Free(first_labels)
        PyMem_Free(cells)
