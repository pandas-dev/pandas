"""
Read JSON text into arrays with simdjson, see pandas/json_reader.h.
"""
import json

import numpy as np

cimport numpy as cnp
from cpython.object cimport PyObject
from cpython.unicode cimport PyUnicode_DecodeUTF8
from libc.stdint cimport (
    int64_t,
    uint8_t,
    uint64_t,
)
from libc.string cimport memcpy
from libcpp cimport bool as cbool
from libcpp.string cimport string
from libcpp.vector cimport vector
from numpy cimport ndarray

from pandas._libs import lib

from pandas.core.arrays import IntegerArray
from pandas.core.arrays.string_ import StringDtype
from pandas.core.arrays.string_arrow import ArrowStringArray

cnp.import_array()


cdef extern from "Python.h":
    const char* PyUnicode_AsUTF8AndSize(object s, Py_ssize_t* size) except NULL


cdef extern from "pandas/json_reader.h" namespace "pandas_json":
    cdef enum Tag:
        TAG_NULL
        TAG_ABSENT
        TAG_BOOL
        TAG_INT64
        TAG_UINT64
        TAG_DOUBLE
        TAG_STRING
        TAG_OBJECT

    const int MAX_DEPTH

    object c_loads "pandas_json::loads"(const char* data, size_t size) except +

    cdef cppclass Ref:
        PyObject* get()

    cdef cppclass Column:
        vector[int64_t] data
        vector[uint8_t] tags
        string chars
        Ref objects
        uint8_t seen
        size_t size()
        void to_doubles(double* out)

    cdef cppclass Table:
        vector[Column] columns
        vector[string] names
        size_t nrows
        Column labels
        cbool has_labels
        Ref header
        cbool read(
            const char* data, size_t size, const string& orient, cbool is_series
        ) except +


cdef object _get_object(const Ref& ref):
    return <object>ref.get() if ref.get() != NULL else None


cdef ndarray _copy(const void* data, Py_ssize_t n, int typenum):
    """An array with a copy of ``n`` values at ``data``."""
    cdef:
        cnp.npy_intp size = n
        ndarray out = cnp.PyArray_SimpleNew(1, &size, typenum)
    memcpy(out.data, data, out.nbytes)
    return out


cdef ndarray _to_objects(Column& col):
    """The values of ``col`` as Python objects."""
    cdef:
        Py_ssize_t i, n = col.size()
        int64_t value, begin = 0
        uint8_t tag
        double number
        ndarray[object] out = np.empty(n, dtype=object)
    objects = iter(_get_object(col.objects) or [])
    for i in range(n):
        tag = col.tags[i]
        value = col.data[i]
        if tag == TAG_NULL:
            out[i] = None
        elif tag == TAG_ABSENT:
            out[i] = np.nan
        elif tag == TAG_BOOL:
            out[i] = value != 0
        elif tag == TAG_INT64:
            out[i] = value
        elif tag == TAG_UINT64:
            out[i] = <uint64_t>value
        elif tag == TAG_DOUBLE:
            memcpy(&number, &value, sizeof(number))
            out[i] = number
        elif tag == TAG_STRING:
            out[i] = PyUnicode_DecodeUTF8(
                col.chars.data() + begin, value - begin, NULL
            )
            begin = value
        else:
            out[i] = next(objects)
    return out


cdef object _to_strings(Column& col):
    """A column of strings and missing values as an ``ArrowStringArray``."""
    import pyarrow as pa

    n = col.size()
    offsets = np.zeros(n + 1, dtype=np.int64)
    offsets[1:] = _copy(col.data.data(), n, cnp.NPY_INT64)
    is_valid = _copy(col.tags.data(), n, cnp.NPY_UINT8) == TAG_STRING
    arr = pa.LargeStringArray.from_buffers(
        n,
        pa.py_buffer(offsets),
        pa.py_buffer(<bytes>col.chars),
        pa.py_buffer(np.packbits(is_valid, bitorder="little")),
    )
    dtype = StringDtype(storage="pyarrow", na_value=np.nan)
    return ArrowStringArray(pa.chunked_array([arr]), dtype=dtype)


cdef object _to_array(Column& col, bint arrow_strings, bint masked_ints):
    """
    The values of ``col``, typed the way pandas infers it from Python objects.

    With ``masked_ints``, integers with missing values are ``Int64`` or ``UInt64``
    instead of ``float64``.
    """
    cdef:
        Py_ssize_t n = col.size()
        int missing = col.seen & (TAG_NULL | TAG_ABSENT)
        int types = col.seen ^ missing
        ndarray out
    if types == TAG_STRING and arrow_strings:
        return _to_strings(col)

    values = _copy(col.data.data(), n, cnp.NPY_INT64)
    if types == TAG_BOOL and not missing:
        return values.astype(np.bool_)

    tags = _copy(col.tags.data(), n, cnp.NPY_UINT8)
    if (
        types & ~(TAG_INT64 | TAG_UINT64 | TAG_DOUBLE)
        or col.seen == TAG_NULL
        # negative integers and ones larger than an int64
        or (types & TAG_UINT64 and (values[tags == TAG_INT64] < 0).any())
    ):
        return lib.maybe_convert_objects(
            _to_objects(col), convert_numeric=False, convert_non_numeric=True
        )
    if not types or types & TAG_DOUBLE or (missing and not masked_ints):
        out = np.empty(n, dtype=np.float64)
        col.to_doubles(<double*>out.data)
        return out
    if types & TAG_UINT64:
        values = values.view(np.uint64)
    if missing:
        return IntegerArray(values, tags <= TAG_ABSENT)
    return values


def read_table(
    texts, str orient, bint arrow_strings, bint masked_ints, bint is_series=False
):
    """
    Parse JSON into ``(header, names, labels, arrays, nrows)``.

    ``texts`` is an iterable of str. If there is more than one, each has to be an
    array with some of the rows.

    ``header`` is the value of "schema" for orient "table", and of "columns", or for
    a Series "name", for "split". ``names`` and ``labels`` are None if the JSON has
    none.

    Returns None for text that is not valid JSON, has no rows or no columns, or is not
    a regular table, see ``Table.read`` in pandas/json_reader.h. ``loads`` reads such
    text.
    """
    cdef:
        Table table
        Py_ssize_t size
        size_t i
        const char* data
        string c_orient = orient.encode()
    for text in texts:
        data = PyUnicode_AsUTF8AndSize(text, &size)
        if not table.read(data, size, c_orient, is_series):
            return None
    if table.nrows == 0 or table.columns.empty():
        return None
    names = labels = None
    if table.names.size():
        # the names are as written in the JSON, with escapes
        try:
            names = json.loads(b'["' + b'","'.join(table.names) + b'"]')
        except json.JSONDecodeError:
            return None
    if table.has_labels:
        labels = _to_array(table.labels, arrow_strings, masked_ints)
    arrays = [
        _to_array(table.columns[i], arrow_strings, masked_ints)
        for i in range(table.columns.size())
    ]
    return _get_object(table.header), names, labels, arrays, table.nrows


cdef bint _exceeds_max_depth(const char* data, Py_ssize_t size) noexcept:
    """Whether arrays and objects are nested deeper than ``MAX_DEPTH``."""
    cdef:
        Py_ssize_t i = 0
        int depth = 0
        bint in_string = False
        char c
    while i < size:
        c = data[i]
        if c == b'"':
            in_string = not in_string
        elif in_string:
            if c == b"\\":
                # skip the escaped character
                i += 1
        elif c == b"[" or c == b"{":
            depth += 1
            if depth > MAX_DEPTH:
                return True
        elif c == b"]" or c == b"}":
            depth -= 1
        i += 1
    return False


def loads(str text):
    """
    Parse ``text`` like ``json.loads``, but faster for an array or an object.
    """
    cdef:
        Py_ssize_t size
        const char* data = PyUnicode_AsUTF8AndSize(text, &size)
    try:
        return c_loads(data, size)
    except RuntimeError:
        if _exceeds_max_depth(data, size):
            # json.loads can overflow the stack of a thread
            raise ValueError("Reached object decoding depth limit") from None
        # json.loads has the position of an error, and also reads what simdjson
        # does not support, such as a lone surrogate
        try:
            return json.loads(text)
        except json.JSONDecodeError as err:
            raise ValueError(f"Invalid JSON: {err}") from None
