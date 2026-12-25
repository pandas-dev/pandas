"""
Read JSON text into DataFrame columns with simdjson, see pandas/json_reader.h.
"""
import numpy as np

cimport numpy as cnp
from cpython.object cimport PyObject
from cpython.pycapsule cimport (
    PyCapsule_GetPointer,
    PyCapsule_New,
)
from cpython.unicode cimport PyUnicode_DecodeUTF8
from libc.stdint cimport (
    int64_t,
    uint8_t,
)
from libc.stdlib cimport free
from libc.string cimport memcpy
from libcpp.string cimport string
from libcpp.vector cimport vector
from numpy cimport ndarray

cnp.import_array()


cdef extern from "Python.h":
    const char* PyUnicode_AsUTF8AndSize(object s, Py_ssize_t* size) except NULL


cdef extern from "pandas/json_reader.h" namespace "pandas_json":
    cdef enum Kind:
        KIND_EMPTY
        KIND_BOOL
        KIND_INT64
        KIND_UINT64
        KIND_DOUBLE
        KIND_STRING

    cdef cppclass Buffer[T]:
        T* data()
        size_t size()
        T& operator[](size_t)
        T* release() except +

    cdef cppclass Column:
        Kind kind
        Buffer[int64_t] data
        Buffer[char] chars
        Py_ssize_t size()
        bint has_missing()
        bint has_absent()
        bint is_valid(Py_ssize_t i)
        object object_at(Py_ssize_t i)
        void convert_to_double()

    cdef cppclass Table:
        vector[Column] columns
        vector[string] names
        Py_ssize_t nrows

    cdef cppclass Reader:
        Table table
        vector[string] labels
        Column index
        PyObject* names
        bint has_index
        int open(const char* data, size_t size) except -1
        int is_array() except -1
        object to_python()
        int read_records() except -1
        int read_split() except -1
        int read_columns() except -1


class Unsupported(Exception):
    """
    The document has a shape the ``parse_*`` functions do not handle; use
    ``Document.to_python``.
    """


cdef class Document:
    """
    JSON text to be read.
    """
    cdef Reader* reader

    def __cinit__(self, str text):
        cdef:
            Py_ssize_t size
            const char* data = PyUnicode_AsUTF8AndSize(text, &size)
        self.reader = new Reader()
        self.reader.open(data, size)

    def __dealloc__(self):
        del self.reader

    @property
    def is_array(self) -> bool:
        return self.reader.is_array() == 1

    def to_python(self):
        """
        The document as Python objects.
        """
        return self.reader.to_python()


cdef void _free_capsule(object capsule) noexcept:
    free(PyCapsule_GetPointer(capsule, NULL))


cdef ndarray _take(void* data, Py_ssize_t n, int typenum):
    """
    An array which owns ``data``, memory from malloc.
    """
    cdef cnp.npy_intp size = n
    try:
        capsule = PyCapsule_New(data, NULL, _free_capsule)
    except:  # noqa: E722
        free(data)
        raise
    out = cnp.PyArray_SimpleNewFromData(1, &size, typenum, data)
    cnp.set_array_base(out, capsule)
    return out


cdef object _to_array(Column& col, bint arrow_strings):
    """
    ``col`` typed the way pandas infers a column from the equivalent Python objects.
    The data is moved out of ``col`` if possible.

    Returns an ndarray, or for strings with ``arrow_strings`` a tuple
    ``(data, offsets, validity, null_count)`` of Arrow large_string buffers.
    """
    cdef:
        Py_ssize_t i, n = col.size(), n_chars, nulls = 0
        bint has_missing = col.has_missing()
        ndarray out
        uint8_t* bools
        uint8_t* validity
        object[:] objects

    if (
        (col.kind == KIND_INT64 and has_missing)
        # NaN for an absent key next to only null gives a float column
        or (col.kind == KIND_EMPTY and col.has_absent())
    ):
        col.convert_to_double()

    if col.kind == KIND_INT64:
        return _take(col.data.release(), n, cnp.NPY_INT64)
    if col.kind == KIND_UINT64:
        return _take(col.data.release(), n, cnp.NPY_UINT64)
    if col.kind == KIND_DOUBLE:
        return _take(col.data.release(), n, cnp.NPY_FLOAT64)

    if col.kind == KIND_BOOL and not has_missing:
        out = np.empty(n, dtype=np.bool_)
        bools = <uint8_t*>out.data
        for i in range(n):
            bools[i] = col.data[i]
        return out

    if col.kind == KIND_STRING and arrow_strings:
        offsets_arr = np.zeros(n + 1, dtype=np.int64)
        memcpy(
            (<ndarray>offsets_arr).data + sizeof(int64_t),
            col.data.data(),
            n * sizeof(int64_t),
        )
        validity_arr = None
        if has_missing:
            validity_arr = np.zeros((n + 7) // 8, dtype=np.uint8)
            validity = <uint8_t*>(<ndarray>validity_arr).data
            for i in range(n):
                if col.is_valid(i):
                    validity[i >> 3] |= <uint8_t>(1 << (i & 7))
                else:
                    nulls += 1
        n_chars = col.chars.size()
        chars_arr = _take(col.chars.release(), n_chars, cnp.NPY_UINT8)
        return (chars_arr, offsets_arr, validity_arr, nulls)

    out = np.empty(n, dtype=object)
    objects = out
    for i in range(n):
        objects[i] = col.object_at(i)
    return out


cdef list _to_arrays(Table& table, bint arrow_strings):
    cdef size_t j
    return [
        _to_array(table.columns[j], arrow_strings) for j in range(table.columns.size())
    ]


cdef list _to_strs(const vector[string]& strings):
    cdef size_t i
    return [
        PyUnicode_DecodeUTF8(strings[i].data(), strings[i].size(), NULL)
        for i in range(strings.size())
    ]


cdef int _check_unique(list keys) except -1:
    # the last value of a duplicate key is used
    if len(set(keys)) != len(keys):
        raise Unsupported
    return 0


def loads(str text):
    """
    Parse ``text`` into Python objects.
    """
    return Document(text).to_python()


def parse_records(Document doc not None, bint arrow_strings):
    """
    ``[{key: value, ...}, ...]`` -> (keys, columns). Rows can miss keys and have
    them in any order.
    """
    cdef Reader* reader = doc.reader
    if not reader.read_records() or reader.table.columns.empty():
        raise Unsupported
    return _to_strs(reader.table.names), _to_arrays(reader.table, arrow_strings)


def parse_split(Document doc not None, bint arrow_strings):
    """
    ``{"columns": [...], "index": [...], "data": [[...], ...]}`` ->
    (column labels, index column or None, columns).
    """
    cdef Reader* reader = doc.reader
    if not reader.read_split():
        raise Unsupported
    index = _to_array(reader.index, False) if reader.has_index else None
    return <object>reader.names, index, _to_arrays(reader.table, arrow_strings)


def parse_columns(Document doc not None, bint arrow_strings):
    """
    ``{key: {label: value, ...}, ...}`` -> (keys, labels, columns). Every
    inner object must have the labels of the first, in the same order.
    """
    cdef Reader* reader = doc.reader
    if not reader.read_columns() or reader.table.nrows == 0:
        raise Unsupported
    keys = _to_strs(reader.table.names)
    labels = _to_strs(reader.labels)
    _check_unique(keys)
    _check_unique(labels)
    return keys, labels, _to_arrays(reader.table, arrow_strings)
