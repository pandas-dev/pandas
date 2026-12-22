from collections import namedtuple
from collections.abc import Generator
from contextlib import contextmanager
from io import StringIO
from itertools import (
    count,
    product,
)
import re
import struct
import tracemalloc
import weakref

import numpy as np
import pytest

from pandas._libs import (
    algos as libalgos,
    hashtable as ht,
    join as libjoin,
    parsers as libparsers,
)

import pandas as pd
import pandas._testing as tm
from pandas.core.algorithms import isin


@contextmanager
def activated_tracemalloc() -> Generator[None, None, None]:
    tracemalloc.start()
    try:
        yield
    finally:
        tracemalloc.stop()


def get_allocated_khash_memory():
    snapshot = tracemalloc.take_snapshot()
    snapshot = snapshot.filter_traces(
        (tracemalloc.DomainFilter(True, ht.get_hashtable_trace_domain()),)
    )
    return sum(x.size for x in snapshot.traces)


@pytest.mark.parametrize(
    "table_type, dtype",
    [
        (ht.PyObjectHashTable, np.object_),
        (ht.Complex128HashTable, np.complex128),
        (ht.Int64HashTable, np.int64),
        (ht.UInt64HashTable, np.uint64),
        (ht.Float64HashTable, np.float64),
        (ht.Complex64HashTable, np.complex64),
        (ht.Int32HashTable, np.int32),
        (ht.UInt32HashTable, np.uint32),
        (ht.Float32HashTable, np.float32),
        (ht.Int16HashTable, np.int16),
        (ht.UInt16HashTable, np.uint16),
        (ht.Int8HashTable, np.int8),
        (ht.UInt8HashTable, np.uint8),
        (ht.IntpHashTable, np.intp),
    ],
)
class TestHashTable:
    def test_get_set_contains_len(self, table_type, dtype):
        index = 5
        table = table_type(55)
        assert len(table) == 0
        assert index not in table

        table.set_item(index, 42)
        assert len(table) == 1
        assert index in table
        assert table.get_item(index) == 42

        table.set_item(index + 1, 41)
        assert index in table
        assert index + 1 in table
        assert len(table) == 2
        assert table.get_item(index) == 42
        assert table.get_item(index + 1) == 41

        table.set_item(index, 21)
        assert index in table
        assert index + 1 in table
        assert len(table) == 2
        assert table.get_item(index) == 21
        assert table.get_item(index + 1) == 41
        assert index + 2 not in table

        table.set_item(index + 1, 21)
        assert index in table
        assert index + 1 in table
        assert len(table) == 2
        assert table.get_item(index) == 21
        assert table.get_item(index + 1) == 21

        with pytest.raises(KeyError, match=str(index + 2)):
            table.get_item(index + 2)

    def test_get_set_contains_len_mask(self, table_type, dtype):
        if table_type == ht.PyObjectHashTable:
            pytest.skip("Mask not supported for object")
        index = 5
        table = table_type(55, uses_mask=True)
        assert len(table) == 0
        assert index not in table

        table.set_item(index, 42)
        assert len(table) == 1
        assert index in table
        assert table.get_item(index) == 42
        with pytest.raises(KeyError, match="NA"):
            table.get_na()

        table.set_item(index + 1, 41)
        table.set_na(41)
        assert pd.NA in table
        assert index in table
        assert index + 1 in table
        assert len(table) == 3
        assert table.get_item(index) == 42
        assert table.get_item(index + 1) == 41
        assert table.get_na() == 41

        table.set_na(21)
        assert index in table
        assert index + 1 in table
        assert len(table) == 3
        assert table.get_item(index + 1) == 41
        assert table.get_na() == 21
        assert index + 2 not in table

        with pytest.raises(KeyError, match=str(index + 2)):
            table.get_item(index + 2)

    def test_map_keys_to_values(self, table_type, dtype, writable):
        # only Int64HashTable has this method
        if table_type == ht.Int64HashTable:
            N = 77
            table = table_type()
            keys = np.arange(N).astype(dtype)
            vals = np.arange(N).astype(np.int64) + N
            keys.flags.writeable = writable
            vals.flags.writeable = writable
            table.map_keys_to_values(keys, vals)
            for i in range(N):
                assert table.get_item(keys[i]) == i + N

    def test_map_locations(self, table_type, dtype, writable):
        N = 8
        table = table_type()
        keys = (np.arange(N) + N).astype(dtype)
        keys.flags.writeable = writable
        table.map_locations(keys)
        for i in range(N):
            assert table.get_item(keys[i]) == i

    def test_map_locations_mask(self, table_type, dtype, writable):
        if table_type == ht.PyObjectHashTable:
            pytest.skip("Mask not supported for object")
        N = 129  # must be > 128 to test GH#58924
        table = table_type(uses_mask=True)
        keys = (np.arange(N) + N).astype(dtype)
        keys.flags.writeable = writable
        mask = np.concatenate([np.repeat(False, N - 1), [True]], axis=0)
        table.map_locations(keys, mask)
        for i in range(N - 1):
            assert table.get_item(keys[i]) == i

        with pytest.raises(KeyError, match=re.escape(str(keys[N - 1]))):
            table.get_item(keys[N - 1])

        assert table.get_na() == N - 1

    def test_lookup(self, table_type, dtype, writable):
        N = 3
        table = table_type()
        keys = (np.arange(N) + N).astype(dtype)
        keys.flags.writeable = writable
        table.map_locations(keys)
        result = table.lookup(keys)
        expected = np.arange(N)
        tm.assert_numpy_array_equal(result.astype(np.int64), expected.astype(np.int64))

    def test_lookup_wrong(self, table_type, dtype):
        if dtype in (np.int8, np.uint8):
            N = 100
        else:
            N = 512
        table = table_type()
        keys = (np.arange(N) + N).astype(dtype)
        table.map_locations(keys)
        wrong_keys = np.arange(N).astype(dtype)
        result = table.lookup(wrong_keys)
        assert np.all(result == -1)

    def test_lookup_mask(self, table_type, dtype, writable):
        if table_type == ht.PyObjectHashTable:
            pytest.skip("Mask not supported for object")
        N = 3
        table = table_type(uses_mask=True)
        keys = (np.arange(N) + N).astype(dtype)
        mask = np.array([False, True, False])
        keys.flags.writeable = writable
        table.map_locations(keys, mask)
        result = table.lookup(keys, mask)
        expected = np.arange(N)
        tm.assert_numpy_array_equal(result.astype(np.int64), expected.astype(np.int64))

        result = table.lookup(np.array([1 + N]).astype(dtype), np.array([False]))
        tm.assert_numpy_array_equal(
            result.astype(np.int64), np.array([-1], dtype=np.int64)
        )

    def test_unique(self, table_type, dtype, writable):
        if dtype in (np.int8, np.uint8):
            N = 88
        else:
            N = 1000
        table = table_type()
        expected = (np.arange(N) + N).astype(dtype)
        keys = np.repeat(expected, 5)
        keys.flags.writeable = writable
        unique = table.unique(keys)
        tm.assert_numpy_array_equal(unique, expected)

    def test_tracemalloc_works(self, table_type, dtype):
        if dtype in (np.int8, np.uint8):
            N = 256
        else:
            N = 30000
        keys = np.arange(N).astype(dtype)
        with activated_tracemalloc():
            table = table_type()
            table.map_locations(keys)
            used = get_allocated_khash_memory()
            my_size = table.sizeof()
            assert used == my_size
            del table
            assert get_allocated_khash_memory() == 0

    def test_tracemalloc_for_empty(self, table_type, dtype):
        with activated_tracemalloc():
            table = table_type()
            used = get_allocated_khash_memory()
            my_size = table.sizeof()
            assert used == my_size
            del table
            assert get_allocated_khash_memory() == 0

    def test_get_state(self, table_type, dtype):
        table = table_type(1000)
        state = table.get_state()
        assert state["size"] == 0
        assert state["n_occupied"] == 0
        assert "n_buckets" in state
        assert "upper_bound" in state

    @pytest.mark.parametrize("N", range(1, 110, 4))
    def test_no_reallocation(self, table_type, dtype, N):
        keys = np.arange(N).astype(dtype)
        preallocated_table = table_type(N)
        n_buckets_start = preallocated_table.get_state()["n_buckets"]
        preallocated_table.map_locations(keys)
        n_buckets_end = preallocated_table.get_state()["n_buckets"]
        # original number of buckets was enough:
        assert n_buckets_start == n_buckets_end
        # check with clean table (not too much preallocated)
        clean_table = table_type()
        clean_table.map_locations(keys)
        assert n_buckets_start == clean_table.get_state()["n_buckets"]


class TestHashTableUnsorted:
    # TODO: moved from test_algos; may be redundancies with other tests
    def test_string_hashtable_set_item_signature(self):
        # GH#30419 fix typing in StringHashTable.set_item to prevent segfault
        tbl = ht.StringHashTable()

        tbl.set_item("key", 1)
        assert tbl.get_item("key") == 1

        with pytest.raises(TypeError, match="'key' has incorrect type"):
            # key arg typed as string, not object
            tbl.set_item(4, 6)
        with pytest.raises(TypeError, match="'val' has incorrect type"):
            tbl.get_item(4)

    def test_lookup_nan(self, writable):
        # GH#21688 ensure we can deal with readonly memory views
        xs = np.array([2.718, 3.14, np.nan, -7, 5, 2, 3])
        xs.setflags(write=writable)
        m = ht.Float64HashTable()
        m.map_locations(xs)
        tm.assert_numpy_array_equal(m.lookup(xs), np.arange(len(xs), dtype=np.intp))

    def test_add_signed_zeros(self):
        # GH#21866 inconsistent hash-function for float64
        # default hash-function would lead to different hash-buckets
        # for 0.0 and -0.0 if there are more than 2^30 hash-buckets
        # but this would mean 16GB
        N = 4  # 12 * 10**8 would trigger the error, if you have enough memory
        m = ht.Float64HashTable(N)
        m.set_item(0.0, 0)
        m.set_item(-0.0, 0)
        assert len(m) == 1  # 0.0 and -0.0 are equivalent

    def test_add_different_nans(self):
        # GH#21866 inconsistent hash-function for float64
        # create different nans from bit-patterns:
        NAN1 = struct.unpack("d", struct.pack("=Q", 0x7FF8000000000000))[0]
        NAN2 = struct.unpack("d", struct.pack("=Q", 0x7FF8000000000001))[0]
        assert NAN1 != NAN1
        assert NAN2 != NAN2
        # default hash function would lead to different hash-buckets
        # for NAN1 and NAN2 even if there are only 4 buckets:
        m = ht.Float64HashTable()
        m.set_item(NAN1, 0)
        m.set_item(NAN2, 0)
        assert len(m) == 1  # NAN1 and NAN2 are equivalent

    def test_lookup_overflow(self, writable):
        xs = np.array([1, 2, 2**63], dtype=np.uint64)
        # GH 21688 ensure we can deal with readonly memory views
        xs.setflags(write=writable)
        m = ht.UInt64HashTable()
        m.map_locations(xs)
        tm.assert_numpy_array_equal(m.lookup(xs), np.arange(len(xs), dtype=np.intp))

    @pytest.mark.parametrize("nvals", [0, 10])  # resizing to 0 is special case
    @pytest.mark.parametrize(
        "htable, uniques, dtype, safely_resizes",
        [
            (ht.PyObjectHashTable, ht.ObjectVector, "object", False),
            (ht.StringHashTable, ht.ObjectVector, "object", True),
            (ht.Float64HashTable, ht.Float64Vector, "float64", False),
            (ht.Int64HashTable, ht.Int64Vector, "int64", False),
            (ht.Int32HashTable, ht.Int32Vector, "int32", False),
            (ht.UInt64HashTable, ht.UInt64Vector, "uint64", False),
        ],
    )
    def test_vector_resize(
        self, writable, htable, uniques, dtype, safely_resizes, nvals
    ):
        # Test for memory errors after internal vector
        # reallocations (GH 7157)
        # Changed from using np.random.default_rng(2).rand to range
        # which could cause flaky CI failures when safely_resizes=False
        vals = np.array(range(1000), dtype=dtype)

        # GH 21688 ensures we can deal with read-only memory views
        vals.setflags(write=writable)

        # initialise instances; cannot initialise in parametrization,
        # as otherwise external views would be held on the array (which is
        # one of the things this test is checking)
        htable = htable()
        uniques = uniques()

        # get_labels may append to uniques
        htable.get_labels(vals[:nvals], uniques, 0, -1)
        # to_array() sets an external_view_exists flag on uniques.
        tmp = uniques.to_array()
        oldshape = tmp.shape

        # subsequent get_labels() calls can no longer append to it
        # (except for StringHashTables + ObjectVector)
        if safely_resizes:
            htable.get_labels(vals, uniques, 0, -1)
        else:
            with pytest.raises(ValueError, match="external reference.*"):
                htable.get_labels(vals, uniques, 0, -1)

        uniques.to_array()  # should not raise here
        assert tmp.shape == oldshape

    @pytest.mark.parametrize(
        "hashtable",
        [
            ht.PyObjectHashTable,
            ht.StringHashTable,
            ht.Float64HashTable,
            ht.Int64HashTable,
            ht.Int32HashTable,
            ht.UInt64HashTable,
        ],
    )
    def test_hashtable_large_sizehint(self, hashtable):
        # GH#22729 smoketest for not raising when passing a large size_hint
        size_hint = np.iinfo(np.uint32).max + 1
        hashtable(size_hint=size_hint)


class TestPyObjectHashTableWithNans:
    def test_nan_float(self):
        nan1 = float("nan")
        nan2 = float("nan")
        assert nan1 is not nan2
        table = ht.PyObjectHashTable()
        table.set_item(nan1, 42)
        assert table.get_item(nan2) == 42

    def test_nan_complex_both(self):
        nan1 = complex(float("nan"), float("nan"))
        nan2 = complex(float("nan"), float("nan"))
        assert nan1 is not nan2
        table = ht.PyObjectHashTable()
        table.set_item(nan1, 42)
        assert table.get_item(nan2) == 42

    def test_nan_complex_real(self):
        nan1 = complex(float("nan"), 1)
        nan2 = complex(float("nan"), 1)
        other = complex(float("nan"), 2)
        assert nan1 is not nan2
        table = ht.PyObjectHashTable()
        table.set_item(nan1, 42)
        assert table.get_item(nan2) == 42
        with pytest.raises(KeyError, match=re.escape(repr(other))):
            table.get_item(other)

    def test_nan_complex_imag(self):
        nan1 = complex(1, float("nan"))
        nan2 = complex(1, float("nan"))
        other = complex(2, float("nan"))
        assert nan1 is not nan2
        table = ht.PyObjectHashTable()
        table.set_item(nan1, 42)
        assert table.get_item(nan2) == 42
        with pytest.raises(KeyError, match=re.escape(repr(other))):
            table.get_item(other)

    def test_nan_in_tuple(self):
        nan1 = (float("nan"),)
        nan2 = (float("nan"),)
        assert nan1[0] is not nan2[0]
        table = ht.PyObjectHashTable()
        table.set_item(nan1, 42)
        assert table.get_item(nan2) == 42

    def test_nan_in_nested_tuple(self):
        nan1 = (1, (2, (float("nan"),)))
        nan2 = (1, (2, (float("nan"),)))
        other = (1, 2)
        table = ht.PyObjectHashTable()
        table.set_item(nan1, 42)
        assert table.get_item(nan2) == 42
        with pytest.raises(KeyError, match=re.escape(repr(other))):
            table.get_item(other)

    def test_nan_in_namedtuple(self):
        T = namedtuple("T", ["x"])
        nan1 = T(float("nan"))
        nan2 = T(float("nan"))
        assert nan1.x is not nan2.x
        table = ht.PyObjectHashTable()
        table.set_item(nan1, 42)
        assert table.get_item(nan2) == 42

    def test_nan_in_nested_namedtuple(self):
        T = namedtuple("T", ["x", "y"])
        nan1 = T(1, (2, (float("nan"),)))
        nan2 = T(1, (2, (float("nan"),)))
        other = T(1, 2)
        table = ht.PyObjectHashTable()
        table.set_item(nan1, 42)
        assert table.get_item(nan2) == 42
        with pytest.raises(KeyError, match=re.escape(repr(other))):
            table.get_item(other)


class _WeakRefKey:
    # Hashable key that supports weakref (unlike built-in str).
    __slots__ = ("__weakref__", "name")

    def __init__(self, name):
        self.name = name

    def __hash__(self):
        return hash(self.name)

    def __eq__(self, other):
        return isinstance(other, _WeakRefKey) and self.name == other.name


def test_pyobject_hashtable_map_locations_refcount():
    # GH#21968
    # Verify that map_locations holds proper references to stored keys,
    # preventing use-after-free when the source array is deallocated.
    keys = [_WeakRefKey(f"key_{i}") for i in range(10)]
    values = np.array(keys, dtype=object)
    refs = [weakref.ref(k) for k in keys]

    table = ht.PyObjectHashTable(len(keys))
    table.map_locations(values)

    # The table must keep the keys alive after the source list/array are gone.
    del keys, values
    assert all(ref() is not None for ref in refs)

    del table
    assert all(ref() is None for ref in refs)


def test_pyobject_hashtable_set_item_refcount():
    # GH#21968
    key = _WeakRefKey("unique_key")
    ref = weakref.ref(key)

    table = ht.PyObjectHashTable(64)
    table.set_item(key, 0)

    del key
    assert ref() is not None

    del table
    assert ref() is None


def test_pyobject_hashtable_unique_refcount():
    # GH#21968
    keys = [_WeakRefKey(f"key_{i}") for i in range(5)]
    # Duplicate some keys so _unique exercises the "already seen" path too
    values = np.array(keys + keys[:2], dtype=object)
    refs = [weakref.ref(k) for k in keys]

    table = ht.PyObjectHashTable(len(keys))
    result = table.unique(values)

    # Both the table and the returned uniques array must keep the keys alive.
    del keys, values
    assert all(ref() is not None for ref in refs)

    del result, table
    assert all(ref() is None for ref in refs)


def test_hash_equal_tuple_with_nans():
    a = (float("nan"), (float("nan"), float("nan")))
    b = (float("nan"), (float("nan"), float("nan")))
    assert ht.object_hash(a) == ht.object_hash(b)
    assert ht.objects_are_equal(a, b)


def test_hash_equal_namedtuple_with_nans():
    T = namedtuple("T", ["x", "y"])
    a = T(float("nan"), (float("nan"), float("nan")))
    b = T(float("nan"), (float("nan"), float("nan")))
    assert ht.object_hash(a) == ht.object_hash(b)
    assert ht.objects_are_equal(a, b)


@pytest.mark.parametrize(
    "a, b",
    [
        (np.float64("nan"), np.float64("nan")),
        (np.float64("nan"), float("nan")),
        (np.float32("nan"), np.float64("nan")),
        (np.longdouble("nan"), float("nan")),
        (np.complex128(complex(np.nan, 1)), np.complex128(complex(np.nan, 1))),
        (np.complex64(complex(1, np.nan)), complex(1, np.nan)),
        (np.clongdouble(complex(np.nan, np.nan)), complex(np.nan, np.nan)),
        ((1, np.float32("nan")), (1, float("nan"))),
    ],
)
def test_hash_equal_numpy_nan_scalars(a, b):
    # GH#16632
    assert ht.object_hash(a) == ht.object_hash(b)
    assert ht.objects_are_equal(a, b)
    assert ht.objects_are_equal(b, a)


@pytest.mark.parametrize(
    "a, b",
    [
        (np.float64("nan"), complex(np.nan, 0)),
        (np.complex64(complex(np.nan, 1)), complex(np.nan, 2)),
        (np.float32("nan"), np.float64(1.0)),
    ],
)
def test_numpy_nan_scalars_not_equal(a, b):
    # GH#16632
    assert not ht.objects_are_equal(a, b)
    assert not ht.objects_are_equal(b, a)


def test_hash_equal_namedtuple_and_tuple():
    T = namedtuple("T", ["x", "y"])
    a = T(1, (2, 3))
    b = (1, (2, 3))
    assert ht.object_hash(a) == ht.object_hash(b)
    assert ht.objects_are_equal(a, b)


@pytest.mark.parametrize(
    "a, b",
    [(np.dtype("int64"), "int64"), (pd.CategoricalDtype(), "category")],
)
def test_objects_are_equal_requires_equal_hash(a, b):
    # GH#43581 equal objects with different hashes must not match, otherwise
    # lookups succeed or fail depending on where probing lands
    assert a == b
    assert ht.object_hash(a) != ht.object_hash(b)
    assert not ht.objects_are_equal(a, b)


@pytest.mark.parametrize("a, b", [(1, 1.0), (True, 1), (np.str_("a"), "a")])
def test_objects_are_equal_different_types_equal_hash(a, b):
    # GH#43581
    assert ht.object_hash(a) == ht.object_hash(b)
    assert ht.objects_are_equal(a, b)


def test_get_labels_groupby_for_Int64(writable):
    table = ht.Int64HashTable()
    vals = np.array([1, 2, -1, 2, 1, -1], dtype=np.int64)
    vals.flags.writeable = writable
    arr, unique = table.get_labels_groupby(vals)
    expected_arr = np.array([0, 1, -1, 1, 0, -1], dtype=np.intp)
    expected_unique = np.array([1, 2], dtype=np.int64)
    tm.assert_numpy_array_equal(arr, expected_arr)
    tm.assert_numpy_array_equal(unique, expected_unique)


def test_tracemalloc_works_for_StringHashTable():
    N = 1000
    keys = np.arange(N).astype(np.str_).astype(np.object_)
    with activated_tracemalloc():
        table = ht.StringHashTable()
        table.map_locations(keys)
        used = get_allocated_khash_memory()
        my_size = table.sizeof()
        assert used == my_size
        del table
        assert get_allocated_khash_memory() == 0


def test_tracemalloc_for_empty_StringHashTable():
    with activated_tracemalloc():
        table = ht.StringHashTable()
        used = get_allocated_khash_memory()
        my_size = table.sizeof()
        assert used == my_size
        del table
        assert get_allocated_khash_memory() == 0


@pytest.mark.parametrize("N", range(1, 110, 4))
def test_no_reallocation_StringHashTable(N):
    keys = np.arange(N).astype(np.str_).astype(np.object_)
    preallocated_table = ht.StringHashTable(N)
    n_buckets_start = preallocated_table.get_state()["n_buckets"]
    preallocated_table.map_locations(keys)
    n_buckets_end = preallocated_table.get_state()["n_buckets"]
    # original number of buckets was enough:
    assert n_buckets_start == n_buckets_end
    # check with clean table (not too much preallocated)
    clean_table = ht.StringHashTable()
    clean_table.map_locations(keys)
    assert n_buckets_start == clean_table.get_state()["n_buckets"]


@pytest.mark.parametrize(
    "keys",
    [
        ["", "\x00"],
        ["x\x00y", "x\x00z"],
        ["a", "a\x00", "a\x00\x00", "\x00a"],
        ["\x00" * 3, "\x00" * 4],
    ],
)
def test_StringHashTable_embedded_null(keys):
    # GH#34551 the table used to key on a NUL-terminated C string, so distinct
    #  values sharing a prefix up to their first NUL collapsed into one entry.
    arr = np.empty(len(keys), dtype=np.object_)
    arr[:] = keys

    table = ht.StringHashTable()
    table.map_locations(arr)
    assert len(table) == len(keys)
    for i, key in enumerate(keys):
        assert table.get_item(key) == i

    tm.assert_numpy_array_equal(
        table.get_indexer(arr), np.arange(len(keys), dtype=np.intp)
    )
    assert list(ht.StringHashTable().unique(arr)) == keys


@pytest.mark.parametrize(
    "table_type, dtype",
    [
        (ht.Float64HashTable, np.float64),
        (ht.Float32HashTable, np.float32),
        (ht.Complex128HashTable, np.complex128),
        (ht.Complex64HashTable, np.complex64),
    ],
)
class TestHashTableWithNans:
    def test_get_set_contains_len(self, table_type, dtype):
        index = float("nan")
        table = table_type()
        assert index not in table

        table.set_item(index, 42)
        assert len(table) == 1
        assert index in table
        assert table.get_item(index) == 42

        table.set_item(index, 41)
        assert len(table) == 1
        assert index in table
        assert table.get_item(index) == 41

    def test_map_locations(self, table_type, dtype):
        N = 10
        table = table_type()
        keys = np.full(N, np.nan, dtype=dtype)
        table.map_locations(keys)
        assert len(table) == 1
        assert table.get_item(np.nan) == N - 1

    def test_unique(self, table_type, dtype):
        N = 1020
        table = table_type()
        keys = np.full(N, np.nan, dtype=dtype)
        unique = table.unique(keys)
        assert np.all(np.isnan(unique)) and len(unique) == 1


def test_unique_for_nan_objects_floats():
    table = ht.PyObjectHashTable()
    keys = np.array([float("nan") for i in range(50)], dtype=np.object_)
    unique = table.unique(keys)
    assert len(unique) == 1


def test_unique_for_nan_objects_complex():
    table = ht.PyObjectHashTable()
    keys = np.array([complex(float("nan"), 1.0) for i in range(50)], dtype=np.object_)
    unique = table.unique(keys)
    assert len(unique) == 1


def test_unique_for_nan_objects_tuple():
    table = ht.PyObjectHashTable()
    keys = np.array(
        [1] + [(1.0, (float("nan"), 1.0)) for i in range(50)], dtype=np.object_
    )
    unique = table.unique(keys)
    assert len(unique) == 2


@pytest.mark.parametrize(
    "dtype",
    [
        np.object_,
        np.complex128,
        np.int64,
        np.uint64,
        np.float64,
        np.complex64,
        np.int32,
        np.uint32,
        np.float32,
        np.int16,
        np.uint16,
        np.int8,
        np.uint8,
        np.intp,
    ],
)
class TestHelpFunctions:
    def test_value_count(self, dtype, writable):
        N = 43
        expected = (np.arange(N) + N).astype(dtype)
        values = np.repeat(expected, 5)
        values.flags.writeable = writable
        keys, counts, _ = ht.value_count(values, False)
        tm.assert_numpy_array_equal(np.sort(keys), expected)
        assert np.all(counts == 5)

    def test_value_count_mask(self, dtype):
        if dtype == np.object_:
            pytest.skip("mask not implemented for object dtype")
        values = np.array([1] * 5, dtype=dtype)
        mask = np.zeros((5,), dtype=np.bool_)
        mask[1] = True
        mask[4] = True
        keys, counts, na_pos = ht.value_count(values, False, mask=mask)
        assert len(keys) == 2
        # NA is first seen after one distinct value, GH#23074
        assert na_pos == 1
        tm.assert_numpy_array_equal(counts, np.array([3, 2], dtype=np.int64))

    def test_value_count_stable(self, dtype, writable):
        # GH12679
        values = np.array([2, 1, 5, 22, 3, -1, 8]).astype(dtype)
        values.flags.writeable = writable
        keys, counts, _ = ht.value_count(values, False)
        tm.assert_numpy_array_equal(keys, values)
        assert np.all(counts == 1)

    def test_duplicated_first(self, dtype, writable):
        N = 100
        values = np.repeat(np.arange(N).astype(dtype), 5)
        values.flags.writeable = writable
        result = ht.duplicated(values)
        expected = np.ones_like(values, dtype=np.bool_)
        expected[::5] = False
        tm.assert_numpy_array_equal(result, expected)

    def test_ismember_yes(self, dtype, writable):
        N = 127
        arr = np.arange(N).astype(dtype)
        values = np.arange(N).astype(dtype)
        arr.flags.writeable = writable
        values.flags.writeable = writable
        result = ht.ismember(arr, values)
        expected = np.ones_like(values, dtype=np.bool_)
        tm.assert_numpy_array_equal(result, expected)

    def test_ismember_no(self, dtype):
        N = 17
        arr = np.arange(N).astype(dtype)
        values = (np.arange(N) + N).astype(dtype)
        result = ht.ismember(arr, values)
        expected = np.zeros_like(values, dtype=np.bool_)
        tm.assert_numpy_array_equal(result, expected)

    def test_get_indexer_non_unique(self, dtype, writable):
        N = 43
        values = np.repeat((np.arange(N) + N).astype(dtype), 3)
        targets = np.array([N + 1, N, 5], dtype=dtype)
        values.flags.writeable = writable
        targets.flags.writeable = writable
        if dtype in (np.object_, np.complex128, np.complex64):
            with pytest.raises(TypeError, match="(complex|object)"):
                ht.get_indexer_non_unique(values, targets, False)
            return
        expected = np.array([3, 4, 5, 0, 1, 2, -1], dtype=np.intp)
        expected_missing = np.array([2], dtype=np.intp)
        # full-scan path
        result, missing = ht.get_indexer_non_unique(values, targets, False)
        tm.assert_numpy_array_equal(result, expected)
        tm.assert_numpy_array_equal(missing, expected_missing)
        # values are sorted, so the searchsorted path gives the same answer
        result, missing = ht.get_indexer_non_unique(values, targets, True)
        tm.assert_numpy_array_equal(result, expected)
        tm.assert_numpy_array_equal(missing, expected_missing)

    def test_mode(self, dtype, writable):
        if dtype in (np.int8, np.uint8):
            N = 53
        else:
            N = 11111
        values = np.repeat(np.arange(N).astype(dtype), 5)
        values[0] = 42
        values.flags.writeable = writable
        result = ht.mode(values, False)[0]
        assert result == 42

    def test_mode_stable(self, dtype, writable):
        values = np.array([2, 1, 5, 22, 3, -1, 8]).astype(dtype)
        values.flags.writeable = writable
        keys = ht.mode(values, False)[0]
        tm.assert_numpy_array_equal(keys, values)


def test_modes_with_nans():
    # GH42688, nans aren't mangled
    nulls = [pd.NA, np.nan, pd.NaT, None]
    values = np.array([True] + nulls * 2, dtype=np.object_)
    modes = ht.mode(values, False)[0]
    assert modes.size == len(nulls)


def test_unique_label_indices_intp(writable):
    keys = np.array([1, 2, 2, 2, 1, 3], dtype=np.intp)
    keys.flags.writeable = writable
    result = ht.unique_label_indices(keys)
    expected = np.array([0, 1, 5], dtype=np.intp)
    tm.assert_numpy_array_equal(result, expected)


def test_unique_label_indices():
    a = np.random.default_rng(2).integers(1, 1 << 10, 1 << 15).astype(np.intp)

    left = ht.unique_label_indices(a)
    right = np.unique(a, return_index=True)[1]

    tm.assert_numpy_array_equal(left, right, check_dtype=False)

    a[np.random.default_rng(2).choice(len(a), 10)] = -1
    left = ht.unique_label_indices(a)
    right = np.unique(a, return_index=True)[1][1:]
    tm.assert_numpy_array_equal(left, right, check_dtype=False)


@pytest.mark.parametrize(
    "dtype",
    [
        np.float64,
        np.float32,
        np.complex128,
        np.complex64,
    ],
)
class TestHelpFunctionsWithNans:
    def test_value_count(self, dtype):
        values = np.array([np.nan, np.nan, np.nan], dtype=dtype)
        keys, counts, _ = ht.value_count(values, True)
        assert len(keys) == 0
        keys, counts, _ = ht.value_count(values, False)
        assert len(keys) == 1 and np.all(np.isnan(keys))
        assert counts[0] == 3

    def test_duplicated_first(self, dtype):
        values = np.array([np.nan, np.nan, np.nan], dtype=dtype)
        result = ht.duplicated(values)
        expected = np.array([False, True, True])
        tm.assert_numpy_array_equal(result, expected)

    def test_ismember_yes(self, dtype):
        arr = np.array([np.nan, np.nan, np.nan], dtype=dtype)
        values = np.array([np.nan, np.nan], dtype=dtype)
        result = ht.ismember(arr, values)
        expected = np.array([True, True, True], dtype=np.bool_)
        tm.assert_numpy_array_equal(result, expected)

    def test_ismember_no(self, dtype):
        arr = np.array([np.nan, np.nan, np.nan], dtype=dtype)
        values = np.array([1], dtype=dtype)
        result = ht.ismember(arr, values)
        expected = np.array([False, False, False], dtype=np.bool_)
        tm.assert_numpy_array_equal(result, expected)

    def test_mode(self, dtype):
        values = np.array([42, np.nan, np.nan, np.nan], dtype=dtype)
        assert ht.mode(values, True)[0] == 42
        assert np.isnan(ht.mode(values, False)[0])


def test_ismember_tuple_with_nans():
    # GH-41836
    values = np.empty(2, dtype=object)
    values[:] = [("a", float("nan")), ("b", 1)]
    comps = [("a", float("nan"))]

    result = isin(values, comps)
    expected = np.array([True, False], dtype=np.bool_)
    tm.assert_numpy_array_equal(result, expected)


def test_float_complex_int_are_equal_as_objects():
    values = ["a", 5, 5.0, 5.0 + 0j]
    comps = list(range(129))
    result = isin(np.array(values, dtype=object), np.asarray(comps))
    expected = np.array([False, True, True, True], dtype=np.bool_)
    tm.assert_numpy_array_equal(result, expected)


class HashEqAbort(BaseException):
    # GH 57052 - like KeyboardInterrupt or SystemExit, this is not an Exception,
    # so the hashtables must let it propagate
    pass


class hash_eq_raiser:
    # GH 57052
    def __init__(self, value, raise_hash=False, raise_eq=False):
        self.value = value
        self.raise_hash = raise_hash
        self.raise_eq = raise_eq

    def __hash__(self):
        if self.raise_hash:
            raise HashEqAbort(f"exception in {self!r}.__hash__")
        return hash(self.value)

    def __eq__(self, other):
        if self.raise_eq:
            raise HashEqAbort(f"exception in {self!r}.__eq__")
        return self.value == other.value

    def __repr__(self):
        return f"hash_eq_raiser({self.value}, {self.raise_hash}, {self.raise_eq})"


@pytest.mark.parametrize("raise1, raise2", list(product([True, False], repeat=2)))
def test_error_raised_from_hash_method_in_set_item(raise1, raise2):
    # GH 57052
    table = ht.PyObjectHashTable()

    key1 = hash_eq_raiser(value="hello1", raise_hash=raise1)
    key2 = hash_eq_raiser(value="hello2", raise_hash=raise2)

    if raise1:
        with pytest.raises(
            HashEqAbort, match=re.escape(f"exception in {key1!r}.__hash__")
        ):
            table.set_item(key1, 123)
    else:
        table.set_item(key1, 123)
        assert table.get_item(key1) == 123

    if raise2:
        with pytest.raises(
            HashEqAbort, match=re.escape(f"exception in {key2!r}.__hash__")
        ):
            table.set_item(key2, 456)
    else:
        table.set_item(key2, 456)
        assert table.get_item(key2) == 456


@pytest.mark.parametrize("raise1, raise2", list(product([True, False], repeat=2)))
def test_error_raised_from_hash_method_in_get_item(raise1, raise2):
    # GH 57052
    table = ht.PyObjectHashTable()

    key1 = hash_eq_raiser(value="hello1")
    key2 = hash_eq_raiser(value="hello2")

    table.set_item(key1, 123)
    table.set_item(key2, 456)

    key1.raise_hash = raise1
    key2.raise_hash = raise2

    if raise1:
        with pytest.raises(
            HashEqAbort, match=re.escape(f"exception in {key1!r}.__hash__")
        ):
            table.get_item(key1)
    else:
        assert table.get_item(key1) == 123

    if raise2:
        with pytest.raises(
            HashEqAbort, match=re.escape(f"exception in {key2!r}.__hash__")
        ):
            table.get_item(key2)
    else:
        assert table.get_item(key2) == 456


@pytest.mark.parametrize("do_raise", [True, False])
def test_error_raised_from_eq_method_in_set_item(do_raise):
    # GH 57052
    table = ht.PyObjectHashTable()

    key1 = hash_eq_raiser(value="hello", raise_eq=do_raise)
    key2 = hash_eq_raiser(value=key1.value)

    if do_raise:
        table.set_item(key1, 123)
        with pytest.raises(
            HashEqAbort, match=re.escape(f"exception in {key1!r}.__eq__")
        ):
            table.set_item(key2, 456)
    else:
        table.set_item(key2, 456)
        assert table.get_item(key2) == 456


@pytest.mark.parametrize("do_raise", [True, False])
def test_error_raised_from_eq_method_in_get_item(do_raise):
    # GH 57052
    table = ht.PyObjectHashTable()

    key1 = hash_eq_raiser(value="hello")
    key2 = hash_eq_raiser(value=key1.value)

    table.set_item(key1, 123)
    table.set_item(key2, 456)

    if do_raise:
        key1.raise_eq = True
        with pytest.raises(
            HashEqAbort, match=re.escape(f"exception in {key1!r}.__eq__")
        ):
            table.get_item(key2)
    else:
        # this looks odd but it is because key1.value == key2.value
        assert table.get_item(key1) == 456
        assert table.get_item(key2) == 456


# ismember goes through kh_pyset_t instead of PyObjectHashTable, so it needs
# the same coverage as the set_item / get_item tests above.


@pytest.mark.parametrize("do_raise", [True, False])
def test_error_raised_from_hash_method_in_ismember_values(do_raise):
    # GH 57052 - hashing a key while the set is built
    key1 = hash_eq_raiser(value="hello1", raise_hash=do_raise)
    key2 = hash_eq_raiser(value="hello2")

    arr = np.array([key1, key2], dtype=object)
    values = np.array([key1], dtype=object)

    if do_raise:
        with pytest.raises(
            HashEqAbort, match=re.escape(f"exception in {key1!r}.__hash__")
        ):
            ht.ismember(arr, values)
    else:
        expected = np.array([True, False], dtype=np.bool_)
        tm.assert_numpy_array_equal(ht.ismember(arr, values), expected)


@pytest.mark.parametrize("do_raise", [True, False])
def test_error_raised_from_hash_method_in_ismember_arr(do_raise):
    # GH 57052 - hashing a key while the set is looked up
    key1 = hash_eq_raiser(value="hello1")
    key2 = hash_eq_raiser(value="hello2")

    arr = np.array([key1, key2], dtype=object)
    values = np.array([key2], dtype=object)

    key1.raise_hash = do_raise

    if do_raise:
        with pytest.raises(
            HashEqAbort, match=re.escape(f"exception in {key1!r}.__hash__")
        ):
            ht.ismember(arr, values)
    else:
        expected = np.array([False, True], dtype=np.bool_)
        tm.assert_numpy_array_equal(ht.ismember(arr, values), expected)


@pytest.mark.parametrize("do_raise", [True, False])
def test_error_raised_from_eq_method_in_ismember_values(do_raise):
    # GH 57052 - comparing two colliding keys while the set is built
    key1 = hash_eq_raiser(value="hello", raise_eq=do_raise)
    key2 = hash_eq_raiser(value=key1.value)

    arr = np.array([key1], dtype=object)
    values = np.array([key1, key2], dtype=object)

    if do_raise:
        with pytest.raises(
            HashEqAbort, match=re.escape(f"exception in {key1!r}.__eq__")
        ):
            ht.ismember(arr, values)
    else:
        expected = np.array([True], dtype=np.bool_)
        tm.assert_numpy_array_equal(ht.ismember(arr, values), expected)


@pytest.mark.parametrize("do_raise", [True, False])
def test_error_raised_from_eq_method_in_ismember_arr(do_raise):
    # GH 57052 - comparing two colliding keys while the set is looked up
    key1 = hash_eq_raiser(value="hello")
    key2 = hash_eq_raiser(value=key1.value)

    arr = np.array([key2], dtype=object)
    values = np.array([key1], dtype=object)

    key1.raise_eq = do_raise

    if do_raise:
        with pytest.raises(
            HashEqAbort, match=re.escape(f"exception in {key1!r}.__eq__")
        ):
            ht.ismember(arr, values)
    else:
        # this looks odd but it is because key1.value == key2.value
        expected = np.array([True], dtype=np.bool_)
        tm.assert_numpy_array_equal(ht.ismember(arr, values), expected)


def test_ismember_does_not_leak_table_when_hash_raises():
    # GH 57052 - the set is freed even though the exception propagates
    key = hash_eq_raiser(value="hello", raise_hash=True)
    arr = np.array([key], dtype=object)

    with activated_tracemalloc():
        with pytest.raises(HashEqAbort, match="__hash__"):
            ht.ismember(arr, arr)
        assert get_allocated_khash_memory() == 0


@pytest.mark.parametrize("keep", ["first", "last", False])
def test_duplicated_does_not_leak_table_when_hash_raises(keep):
    key = hash_eq_raiser(value="hello", raise_hash=True)
    arr = np.array([key], dtype=object)

    with activated_tracemalloc():
        with pytest.raises(HashEqAbort, match="__hash__"):
            ht.duplicated(arr, keep=keep)
        assert get_allocated_khash_memory() == 0


def test_duplicated_keep_first_last_use_less_memory_than_keep_false():
    # GH#39799 only keep=False uses the values array of a map
    values = np.arange(10**5, dtype=np.int64)

    peaks = {}
    with activated_tracemalloc():
        for keep in ["first", "last", False]:
            tracemalloc.reset_peak()
            start = tracemalloc.get_traced_memory()[0]
            ht.duplicated(values, keep=keep)
            peaks[keep] = tracemalloc.get_traced_memory()[1] - start

    assert peaks["first"] < 0.75 * peaks[False]
    assert peaks["last"] < 0.75 * peaks[False]


# GH 57052, only BaseExceptions which are not Exceptions should propagate


class CustomKeyEqRaises:
    def __hash__(self):
        return 1

    def __eq__(self, other):
        raise RuntimeError("exception in __eq__")


class CustomKeyHashRaises:
    def __hash__(self):
        raise TypeError("exception in __hash__")


@pytest.mark.parametrize(
    "make_value",
    [
        # __eq__ raises when the shapes or lengths differ
        lambda i: np.arange(i + 1),
        lambda i: pd.Series(range(i + 1)),
        # bool(pd.NA) raises when the lists are compared
        lambda i: [pd.NA, i],
        lambda i: CustomKeyEqRaises(),
        lambda i: CustomKeyHashRaises(),
    ],
)
def test_exception_from_hash_or_eq_is_suppressed(make_value):
    # GH 57052
    values = np.empty(2, dtype=object)
    values[:] = [make_value(0), make_value(1)]
    ser = pd.Series(values, dtype=object)

    tm.assert_series_equal(ser.duplicated(), pd.Series([False, False]))
    tm.assert_numpy_array_equal(
        ser.value_counts().to_numpy(), np.array([1, 1], dtype=np.int64)
    )
    tm.assert_series_equal(ser[:1].isin(values[1:]), pd.Series([False]))


def test_base_exception_from_eq_propagates_from_public_api():
    # GH 57052
    key1 = hash_eq_raiser(value="hello", raise_eq=True)
    key2 = hash_eq_raiser(value=key1.value)
    ser = pd.Series([key1, key2], dtype=object)

    msg = re.escape(f"exception in {key1!r}.__eq__")
    with pytest.raises(HashEqAbort, match=msg):
        ser.duplicated()
    with pytest.raises(HashEqAbort, match=msg):
        ser.value_counts()
    with pytest.raises(HashEqAbort, match=msg):
        ser.isin([key1])
    with pytest.raises(HashEqAbort, match=msg):
        pd.Index([key1, key2]).get_loc(key2)


# Keys occur twice, so an insert that failed unnoticed shows up in the result
_INTS = np.tile(np.arange(1000, dtype=np.int64), 2)
_OBJS = np.tile(np.array([f"s{num}" for num in range(1000)], dtype=object), 2)
# More than kh_resize(table, len(keys)) holds at its load factor, so inserts grow it
_DISTINCT_INTS = np.arange(2000, dtype=np.int64)
# In the map methods a second occurrence would redo a failed insert
_DISTINCT_OBJS = _OBJS[:1000]
_CSV = "a\n" + "\n".join(_OBJS) + "\n"
# Spelled so that only the numeric na_values match, not their string forms
_CSV_FLOATS = "a\n" + "\n".join(f"{num}e0" for num in range(1000)) + "\n"
# Wide enough to be parsed in chunks, so the bad date makes earlier chunks fall back
_CSV_DATES = "\n".join(
    [
        "a" + ",c" * 64,
        *(f"2000-01-{1 + num % 28:02d}" + ",1" * 64 for num in range(9000)),
        "notadate" + ",1" * 64,
        "",
    ]
)
# Past what a table presized to SIZE_HINT_LIMIT holds, so that inserts still resize it
_N_PAST_SIZE_HINT = 1_700_000


def _many_ints():
    return np.arange(_N_PAST_SIZE_HINT, dtype=np.int64)


def _map_locations(table, keys):
    table.map_locations(keys)
    return len(table), table.lookup(keys)


def _map_keys_to_values(table, keys):
    table.map_keys_to_values(keys, keys)
    return len(table), table.lookup(keys)


def _set_items(table, keys):
    for pos, key in enumerate(keys):
        table.set_item(key, pos)
    return len(table), table.lookup(keys)


def _map_locations_masked(keys, mask):
    table = ht.Int64HashTable(uses_mask=True)
    table.map_locations(keys, mask)
    return len(table), table.lookup(keys, mask)


def _no_inputs():
    return ()


def _asof_backward_inputs():
    # the first left row inserts every right key, then each left row looks one up
    left_values = np.full(_N_PAST_SIZE_HINT, _N_PAST_SIZE_HINT, dtype=np.int64)
    return left_values, _many_ints(), _many_ints(), _many_ints()


def _asof_forward_inputs():
    # the last left row inserts every right key, then each left row looks one up
    left_values = np.full(_N_PAST_SIZE_HINT, -1, dtype=np.int64)
    return left_values, _many_ints(), _many_ints(), _many_ints()


_KHASH_ALLOC_CASES = {
    "Int64HashTable.unique": (
        ht,
        _no_inputs,
        lambda: ht.Int64HashTable().unique(_INTS),
    ),
    "Int64HashTable.factorize": (
        ht,
        _no_inputs,
        lambda: ht.Int64HashTable().factorize(_INTS),
    ),
    "Int64HashTable.map_locations": (
        ht,
        lambda: (_many_ints(),),
        lambda keys: _map_locations(ht.Int64HashTable(), keys),
    ),
    "Int64HashTable.map_locations-masked": (
        ht,
        lambda: (_many_ints(), np.zeros(_N_PAST_SIZE_HINT, dtype=bool)),
        _map_locations_masked,
    ),
    "Int64HashTable.get_labels_groupby": (
        ht,
        _no_inputs,
        lambda: ht.Int64HashTable().get_labels_groupby(_DISTINCT_INTS),
    ),
    "Int64HashTable.map_keys_to_values": (
        ht,
        lambda: (_many_ints(),),
        lambda keys: _map_keys_to_values(ht.Int64HashTable(), keys),
    ),
    "Int64HashTable.set_item": (
        ht,
        _no_inputs,
        lambda: _set_items(ht.Int64HashTable(), _INTS),
    ),
    "Float64HashTable.unique": (
        ht,
        _no_inputs,
        lambda: ht.Float64HashTable().unique(_INTS.astype(np.float64)),
    ),
    "StringHashTable.unique": (
        ht,
        _no_inputs,
        lambda: ht.StringHashTable().unique(_OBJS),
    ),
    "StringHashTable.factorize": (
        ht,
        _no_inputs,
        lambda: ht.StringHashTable().factorize(_OBJS),
    ),
    "StringHashTable.map_locations": (
        ht,
        _no_inputs,
        lambda: _map_locations(ht.StringHashTable(), _DISTINCT_OBJS),
    ),
    "StringHashTable.set_item": (
        ht,
        _no_inputs,
        lambda: _set_items(ht.StringHashTable(), _OBJS),
    ),
    "PyObjectHashTable.unique": (
        ht,
        _no_inputs,
        lambda: ht.PyObjectHashTable().unique(_OBJS),
    ),
    "PyObjectHashTable.factorize": (
        ht,
        _no_inputs,
        lambda: ht.PyObjectHashTable().factorize(_OBJS),
    ),
    "PyObjectHashTable.map_locations": (
        ht,
        _no_inputs,
        lambda: _map_locations(ht.PyObjectHashTable(), _DISTINCT_OBJS),
    ),
    "PyObjectHashTable.set_item": (
        ht,
        _no_inputs,
        lambda: _set_items(ht.PyObjectHashTable(), _OBJS),
    ),
    "value_count-int64": (
        ht,
        _no_inputs,
        lambda: ht.value_count(_INTS, False),
    ),
    "value_count-int64-distinct": (
        ht,
        _no_inputs,
        lambda: ht.value_count(_DISTINCT_INTS, False),
    ),
    "value_count-object": (
        ht,
        _no_inputs,
        lambda: ht.value_count(_OBJS, False),
    ),
    "duplicated-int64": (
        ht,
        lambda: (np.tile(_many_ints(), 2),),
        lambda keys: ht.duplicated(keys, keep="first"),
    ),
    "duplicated-int64-keep_false": (
        ht,
        lambda: (np.tile(_many_ints(), 2),),
        lambda keys: ht.duplicated(keys, keep=False),
    ),
    "duplicated-object": (
        ht,
        lambda: (np.tile(_many_ints().astype(object), 2),),
        lambda keys: ht.duplicated(keys, keep="first"),
    ),
    "ismember-int64": (
        ht,
        _no_inputs,
        lambda: ht.ismember(_DISTINCT_INTS, _DISTINCT_INTS),
    ),
    "ismember-object": (
        ht,
        _no_inputs,
        lambda: ht.ismember(
            _DISTINCT_INTS.astype(object), _DISTINCT_INTS.astype(object)
        ),
    ),
    "get_indexer_non_unique": (
        ht,
        lambda: (np.tile(_many_ints(), 2), np.tile(_many_ints(), 2)),
        lambda values, targets: ht.get_indexer_non_unique(values, targets, False),
    ),
    "unique_label_indices": (
        ht,
        lambda: (np.tile(_many_ints(), 2).astype(np.intp),),
        ht.unique_label_indices,
    ),
    "unique_deltas": (
        libalgos,
        _no_inputs,
        lambda: libalgos.unique_deltas(np.cumsum(_INTS + 1)),
    ),
    "asof_join_backward": (
        libjoin,
        _asof_backward_inputs,
        lambda left, right, left_by, right_by: libjoin.asof_join_backward_on_X_by_Y(
            left, right, left_by, right_by, True
        ),
    ),
    "asof_join_backward-not_exact": (
        libjoin,
        _asof_backward_inputs,
        lambda left, right, left_by, right_by: libjoin.asof_join_backward_on_X_by_Y(
            left, right, left_by, right_by, False
        ),
    ),
    "asof_join_forward": (
        libjoin,
        _asof_forward_inputs,
        lambda left, right, left_by, right_by: libjoin.asof_join_forward_on_X_by_Y(
            left, right, left_by, right_by, True
        ),
    ),
    "asof_join_forward-not_exact": (
        libjoin,
        _asof_forward_inputs,
        lambda left, right, left_by, right_by: libjoin.asof_join_forward_on_X_by_Y(
            left, right, left_by, right_by, False
        ),
    ),
    "read_csv-object": (
        libparsers,
        _no_inputs,
        lambda: pd.read_csv(StringIO(_CSV), dtype=object),
    ),
    "read_csv-category": (
        libparsers,
        _no_inputs,
        lambda: pd.read_csv(StringIO(_CSV), dtype="category"),
    ),
    "read_csv-na_values": (
        libparsers,
        _no_inputs,
        lambda: pd.read_csv(StringIO(_CSV), na_values=list(_OBJS)),
    ),
    "read_csv-parse_dates_fallback": (
        libparsers,
        _no_inputs,
        lambda: pd.read_csv(StringIO(_CSV_DATES), parse_dates=["a"]),
    ),
    "read_csv-float_na_values": (
        libparsers,
        _no_inputs,
        lambda: pd.read_csv(
            StringIO(_CSV_FLOATS), na_values=_INTS.astype(float).tolist()
        ),
    ),
}


@pytest.mark.parametrize(
    "module, make_inputs, func",
    _KHASH_ALLOC_CASES.values(),
    ids=_KHASH_ALLOC_CASES.keys(),
)
def test_khash_allocation_failure(module, make_inputs, func):
    # GH#32907 fail each khash allocation in turn: the call must raise MemoryError
    # or, where a failed resize is harmless, still return the right result. Either
    # way nothing may leak.
    inputs = make_inputs()
    with activated_tracemalloc():
        expected = func(*inputs)
        n_raised = 0
        for countdown in count(1):
            module._set_khash_alloc_fail_countdown(countdown)
            try:
                result = func(*inputs)
            except MemoryError:
                n_raised += 1
                continue
            finally:
                remaining = module._set_khash_alloc_fail_countdown(0)
            tm.assert_equal(result, expected)
            if remaining > 0:
                # no allocation failed, so every allocation has been covered
                break
        assert n_raised > 0
        # results can hold tables of their own, such as index engines
        del expected, result
        assert get_allocated_khash_memory() == 0
