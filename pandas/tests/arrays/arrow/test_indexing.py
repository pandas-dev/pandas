from __future__ import annotations

from datetime import (
    date,
    time,
)
from decimal import Decimal
from fractions import Fraction
import re

import numpy as np
import pytest

from pandas.errors import Pandas4Warning

from pandas.core.dtypes.dtypes import (
    ArrowDtype,
)

import pandas as pd
import pandas._testing as tm

pa = pytest.importorskip("pyarrow")
pc = pytest.importorskip("pyarrow.compute")

from pandas.core.arrays.arrow.array import ArrowExtensionArray


def test_setitem_null_slice(data):
    # GH50248
    orig = data.copy()

    result = orig.copy()
    result[:] = data[0]
    expected = ArrowExtensionArray._from_sequence(
        [data[0]] * len(data),
        dtype=data.dtype,
    )
    tm.assert_extension_array_equal(result, expected)

    result = orig.copy()
    result[:] = data[::-1]
    expected = data[::-1]
    tm.assert_extension_array_equal(result, expected)

    result = orig.copy()
    result[:] = data.tolist()
    expected = data
    tm.assert_extension_array_equal(result, expected)


@pytest.mark.parametrize(
    "dtype, np_dtype",
    [
        ("int64[pyarrow]", "int64"),
        ("uint8[pyarrow]", "uint8"),
        ("double[pyarrow]", "float64"),
        ("timestamp[ns][pyarrow]", "M8[ns]"),
        ("duration[ns][pyarrow]", "m8[ns]"),
    ],
)
def test_setitem_null_slice_no_alias(dtype, np_dtype):
    # GH#67990 the null-slice fast path must not adopt a buffer the caller owns
    expected = pd.array(np.array([10, 20, 30]).astype(np_dtype), dtype=dtype)

    np_values = np.array([10, 20, 30]).astype(np_dtype)
    arr = pd.array([None] * 3, dtype=dtype)
    arr[:] = np_values
    np_values[0] = np_values[1]
    tm.assert_extension_array_equal(arr, expected)

    ser = pd.Series(np.array([10, 20, 30]).astype(np_dtype))
    arr = pd.array([None] * 3, dtype=dtype)
    arr[:] = ser
    ser.iloc[0] = ser.iloc[1]
    tm.assert_extension_array_equal(arr, expected)


def test_setitem_null_slice_no_alias_masked():
    # GH#67990 masked arrays are zero-copy through __arrow_array__
    arr = pd.array([None] * 3, dtype="int64[pyarrow]")
    values = pd.array([10, 20, 30], dtype="Int64")
    arr[:] = values
    values[0] = -1
    expected = pd.array([10, 20, 30], dtype="int64[pyarrow]")
    tm.assert_extension_array_equal(arr, expected)


@pytest.mark.parametrize(
    "wrap",
    [
        lambda np_values: pa.array(np_values),
        lambda np_values: pa.chunked_array([pa.array(np_values)]),
        lambda np_values: pa.chunked_array(
            [pa.array(np_values[:1]), pa.array(np_values[1:])]
        ),
        lambda np_values: ArrowExtensionArray(pa.array(np_values)),
        lambda np_values: pd.Series(
            ArrowExtensionArray(pa.array(np_values)), copy=False
        ),
    ],
    ids=["array", "chunked", "chunked_multi", "extension_array", "series"],
)
def test_setitem_null_slice_no_alias_pyarrow(wrap):
    # GH#67990 a pyarrow array is immutable, but its buffers can still be
    #  zero-copy over a numpy array the caller owns
    np_values = np.array([10, 20, 30], dtype="int64")
    arr = pd.array([None] * 3, dtype="int64[pyarrow]")
    value = wrap(np_values)
    arr[:] = value
    np_values[0] = -1
    expected = pd.array([10, 20, 30], dtype="int64[pyarrow]")
    tm.assert_extension_array_equal(arr, expected)
    # assert_extension_array_equal ignores chunking, so pin it separately
    assert arr._pa_array.num_chunks == getattr(value, "num_chunks", 1)


@pytest.mark.parametrize(
    "dtype",
    [
        pd.StringDtype("pyarrow", na_value=np.nan),
        "string[pyarrow]",
        "binary[pyarrow]",
        ArrowDtype(pa.large_string()),
        ArrowDtype(pa.large_binary()),
    ],
)
def test_setitem_null_slice_string_stays_zero_copy(dtype):
    # GH#67990 the aliasing fix must not undo GH#64529/GH#64530: pa.array never
    #  packs character data into caller-owned memory, so it is not copied here
    is_binary = "binary" in str(dtype)
    values = pd.array(
        [b"a", b"bb", b"ccc"] if is_binary else ["a", "bb", "ccc"], dtype=dtype
    )
    arr = pd.array([None] * 3, dtype=dtype)
    arr[:] = values
    # the character data is the last buffer for every one of these layouts
    assert (
        arr._pa_array.chunks[0].buffers()[-1].address
        == values._pa_array.chunks[0].buffers()[-1].address
    )


def test_setitem_null_slice_no_alias_dictionary():
    # GH#67990 pa.concat_arrays reuses the dictionary child, so the values half
    #  of a dictionary type needs copying too
    dtype = ArrowDtype(pa.dictionary(pa.int32(), pa.int64()))
    np_values = np.array([100, 200], dtype="int64")
    indices = pa.array(np.array([0, 1, 0], dtype="int32"))
    value = pa.DictionaryArray.from_arrays(indices, pa.array(np_values))

    arr = pd.array(value, dtype=dtype)
    arr[:] = value
    np_values[0] = -1
    expected = pd.array(
        pa.DictionaryArray.from_arrays(indices, pa.array([100, 200], type=pa.int64())),
        dtype=dtype,
    )
    tm.assert_extension_array_equal(arr, expected)


DICTIONARY_VALUES = [
    pytest.param(pa.array(["a", "b", None, "b"]), "z", id="string"),
    pytest.param(pa.array([2**53 + 1, 2, None, 2]), 9, id="int64"),
    pytest.param(pa.array([2**64 - 1, 2, None, 2], type=pa.uint64()), 9, id="uint64"),
    pytest.param(pa.array([1.5, 2.5, None, 2.5]), 9.5, id="float64"),
]


def _dictionary_series(values, chunks, null_encoding):
    # "sliced" chunks share one dictionary, "separate" ones each have their own
    encoded = values.dictionary_encode(null_encoding=null_encoding)
    parts = {
        "single": [encoded],
        "sliced": [encoded[:1], encoded[1:]],
        "separate": [
            part.dictionary_encode(null_encoding=null_encoding)
            for part in [values[:2], values[2:]]
        ],
    }[chunks]
    return pd.Series(ArrowExtensionArray(pa.chunked_array(parts)), copy=False)


@pytest.mark.parametrize("values, other", DICTIONARY_VALUES)
@pytest.mark.parametrize("chunks", ["single", "sliced", "separate"])
@pytest.mark.parametrize("null_encoding", ["mask", "encode"])
@pytest.mark.parametrize("key", [np.array([False, True, False, True]), [1, 3]])
@pytest.mark.parametrize(
    "box",
    [pytest.param(lambda o: o, id="scalar"), pytest.param(lambda o: [o, o], id="list")],
)
def test_dictionary_setitem_keeps_missing(
    values, other, chunks, null_encoding, key, box, indexer_sli
):
    # _replace_with_mask fell back to NumPy for dictionaries, where
    #  ChunkedArray.to_numpy turns a dictionary null into a dictionary value
    ser = _dictionary_series(values, chunks, null_encoding)
    dtype = ser.dtype
    indexer_sli(ser)[key] = box(other)
    assert ser.array._pa_array.type == dtype.pyarrow_dtype
    assert ser.array._pa_array.to_pylist() == [values[0].as_py(), other, None, other]


@pytest.mark.parametrize("values, other", DICTIONARY_VALUES)
@pytest.mark.parametrize("chunks", ["single", "sliced", "separate"])
@pytest.mark.parametrize("null_encoding", ["mask", "encode"])
@pytest.mark.parametrize(
    "func",
    [
        pytest.param(
            lambda ser, o: ser.where([True, False, True, False], o), id="where"
        ),
        pytest.param(
            lambda ser, o: ser.mask(
                [False, True, False, True], np.array([o] * 4, dtype=object)
            ),
            id="mask_ndarray",
        ),
    ],
)
def test_dictionary_where_keeps_missing(values, other, chunks, null_encoding, func):
    ser = _dictionary_series(values, chunks, null_encoding)
    result = func(ser, other)
    assert result.dtype == ser.dtype
    assert result.array._pa_array.to_pylist() == [
        values[0].as_py(),
        other,
        None,
        other,
    ]


@pytest.mark.parametrize("values, other", DICTIONARY_VALUES)
@pytest.mark.parametrize("chunks", ["single", "sliced", "separate"])
@pytest.mark.parametrize("null_encoding", ["mask", "encode"])
def test_dictionary_replace_keeps_missing(
    values, other, chunks, null_encoding, request
):
    if (
        chunks == "separate"
        and null_encoding == "encode"
        and values.type == pa.uint64()
    ):
        request.applymarker(
            pytest.mark.xfail(
                raises=pa.ArrowInvalid,
                reason="comparing to 2 falls back to to_numpy, which cannot unify "
                "dictionaries holding a null",
            )
        )
    ser = _dictionary_series(values, chunks, null_encoding)
    result = ser.replace(ser.iloc[1], other)
    assert result.dtype == ser.dtype
    assert result.array._pa_array.to_pylist() == [
        values[0].as_py(),
        other,
        None,
        other,
    ]


@pytest.mark.parametrize("distinguish_nan_and_na", [False, True])
@pytest.mark.parametrize("other", [np.nan, [np.nan, 9.5]])
def test_dictionary_replace_with_mask_nan(other, distinguish_nan_and_na):
    # a dictionary agrees with its value type on whether NaN is missing
    values = pa.array([1.5, np.nan, None, 1.5], from_pandas=False)
    mask = np.array([False, True, False, True])
    with pd.option_context("future.distinguish_nan_and_na", distinguish_nan_and_na):
        ser = pd.Series(ArrowExtensionArray(values.dictionary_encode()), copy=False)
        ser[mask] = other
        expected = pd.Series(ArrowExtensionArray(values), copy=False)
        expected[mask] = other

    result = ser.array._pa_array
    assert pa.types.is_dictionary(result.type)
    expected = expected.array._pa_array
    assert result.cast(pa.float64()).is_null().equals(expected.is_null())
    assert pc.is_nan(result.cast(pa.float64())).equals(pc.is_nan(expected))


def test_dictionary_replace_with_mask_chunks_exceed_index_type():
    # each chunk is encoded on its own: together the chunks can hold more
    #  values than the index type addresses
    values = [f"a{i}" for i in range(100)], [f"b{i}" for i in range(100)]
    chunks = [
        pa.DictionaryArray.from_arrays(pa.array(range(100), pa.int8()), pa.array(v))
        for v in values
    ]
    ser = pd.Series(ArrowExtensionArray(pa.chunked_array(chunks)), copy=False)
    ser[np.arange(200) == 150] = "a0"
    result = ser.array._pa_array
    assert result.type == pa.dictionary(pa.int8(), pa.string())
    assert result.to_pylist() == [*values[0], *values[1][:50], "a0", *values[1][51:]]


@pytest.mark.parametrize(
    "value",
    [
        pytest.param(False, id="scalar"),
        pytest.param([False, True, True, False, False, True, False], id="list"),
    ],
)
def test_dictionary_replace_with_mask_bool_chunks(value):
    # GH#52059 the decoded values take the same path as boolean data, where
    #  pc.replace_with_mask gives wrong values for some chunk layouts
    parts = [[True, True, False], [None, True, False, True, None], [True, False, True]]
    arr = pa.chunked_array([pa.array(part).dictionary_encode() for part in parts])
    ser = pd.Series(ArrowExtensionArray(arr), copy=False)
    dtype = ser.dtype
    mask = np.array([1, 0, 1, 1, 0, 1, 0, 1, 0, 1, 1], dtype=bool)
    ser[mask] = value
    values = iter(value if isinstance(value, list) else [value] * mask.sum())
    flat = [x for part in parts for x in part]
    expected = [next(values) if m else x for m, x in zip(mask, flat, strict=True)]
    assert ser.array._pa_array.type == dtype.pyarrow_dtype
    assert [None if pd.isna(x) else x for x in ser] == expected


def test_dictionary_replace_with_mask_null_value_type():
    # GH#66703 the decoded null type takes the same path as null data, which
    #  pc.replace_with_mask aborts on for pyarrow < 25
    arr = ArrowExtensionArray(
        pa.DictionaryArray.from_arrays(
            pa.array([None, None, None], pa.int32()), pa.array([], pa.null())
        )
    )
    dtype = arr.dtype
    arr[np.array([True, False, True])] = arr[:2]
    assert arr._pa_array.type == dtype.pyarrow_dtype
    assert arr.isna().all()


@pytest.mark.parametrize("kind", ["list", "struct"])
def test_setitem_null_slice_no_alias_nested(kind):
    # GH#67990 pa.concat_arrays does copy a nested type's children, which is why
    #  only dictionary needs the special case above
    np_values = np.array([1, 2, 3, 4], dtype="int64")
    child = pa.array(np_values)
    if kind == "list":
        value = pa.ListArray.from_arrays(pa.array([0, 2, 4], type=pa.int32()), child)
        expected_data = [[1, 2], [3, 4]]
    else:
        value = pa.StructArray.from_arrays([child], names=["x"])
        expected_data = [{"x": 1}, {"x": 2}, {"x": 3}, {"x": 4}]
    dtype = ArrowDtype(value.type)

    arr = pd.array(value, dtype=dtype)
    arr[:] = value
    np_values[0] = -1
    assert arr.tolist() == expected_data


def test_setitem_length1_ndarray_single_row():
    # GH#69443 setitem_inplace unwraps a length-1 ndarray to 0-d, which
    #  pa.scalar rejected
    df = pd.DataFrame({"A": pd.array([5000.0], dtype="double[pyarrow]")})
    df.loc[:, "A"] = df["A"].astype(float).round(6)
    expected = pd.DataFrame({"A": pd.array([5000.0], dtype="double[pyarrow]")})
    tm.assert_frame_equal(df, expected)

    # the same unwrap broadcasts a length-1 array, as it does for NumPy dtypes
    df2 = pd.DataFrame({"A": pd.array([1.0, 2.0], dtype="double[pyarrow]")})
    df2.loc[:, "A"] = np.array([7.5])
    expected2 = pd.DataFrame({"A": pd.array([7.5, 7.5], dtype="double[pyarrow]")})
    tm.assert_frame_equal(df2, expected2)

    # a 0-d value passed straight to the array, not only via the manager
    arr = pd.array([1.0, 2.0], dtype="double[pyarrow]")
    arr[:] = np.array(3.5)
    assert arr.tolist() == [3.5, 3.5]

    df_ts = pd.DataFrame(
        {"A": pd.array([pd.Timestamp("2020-01-01")], dtype="timestamp[ns][pyarrow]")}
    )
    df_ts.loc[:, "A"] = np.array(["2020-01-02"], dtype="datetime64[ns]")
    expected_ts = pd.DataFrame(
        {"A": pd.array([pd.Timestamp("2020-01-02")], dtype="timestamp[ns][pyarrow]")}
    )
    tm.assert_frame_equal(df_ts, expected_ts)

    # string[pyarrow] validates before boxing, so a 0-d value has to be unboxed
    #  there too
    df3 = pd.DataFrame({"A": pd.array(["x"], dtype="string[pyarrow]")})
    df3.loc[:, "A"] = np.array(["y"])
    expected3 = pd.DataFrame({"A": pd.array(["y"], dtype="string[pyarrow]")})
    tm.assert_frame_equal(df3, expected3)

    df_bad = pd.DataFrame({"A": pd.array([1.0], dtype="double[pyarrow]")})
    with pytest.raises(TypeError, match="Invalid value"):
        df_bad.loc[:, "A"] = np.array(["not-a-float"])


def test_setitem_null_slice_cow():
    # GH#67990 full-slice assignment must not tie the two frames together
    df = pd.DataFrame({"a": pd.array([1, 2, 3], dtype="int64[pyarrow]")})
    other = pd.DataFrame({"b": [10, 20, 30]})
    df.loc[:, "a"] = other["b"]
    other.iloc[0, 0] = -777
    expected = pd.DataFrame({"a": pd.array([10, 20, 30], dtype="int64[pyarrow]")})
    tm.assert_frame_equal(df, expected)


def test_setitem_invalid_dtype(data):
    # GH50248
    pa_type = data._pa_array.type
    if pa.types.is_string(pa_type) or pa.types.is_binary(pa_type):
        fill_value = 123
        err = TypeError
        msg = "Invalid value '123' for dtype"
    elif (
        pa.types.is_integer(pa_type)
        or pa.types.is_floating(pa_type)
        or pa.types.is_boolean(pa_type)
    ):
        fill_value = "foo"
        err = pa.ArrowInvalid
        msg = "Could not convert"
    else:
        fill_value = "foo"
        err = TypeError
        msg = "Invalid value 'foo' for dtype"
    with pytest.raises(err, match=msg):
        data[:] = fill_value


@pytest.mark.parametrize(
    "target_tz, value_tz", [(None, "America/New_York"), ("America/New_York", None)]
)
@pytest.mark.parametrize("as_pydatetime", [False, True])
def test_setitem_timestamp_tz_mismatch_raises(target_tz, value_tz, as_pydatetime):
    # GH#69029 the value was stored as its UTC offset, which under a target of the
    #  other tz-awareness names a different instant. A plain datetime.datetime is
    #  reinterpreted the same way, so the guard is on datetime, not on Timestamp
    arr = pd.array([1, None], dtype=ArrowDtype(pa.timestamp("ns", tz=target_tz)))
    value = pd.Timestamp("2016-01-01", tz=value_tz)
    if as_pydatetime:
        value = value.to_pydatetime()
    msg = re.escape(f"Invalid value '{value}' for dtype '{arr.dtype}'")

    with pytest.raises(TypeError, match=msg):
        arr[0] = value
    with pytest.raises(TypeError, match=msg):
        arr[:1] = value
    with pytest.raises(TypeError, match=msg):
        pd.Series(arr).fillna(value)
    with pytest.raises(TypeError, match=msg):
        pd.Series(arr).where([False, True], value)
    with pytest.raises(TypeError, match=msg):
        pd.Series(arr).mask([True, False], value)
    with pytest.raises(TypeError, match=msg):
        # to_replace has to match, or nothing reaches the boxing step
        pd.Series(arr).replace(arr[0], value)
    with pytest.raises(TypeError, match=msg):
        # take() fills through _validate_setitem_value, so reindex is guarded too
        pd.Series(arr).reindex([0, 1, 2], fill_value=value)


@pytest.mark.parametrize(
    "target_tz, value_tz", [(None, "America/New_York"), ("America/New_York", None)]
)
def test_setitem_pa_scalar_tz_mismatch_raises(target_tz, value_tz):
    # GH#69029 a pa.Scalar skips the datetime guard and reaches the boundary at the
    #  trailing cast instead; a null still crosses, since it names no instant
    arr = pd.array([1, None], dtype=ArrowDtype(pa.timestamp("ns", tz=target_tz)))
    value = pa.scalar(pd.Timestamp("2016-01-01", tz=value_tz))

    msg = re.escape(f"Invalid value '{value}' for dtype '{arr.dtype}'")
    with pytest.raises(TypeError, match=msg):
        arr[0] = value

    arr[0] = pa.scalar(None, type=pa.timestamp("ns", tz=value_tz))
    assert arr[0] is pd.NA


def test_setitem_timestamp_other_tz_converts():
    # GH#69029 two tz-aware operands name the same instant, so this is not a mismatch
    arr = pd.array(
        [1, None], dtype=ArrowDtype(pa.timestamp("ns", tz="America/New_York"))
    )
    arr[0] = pd.Timestamp("2016-01-01 00:00", tz="UTC")
    assert arr[0] == pd.Timestamp("2015-12-31 19:00", tz="America/New_York")


@pytest.mark.parametrize(
    "value",
    [
        pd.date_range("2016-01-01", periods=3, tz="UTC")._data,
        pd.date_range("2016-01-01", periods=3)._data,
        pd.timedelta_range("1D", periods=3)._data,
        pd.period_range("2016-01-01", periods=3, freq="D")._data,
        np.array(["2016-01-01"] * 3, dtype="M8[ns]"),
        np.array([1, 2, 3], dtype="m8[s]"),
        pd.array([date(2016, 1, 1)] * 3, dtype=ArrowDtype(pa.date32())),
        pd.array([time(1, 2)] * 3, dtype=ArrowDtype(pa.time64("us"))),
        pa.array([1, 2, 3], type=pa.timestamp("us")),
        pd.Timestamp("2016-01-01"),
        pd.Timedelta("1D"),
        date(2016, 1, 1),
        time(1, 2),
    ],
)
def test_setitem_temporal_into_numeric_raises(value):
    # GH#68419 pyarrow would convert these into the integer storage instead of
    #  raising the way every other dtype does
    arr = pd.array([1, 2, 3], dtype="int64[pyarrow]")
    with pytest.raises(TypeError, match="Invalid value"):
        arr[:] = value

    ser = pd.Series([1, 2, 3], dtype="int64[pyarrow]")
    with pytest.raises(TypeError, match="Invalid value"):
        ser.iloc[:] = value


@pytest.mark.parametrize("dtype", ["timestamp[ns][pyarrow]", "duration[ns][pyarrow]"])
@pytest.mark.parametrize("value", [np.array([1, 2, 3]), np.array([1.0, 2.0, 3.0]), 1])
def test_setitem_numeric_into_temporal_raises(dtype, value):
    # GH#68419 mirror of test_setitem_temporal_into_numeric_raises
    arr = pd.array([1, 2, 3], dtype=dtype)
    with pytest.raises(TypeError, match="Invalid value"):
        arr[:] = value


@pytest.mark.parametrize("dtype", ["timestamp[ns][pyarrow]", "duration[ns][pyarrow]"])
def test_setitem_oversized_int_scalar_into_temporal_raises(dtype):
    # GH#68419 an int too wide for any integer dtype infers to object, which would
    #  leave it unsettled; numpy M8/m8 raise this same TypeError for it
    arr = pd.array([1, 2, 3], dtype=dtype)
    with pytest.raises(TypeError, match="Invalid value"):
        arr[0] = 2**70


def test_setitem_decimal_scalar_into_temporal_raises():
    # GH#68419 infer_dtype_from_scalar maps a Decimal to object, which would leave
    #  the scalar reinterpreting while the decimal128 array form raises
    arr = pd.array([1, 2, 3], dtype="timestamp[ns][pyarrow]")
    with pytest.raises(TypeError, match="Invalid value"):
        arr[0] = Decimal(1)


def test_setitem_decimal_scalar_into_decimal_self_accepted():
    # GH#68419 counterpart of test_setitem_decimal_scalar_into_temporal_raises
    dtype = ArrowDtype(pa.decimal128(10, 2))
    arr = pd.array([Decimal("1.00")] * 2, dtype=dtype)
    arr[0] = Decimal("2.00")
    tm.assert_extension_array_equal(
        arr, pd.array([Decimal("2.00"), Decimal("1.00")], dtype=dtype)
    )


@pytest.mark.parametrize(
    "value",
    [
        pd.DatetimeIndex(["2017-01-01"] * 3)._data,
        np.array(["2017-01-01"] * 3, dtype="M8[ns]"),
        np.array(["2017-01-01"] * 3, dtype="U10"),
        np.array(["2017-01-01"] * 3, dtype=object),
        pd.arrays.SparseArray(np.array(["2017-01-01"] * 3, dtype="M8[ns]")),
        pd.Categorical(pd.DatetimeIndex(["2017-01-01"] * 3)),
        pd.array(["2017-01-01"] * 3, dtype="string"),
        pd.array(["2017-01-01"] * 3, dtype=ArrowDtype(pa.string())),
        pd.array(["2017-01-01"] * 3, dtype=ArrowDtype(pa.large_string())),
        pd.array(
            [pd.Timestamp("2017-01-01")] * 3, dtype="timestamp[ns][pyarrow]"
        ).astype(ArrowDtype(pa.dictionary(pa.int32(), pa.timestamp("ns")))),
        pd.Timestamp("2017-01-01"),
    ],
)
def test_setitem_temporal_still_accepted(value):
    # GH#68419 the temporal check must not reject what already worked; a dtype
    #  it cannot classify has to fall through rather than count as non-temporal
    arr = pd.array([pd.Timestamp("2016-01-01")] * 3, dtype="timestamp[ns][pyarrow]")
    arr[:] = value
    expected = pd.array(
        [pd.Timestamp("2017-01-01")] * 3, dtype="timestamp[ns][pyarrow]"
    )
    tm.assert_extension_array_equal(arr, expected)


@pytest.mark.parametrize(
    "pa_type", [pa.dictionary(pa.int32(), pa.timestamp("ns")), pa.string()]
)
def test_setitem_temporal_into_unsettled_self_accepted(pa_type):
    # GH#68419 the self side is three-state too: a dictionary self is temporal
    #  via its value_type, and a string self settles nothing
    dtype = ArrowDtype(pa_type)
    arr = pd.array([pd.Timestamp("2016-01-01")] * 3, dtype="timestamp[ns][pyarrow]")
    arr = arr.astype(dtype)
    value = pd.DatetimeIndex(["2017-01-01"] * 3)._data
    if pa.types.is_dictionary(pa_type):
        # pyarrow cannot build a dictionary array from a numpy-backed value
        value = pd.array(value, dtype="timestamp[ns][pyarrow]").astype(dtype)
    arr[:] = value
    assert arr.dtype == dtype
    assert not arr.isna().any()
    expected = pd.Timestamp("2017-01-01")
    assert arr.astype("timestamp[ns][pyarrow]")[0] == expected


@pytest.mark.parametrize(
    "pa_type, value",
    [
        (pa.string(), pd.Timestamp("2016-01-01")),
        (pa.large_string(), pd.Timestamp("2016-01-01")),
        (pa.binary(), pd.Timestamp("2016-01-01")),
        (pa.duration("ns"), pd.Timestamp("2016-01-01")),
        (pa.timestamp("ns"), pd.Timedelta("1s")),
        (pa.time64("us"), pd.Timedelta("1s")),
        (pa.time32("s"), pd.Timedelta("1s")),
    ],
)
def test_setitem_temporal_scalar_into_mismatched_self_raises(pa_type, value):
    # GH#68419 _box_pa_scalar read pa_type.unit whatever the target was, so a
    #  string self raised AttributeError and a mismatched temporal self silently
    #  stored the integer
    arr = pd.array([None, None], dtype=ArrowDtype(pa_type))
    with pytest.raises(TypeError, match="Invalid value"):
        arr[0] = value


@pytest.mark.parametrize("pa_type", [pa.date32(), pa.date64()])
@pytest.mark.parametrize(
    "value", [pd.Timestamp("2016-01-05"), pd.Timestamp("2016-01-05 12:30:45")]
)
def test_setitem_timestamp_into_date_self(pa_type, value):
    # GH#68419 a Timestamp is a valid date value; reaching for date32's
    #  nonexistent .unit used to make this an AttributeError. A time component is
    #  dropped, matching pd.array([value], dtype=ArrowDtype(pa_type))
    arr = pd.array([date(2016, 1, 1)] * 2, dtype=ArrowDtype(pa_type))
    arr[0] = value
    expected = pd.array([date(2016, 1, 5), date(2016, 1, 1)], dtype=ArrowDtype(pa_type))
    tm.assert_extension_array_equal(arr, expected)


def test_setitem_numeric_still_accepted():
    # GH#68419 counterpart of test_setitem_temporal_still_accepted
    arr = pd.array([1, 2, 3], dtype="int64[pyarrow]")
    arr[:] = np.array([4, 5, 6])
    tm.assert_extension_array_equal(arr, pd.array([4, 5, 6], dtype="int64[pyarrow]"))


@pytest.mark.parametrize("dtype", ["int64[pyarrow]", "timestamp[ns][pyarrow]"])
@pytest.mark.parametrize(
    "value",
    [
        None,
        pd.NA,
        pd.NaT,
        np.nan,
        np.datetime64("NaT", "ns"),
        np.timedelta64("NaT", "ns"),
        [None, None, None],
        pa.array([None] * 3),
        pd.array([None] * 3, dtype=ArrowDtype(pa.null())),
    ],
)
def test_setitem_na_not_rejected(dtype, value):
    # GH#68419 the temporal check must not reject NA of any flavor; a null-typed or
    #  NaT-scalar value carries a dtype but still settles nothing. Int64 rejects NaT
    #  here; that divergence is pre-existing
    arr = pd.array([1, 2, 3], dtype=dtype)
    arr[:] = value
    assert arr.isna().all()


@pytest.mark.parametrize(
    "pa_type", [pa.duration("ns"), pa.timestamp("ns"), pa.time64("us"), pa.int64()]
)
def test_setitem_typed_null_scalar_not_rejected(pa_type):
    # GH#68419 a typed null pa.Scalar is just "assign NA"; isna() does not
    #  recognize it, so the check has to look at is_valid
    arr = pd.array([1, 2, 3], dtype="int64[pyarrow]")
    arr[:] = pa.scalar(None, type=pa_type)
    assert arr.isna().all()


@pytest.mark.parametrize(
    "value",
    [
        pd.array([None] * 3, dtype="timestamp[ns][pyarrow]"),
        pa.array([None] * 3, type=pa.timestamp("ns")),
        pd.DatetimeIndex([pd.NaT] * 3)._data,
    ],
)
def test_setitem_all_na_temporal_array_still_raises(value):
    # GH#68419 an all-NA array still carries a temporal dtype, and numpy int64
    #  and Int64 both reject it; only a *scalar* NA means "just assign NA"
    arr = pd.array([1, 2, 3], dtype="int64[pyarrow]")
    with pytest.raises(TypeError, match="Invalid value"):
        arr[:] = value


@pytest.mark.parametrize("dtype", ["timestamp[ns][pyarrow]", "duration[ns][pyarrow]"])
@pytest.mark.parametrize(
    "value",
    [
        np.array([np.nan] * 3),
        np.array([np.nan] * 3, dtype="float32"),
        pd.array([None] * 3, dtype="Float64"),
        pd.array([None] * 3, dtype="double[pyarrow]"),
    ],
)
def test_setitem_all_na_float_array_not_rejected(dtype, value):
    # GH#68419 an all-NaN float array carries no values to reinterpret. Rejecting it
    #  would break where/fillna against an alignment-produced NaN column, which numpy
    #  M8 upcasts to object; DatetimeArray setitem is stricter and is not followed here.
    #  The masked and pyarrow spellings work only because the escape returns typed nulls
    arr = pd.array([1, 2, 3], dtype=dtype)
    arr[:] = value
    assert arr.isna().all()


@pytest.mark.parametrize("dtype", ["timestamp[ns][pyarrow]", "duration[ns][pyarrow]"])
def test_setitem_empty_float_array_not_rejected(dtype):
    # GH#68419 an empty value is vacuously all-NA
    arr = pd.array([1, 2, 3], dtype=dtype)
    arr[[]] = np.array([], dtype=float)
    assert not arr.isna().any()


def test_setitem_2d_all_na_float_array_still_raises():
    # GH#68419 the all-NA escape sizes its nulls with len(), which reads only axis 0,
    #  so a 2-D value has to stay with _box_pa rather than be flattened
    arr = pd.array([1, 2, 3], dtype="timestamp[ns][pyarrow]")
    with pytest.raises(ValueError, match="Mask must be 1D"):
        arr[:] = np.full((3, 1), np.nan)


def test_setitem_partial_na_float_array_still_raises():
    # GH#68419 the all-NA escape must not widen to "contains NA": the non-NA
    #  entry of [nan, 1.0, nan] is reinterpreted as 1ns past the epoch
    arr = pd.array([1, 2, 3], dtype="timestamp[ns][pyarrow]")
    with pytest.raises(TypeError, match="Invalid value"):
        arr[:] = np.array([np.nan, 1.0, np.nan])


def test_setitem_boolean_replace_with_mask_segfault():
    # GH#52059
    N = 145_000
    arr = ArrowExtensionArray(pa.chunked_array([np.ones((N,), dtype=np.bool_)]))
    expected = arr.copy()
    arr[np.zeros((N,), dtype=np.bool_)] = False
    assert arr._pa_array == expected._pa_array


def test_setitem_null_dtype_replace_with_mask_abort():
    # GH#66703 pc.replace_with_mask aborts for null dtype (apache/arrow#47447).
    # Operations routed through _replace_with_mask must not crash the process.
    ser = pd.Series(
        pa.array([None, None, None], type=pa.null()), dtype=ArrowDtype(pa.null())
    )
    mask = np.array([True, False, False])

    # boolean-mask setitem
    result = ser.copy()
    result[mask] = None
    tm.assert_series_equal(result, ser)

    # where / mask
    tm.assert_series_equal(ser.where(~mask), ser)
    tm.assert_series_equal(ser.mask(mask), ser)

    # combine_first
    tm.assert_series_equal(ser.combine_first(ser), ser)

    # DataFrame.loc setitem
    df = ser.to_frame("a")
    df.loc[mask, "a"] = None
    tm.assert_frame_equal(df, ser.to_frame("a"))


def test_setitem_na_chunked_string_if_else():
    # GH#64320
    df = pd.concat(
        [
            pd.DataFrame({"a": ["x"] * 5, "b": ["x"] * 5}),
            pd.DataFrame({"a": ["x"] * 5, "b": ["x"] * 5}),
        ],
        ignore_index=True,
    )
    for _ in range(5):
        df.loc[[0], "a"] = pd.NA
    assert pd.isna(df["a"].iloc[0])
    assert (df["a"].iloc[1:] == "x").all()
    assert (df["b"] == "x").all()


@pytest.mark.parametrize(
    "pa_type", [pa.binary(), pa.large_binary(), pa.string(), pa.large_string()]
)
@pytest.mark.parametrize("extra_chunk", [True, False])
def test_setitem_na_sliced_chunk_if_else(pa_type, extra_chunk):
    # GH#64320
    values = ["a", "bb", "ccc", "dddd", "eeeee"]
    if pa.types.is_binary(pa_type) or pa.types.is_large_binary(pa_type):
        values = [val.encode() for val in values]
    chunk = pa.array(values, type=pa_type)
    # the first chunk carries a non-zero offset, which pc.if_else mishandles
    chunks = [chunk.slice(3), chunk] if extra_chunk else [chunk.slice(3)]
    arr = ArrowExtensionArray(pa.chunked_array(chunks))
    expected_values = [None, values[4]] + (values if extra_chunk else [])
    expected = ArrowExtensionArray(pa.array(expected_values, type=pa_type))

    arr[[0]] = None

    arr._pa_array.validate(full=True)
    tm.assert_extension_array_equal(arr, expected)


def test_setitem_float_nan_is_na(using_nan_is_na):
    # GH#61732
    ser = pd.Series([-1, 0, 1], dtype="int64[pyarrow]")

    if using_nan_is_na:
        ser[1] = np.nan
        assert ser.isna()[1]
    else:
        msg = "Could not convert nan with type float: tried to convert to int64"
        with pytest.raises(pa.lib.ArrowInvalid, match=msg):
            ser[1] = np.nan

    ser = pd.Series([-1, np.nan, 1], dtype="float64[pyarrow]")
    if using_nan_is_na:
        assert ser.isna()[1]
        assert ser[1] is pd.NA

        ser[1] = np.nan
        assert ser[1] is pd.NA

    else:
        assert not ser.isna()[1]
        assert isinstance(ser[1], float)
        assert np.isnan(ser[1])

        ser[2] = np.nan
        assert isinstance(ser[2], float)
        assert np.isnan(ser[2])


@pytest.mark.parametrize("box", [pd.Series, pd.Index])
def test_replace_lossy_float_raises(box):
    # GH#68638 the replacement silently landed as 1
    obj = box([1, 2, 3], dtype="int64[pyarrow]")
    with pytest.raises(TypeError, match="Invalid value '1.5'"):
        obj.replace(2, 1.5)


@pytest.mark.parametrize(
    "op",
    [
        lambda ser: ser.where([True, False, True], 1.5),
        lambda ser: ser.mask([False, True, False], 1.5),
        lambda ser: ser.fillna(1.5),
        lambda ser: ser.clip(lower=1.5),
        lambda ser: ser.update(pd.Series([1.5])),
        lambda ser: ser.reindex([0, 1, 5], fill_value=1.5),
    ],
    ids=["where", "mask", "fillna", "clip", "update", "reindex"],
)
def test_lossy_float_raises(op):
    # GH#68638 callers that route through _validate_setitem_value
    ser = pd.Series([1, None, 3], dtype="int64[pyarrow]")
    with pytest.raises(TypeError, match="Invalid value '1.5'"):
        op(ser)


@pytest.mark.parametrize(
    "value",
    [
        1.5,
        Decimal("1.5"),
        np.array(1.5),
        Fraction(3, 2),
        float("inf"),
        Decimal("Infinity"),
        [9.5, 8.5],
        (9.5, 8.5),
        np.array([9.5, 8.5]),
        np.array([np.inf, 1.0]),
        [Decimal("1.5"), Decimal("2")],
        [Fraction(3, 2), 8],
    ],
)
def test_setitem_lossy_float_raises(value):
    # GH#68638 pyarrow truncated a fractional value; a non-finite one raised
    #  ArrowInvalid. GH#71076 pa.array's safe cast catches a numpy array but
    #  truncates a list
    arr = pd.array([1, 2, 3], dtype="int64[pyarrow]")
    with pytest.raises(TypeError, match="Invalid value"):
        arr[:2] = value
    assert list(arr) == [1, 2, 3]


@pytest.mark.parametrize(
    "box",
    [pa.array, lambda values: pa.chunked_array([values])],
    ids=["array", "chunked"],
)
def test_setitem_lossy_float_pyarrow_container_raises(box):
    # GH#71076 a pyarrow container is skipped by the check because pyarrow's own
    #  cast already refuses it, so it raises ArrowInvalid rather than TypeError
    arr = pd.array([1, 2, 3], dtype="int64[pyarrow]")
    with pytest.raises(pa.ArrowInvalid, match="truncated"):
        arr[:2] = box([9.5, 8.5])
    assert list(arr) == [1, 2, 3]


@pytest.mark.parametrize(
    "value",
    [4, 4.0, Decimal("4"), np.array(4), Fraction(8, 2), [4, 4.0], np.array([4.0, 4.0])],
)
def test_setitem_integral_value_still_accepted(value):
    # GH#68638 only a fractional value is refused
    arr = pd.array([1, 2, 3], dtype="int64[pyarrow]")
    arr[:2] = value
    assert list(arr) == [4, 4, 3]


@pytest.mark.parametrize(
    "op",
    [
        lambda idx: idx.putmask([False, True, False], 1.5),
        lambda idx: idx.where([True, False, True], 1.5),
    ],
    ids=["putmask", "where"],
)
def test_index_lossy_float_upcasts(op):
    # GH#68638 an Index widens where a Series raises, as it does for the masked dtypes
    result = op(pd.Index([1, 2, 3], dtype="int64[pyarrow]"))
    expected = pd.Index([1.0, 1.5, 3.0], dtype="double[pyarrow]")
    tm.assert_index_equal(result, expected)


def test_index_fillna_lossy_float_upcasts():
    # GH#68638 Index.fillna has its own validate() call, so it needs its own case
    idx = pd.Index([1, None, 3], dtype="int64[pyarrow]")
    msg = "'float' is not supported as a fill value"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = idx.fillna(1.5)
    expected = pd.Index([1.0, 1.5, 3.0], dtype="double[pyarrow]")
    tm.assert_index_equal(result, expected)


def test_fillna_lossy_float_list_like_raises():
    # GH#71076 a list-like fill value is checked too, not only a scalar
    arr = pd.array([1, None, 3], dtype="int64[pyarrow]")
    with pytest.raises(TypeError, match="Invalid value '8.5'"):
        arr.fillna([9.0, 8.5, 7.0])


def test_arrow_string_accepts_pyarrow_string_scalar():
    # GH#71075 Series.where stored a character code of the string
    arr = pd.array(["a", None], dtype="string[pyarrow]")
    assert list(arr.fillna(pa.scalar("x"))) == ["a", "x"]
    ser = pd.Series(["a", "b"], dtype="string[pyarrow]")
    result = ser.where([True, False], pa.scalar("xy"))
    tm.assert_series_equal(result, pd.Series(["a", "xy"], dtype="string[pyarrow]"))
    arr[1] = pa.scalar("y")
    assert list(arr) == ["a", "y"]


@pytest.mark.parametrize(
    "value", [pa.scalar(1, type=pa.int64()), pa.scalar(1.5), pa.scalar(True)]
)
def test_arrow_string_rejects_non_string_pyarrow_scalar(value):
    # GH#71075 pyarrow would cast a number or a bool to its string form
    arr = pd.array(["a", None], dtype="string[pyarrow]")
    with pytest.raises(TypeError, match="Value should be a string"):
        arr[0] = value
    with pytest.raises(TypeError, match="Value should be a string"):
        arr.fillna(value)


def test_arrow_string_accepts_typed_null_scalar():
    # GH#71075 a typed null pa.Scalar means "assign NA", matching
    #  int64[pyarrow]'s test_setitem_typed_null_scalar_not_rejected
    arr = pd.array(["a", "b"], dtype="string[pyarrow]")
    arr[0] = pa.scalar(None, type=pa.int64())
    assert arr[0] is pd.NA


def test_setitem_str_list_with_nan(using_nan_is_na):
    # GH#64578
    dtype = ArrowDtype(pa.string())
    arr = pd.array(["x", "y", "z"], dtype=dtype)
    if not using_nan_is_na:
        with pytest.raises(TypeError, match="Invalid value"):
            arr[:2] = ["a", np.nan]
        return
    arr[:2] = ["a", np.nan]
    expected = pd.array(["a", None, "z"], dtype=dtype)
    tm.assert_extension_array_equal(arr, expected)
