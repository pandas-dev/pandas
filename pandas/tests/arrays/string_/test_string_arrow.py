import pickle
import re

import numpy as np
import pytest

from pandas.compat import HAS_PYARROW
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays.string_ import (
    StringArray,
    StringDtype,
)
from pandas.core.arrays.string_arrow import (
    ArrowStringArray,
)


def test_config(string_storage):
    # with the default string_storage setting
    # always "python" at the moment
    assert StringDtype().storage == "pyarrow" if HAS_PYARROW else "python"

    with pd.option_context("string_storage", string_storage):
        assert StringDtype().storage == string_storage
        result = pd.array(["a", "b"])
        assert result.dtype.storage == string_storage

    # pd.array(..) by default always returns the NA-variant
    dtype = StringDtype(string_storage, na_value=pd.NA)
    expected = dtype.construct_array_type()._from_sequence(["a", "b"], dtype=dtype)
    tm.assert_equal(result, expected)


def test_config_bad_storage_raises():
    msg = re.escape("Value must be one of python|pyarrow")
    with pytest.raises(ValueError, match=msg):
        pd.options.mode.string_storage = "foo"


@pytest.mark.parametrize("chunked", [True, False])
@pytest.mark.parametrize("array_lib", ["numpy", "pyarrow"])
def test_constructor_not_string_type_raises(array_lib, chunked):
    pa = pytest.importorskip("pyarrow")

    array_lib = pa if array_lib == "pyarrow" else np

    arr = array_lib.array([1, 2, 3])
    if chunked:
        if array_lib is np:
            pytest.skip("chunked not applicable to numpy array")
        arr = pa.chunked_array(arr)
    if array_lib is np:
        msg = "Unsupported type '<class 'numpy.ndarray'>' for ArrowExtensionArray"
    else:
        msg = re.escape(
            "ArrowStringArray requires a PyArrow (chunked) array of large_string type"
        )
    with pytest.raises(ValueError, match=msg):
        ArrowStringArray(arr)


@pytest.mark.parametrize("chunked", [True, False])
def test_constructor_not_string_type_value_dictionary_raises(chunked):
    pa = pytest.importorskip("pyarrow")

    arr = pa.array([1, 2, 3], pa.dictionary(pa.int32(), pa.int32()))
    if chunked:
        arr = pa.chunked_array(arr)

    msg = re.escape(
        "ArrowStringArray requires a PyArrow (chunked) array of large_string type"
    )
    with pytest.raises(ValueError, match=msg):
        ArrowStringArray(arr)


@pytest.mark.parametrize("string_type", ["string", "large_string"])
@pytest.mark.parametrize("chunked", [True, False])
def test_constructor_valid_string_type_value_dictionary(string_type, chunked):
    pa = pytest.importorskip("pyarrow")

    arr = pa.array(["1", "2", "3"], getattr(pa, string_type)()).dictionary_encode()
    if chunked:
        arr = pa.chunked_array(arr)

    arr = ArrowStringArray(arr)
    # dictionary type get converted to dense large string array
    assert pa.types.is_large_string(arr._pa_array.type)


@pytest.mark.parametrize("chunked", [True, False])
def test_constructor_valid_string_view(chunked):
    # requires pyarrow>=18 for casting string_view to string
    pa = pytest.importorskip("pyarrow", minversion="18")

    arr = pa.array(["1", "2", "3"], pa.string_view())
    if chunked:
        arr = pa.chunked_array(arr)

    arr = ArrowStringArray(arr)
    # dictionary type get converted to dense large string array
    assert pa.types.is_large_string(arr._pa_array.type)


def test_constructor_from_list():
    # GH#27673
    pytest.importorskip("pyarrow")
    result = pd.Series(["E"], dtype=StringDtype(storage="pyarrow"))
    assert isinstance(result.dtype, StringDtype)
    assert result.dtype.storage == "pyarrow"


def test_from_sequence_wrong_dtype_raises(using_infer_string):
    pytest.importorskip("pyarrow")
    with pd.option_context("string_storage", "python"):
        ArrowStringArray._from_sequence(["a", None, "c"], dtype="string")

    with pd.option_context("string_storage", "pyarrow"):
        ArrowStringArray._from_sequence(["a", None, "c"], dtype="string")

    with pytest.raises(AssertionError, match=None):
        ArrowStringArray._from_sequence(["a", None, "c"], dtype="string[python]")

    ArrowStringArray._from_sequence(["a", None, "c"], dtype="string[pyarrow]")

    if not using_infer_string:
        with pytest.raises(AssertionError, match=None):
            with pd.option_context("string_storage", "python"):
                ArrowStringArray._from_sequence(["a", None, "c"], dtype=StringDtype())

    with pd.option_context("string_storage", "pyarrow"):
        ArrowStringArray._from_sequence(["a", None, "c"], dtype=StringDtype())

    if not using_infer_string:
        with pytest.raises(AssertionError, match=None):
            ArrowStringArray._from_sequence(
                ["a", None, "c"], dtype=StringDtype("python")
            )

    ArrowStringArray._from_sequence(["a", None, "c"], dtype=StringDtype("pyarrow"))

    with pd.option_context("string_storage", "python"):
        StringArray._from_sequence(["a", None, "c"], dtype="string")

    with pd.option_context("string_storage", "pyarrow"):
        StringArray._from_sequence(["a", None, "c"], dtype="string")

    StringArray._from_sequence(["a", None, "c"], dtype="string[python]")

    with pytest.raises(AssertionError, match=None):
        StringArray._from_sequence(["a", None, "c"], dtype="string[pyarrow]")

    if not using_infer_string:
        with pd.option_context("string_storage", "python"):
            StringArray._from_sequence(["a", None, "c"], dtype=StringDtype())

    if not using_infer_string:
        with pytest.raises(AssertionError, match=None):
            with pd.option_context("string_storage", "pyarrow"):
                StringArray._from_sequence(["a", None, "c"], dtype=StringDtype())

    StringArray._from_sequence(["a", None, "c"], dtype=StringDtype("python"))

    with pytest.raises(AssertionError, match=None):
        StringArray._from_sequence(["a", None, "c"], dtype=StringDtype("pyarrow"))


@td.skip_if_installed("pyarrow")
def test_pyarrow_not_installed_raises():
    msg = re.escape("pyarrow>=16.0.0 is required for PyArrow backed")

    with pytest.raises(ImportError, match=msg):
        StringDtype(storage="pyarrow")

    with pytest.raises(ImportError, match=msg):
        ArrowStringArray([])

    with pytest.raises(ImportError, match=msg):
        ArrowStringArray._from_sequence(["a", None, "b"])


@pytest.mark.parametrize("multiple_chunks", [False, True])
@pytest.mark.parametrize(
    "key, value, expected",
    [
        (-1, "XX", ["a", "b", "c", "d", "XX"]),
        (1, "XX", ["a", "XX", "c", "d", "e"]),
        (1, None, ["a", None, "c", "d", "e"]),
        (1, pd.NA, ["a", None, "c", "d", "e"]),
        ([1, 3], "XX", ["a", "XX", "c", "XX", "e"]),
        ([1, 3], ["XX", "YY"], ["a", "XX", "c", "YY", "e"]),
        ([1, 3], ["XX", None], ["a", "XX", "c", None, "e"]),
        ([1, 3], ["XX", pd.NA], ["a", "XX", "c", None, "e"]),
        ([0, -1], ["XX", "YY"], ["XX", "b", "c", "d", "YY"]),
        ([-1, 0], ["XX", "YY"], ["YY", "b", "c", "d", "XX"]),
        (slice(3, None), "XX", ["a", "b", "c", "XX", "XX"]),
        (slice(2, 4), ["XX", "YY"], ["a", "b", "XX", "YY", "e"]),
        (slice(3, 1, -1), ["XX", "YY"], ["a", "b", "YY", "XX", "e"]),
        (slice(None), "XX", ["XX", "XX", "XX", "XX", "XX"]),
        ([False, True, False, True, False], ["XX", "YY"], ["a", "XX", "c", "YY", "e"]),
    ],
)
def test_setitem(multiple_chunks, key, value, expected):
    pa = pytest.importorskip("pyarrow")

    result = pa.array(list("abcde"))
    expected = pa.array(expected)

    if multiple_chunks:
        result = pa.chunked_array([result[:3], result[3:]])
        expected = pa.chunked_array([expected[:3], expected[3:]])

    result = ArrowStringArray(result)
    expected = ArrowStringArray(expected)

    result[key] = value
    tm.assert_equal(result, expected)


def test_setitem_invalid_indexer_raises():
    pa = pytest.importorskip("pyarrow")

    arr = ArrowStringArray(pa.array(list("abcde")))

    with tm.external_error_raised(IndexError):
        arr[5] = "foo"

    with tm.external_error_raised(IndexError):
        arr[-6] = "foo"

    with tm.external_error_raised(IndexError):
        arr[[0, 5]] = "foo"

    with tm.external_error_raised(IndexError):
        arr[[0, -6]] = "foo"

    with tm.external_error_raised(IndexError):
        arr[[True, True, False]] = "foo"

    with tm.external_error_raised(ValueError):
        arr[[0, 1]] = ["foo", "bar", "baz"]


@pytest.mark.parametrize("na_value", [pd.NA, np.nan])
def test_pickle_roundtrip(na_value):
    # GH 42600
    pytest.importorskip("pyarrow")
    dtype = StringDtype("pyarrow", na_value=na_value)
    expected = pd.Series(range(10), dtype=dtype)
    expected_sliced = expected.head(2)
    full_pickled = pickle.dumps(expected)
    sliced_pickled = pickle.dumps(expected_sliced)

    assert len(full_pickled) > len(sliced_pickled)

    result = pickle.loads(full_pickled)
    tm.assert_series_equal(result, expected)

    result_sliced = pickle.loads(sliced_pickled)
    tm.assert_series_equal(result_sliced, expected_sliced)


@td.skip_if_no("pyarrow")
class TestFromSequenceIntBool:
    """Tests for GH#56505 - fast path using PyArrow cast for int/bool."""

    def test_from_sequence_numpy_int(self):
        # GH#56505
        arr = np.array([1, 2, 3], dtype=np.int64)
        result = ArrowStringArray._from_sequence(arr, dtype=StringDtype("pyarrow"))
        expected = ArrowStringArray._from_sequence(["1", "2", "3"])
        tm.assert_extension_array_equal(result, expected)

    @pytest.mark.parametrize("dtype", ["int8", "int16", "int32", "uint8", "uint64"])
    def test_from_sequence_numpy_int_dtypes(self, dtype):
        # GH#56505
        arr = np.array([0, 1, 2], dtype=dtype)
        result = ArrowStringArray._from_sequence(arr, dtype=StringDtype("pyarrow"))
        expected = ArrowStringArray._from_sequence(["0", "1", "2"])
        tm.assert_extension_array_equal(result, expected)

    def test_from_sequence_numpy_bool(self):
        # GH#56505
        arr = np.array([True, False, True])
        result = ArrowStringArray._from_sequence(arr, dtype=StringDtype("pyarrow"))
        expected = ArrowStringArray._from_sequence(["True", "False", "True"])
        tm.assert_extension_array_equal(result, expected)

    @pytest.mark.parametrize("masked_dtype", ["Int8", "Int64", "UInt16", "UInt64"])
    def test_from_sequence_masked_int(self, masked_dtype):
        # GH#56505
        masked = pd.array([1, 2, None], dtype=masked_dtype)
        result = ArrowStringArray._from_sequence(masked, dtype=StringDtype("pyarrow"))
        expected = ArrowStringArray._from_sequence(["1", "2", None])
        tm.assert_extension_array_equal(result, expected)

    def test_from_sequence_masked_bool(self):
        # GH#56505
        masked = pd.array([True, False, None], dtype="boolean")
        result = ArrowStringArray._from_sequence(masked, dtype=StringDtype("pyarrow"))
        expected = ArrowStringArray._from_sequence(["True", "False", None])
        tm.assert_extension_array_equal(result, expected)

    def test_astype_int_series_to_string(self):
        # GH#56505 - end-to-end through Series.astype
        ser = pd.Series([1, 2, 3], dtype="int64")
        result = ser.astype("string")
        expected = pd.Series(["1", "2", "3"], dtype="string")
        tm.assert_series_equal(result, expected)

    def test_astype_bool_series_to_string(self):
        # GH#56505 - end-to-end through Series.astype
        ser = pd.Series([True, False, True])
        result = ser.astype("string")
        expected = pd.Series(["True", "False", "True"], dtype="string")
        tm.assert_series_equal(result, expected)

    def test_astype_masked_int_to_string(self):
        # GH#56505 - end-to-end through Series.astype
        ser = pd.Series([1, 2, None], dtype="Int64")
        result = ser.astype("string")
        expected = pd.Series(["1", "2", None], dtype="string")
        tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("na_value", [pd.NA, np.nan])
@pytest.mark.parametrize("tz", [None, "UTC", "+05:30", "America/New_York"])
@pytest.mark.parametrize("unit", ["s", "ms", "us", "ns"])
def test_astype_arrow_timestamp_to_string(unit, tz, na_value):
    # matches str(Timestamp): 9 fractional digits, 6, or none
    pa = pytest.importorskip("pyarrow")
    dtype = StringDtype("pyarrow", na_value=na_value)
    values = np.array(
        [
            "2000-01-01",
            "2000-01-01 12:30:45.5",
            "1960-06-01 00:00:00.000001",
            "2100-01-01 23:47:16.854775807",
            "NaT",
        ],
        dtype="M8[ns]",
    )
    arr = pa.array(values.astype(f"M8[{unit}]")).cast(pa.timestamp(unit, "UTC"))
    ser = pd.Series(pd.arrays.ArrowExtensionArray(arr.cast(pa.timestamp(unit, tz))))
    result = ser.astype(dtype)
    expected = pd.Series([str(x) if x is not pd.NA else None for x in ser], dtype=dtype)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "value, expected",
    [
        ("0001-01-01", "0001-01-01 00:00:00"),
        ("9999-12-31 23:59:59.5", "9999-12-31 23:59:59.500000"),
        ("10000-01-01", "10000-01-01 00:00:00"),
    ],
)
def test_astype_arrow_timestamp_to_string_extreme_years(value, expected):
    pa = pytest.importorskip("pyarrow")
    arr = pa.array(np.array([value], dtype="M8[ms]"))
    ser = pd.Series(pd.arrays.ArrowExtensionArray(arr))
    result = ser.astype("string[pyarrow]")
    tm.assert_series_equal(result, pd.Series([expected], dtype="string[pyarrow]"))


@pytest.mark.parametrize("na_value", [pd.NA, np.nan])
@pytest.mark.parametrize("unit", ["s", "ms", "us", "ns"])
def test_astype_arrow_duration_to_string(unit, na_value):
    # matches str(Timedelta): days floored, 9 fractional digits, 6, or none
    pa = pytest.importorskip("pyarrow")
    dtype = StringDtype("pyarrow", na_value=na_value)
    values = pd.to_timedelta(
        [
            "0s",
            "1 days 01:02:03.5",
            "-5s",
            "-1 days +23:59:59.999999",
            "3000 days 00:00:00.000000001",
            "-1 days",
            None,
        ]
    ).to_numpy()
    arr = pa.array(values.astype(f"m8[{unit}]"), from_pandas=True)
    ser = pd.Series(pd.arrays.ArrowExtensionArray(arr))
    result = ser.astype(dtype)
    expected = pd.Series([str(x) if x is not pd.NA else None for x in ser], dtype=dtype)
    tm.assert_series_equal(result, expected)


def test_astype_arrow_duration_to_string_int64_min():
    # the smallest int64 is a valid Arrow duration, not NaT
    pa = pytest.importorskip("pyarrow")
    arr = pa.array([np.iinfo(np.int64).min, None], pa.duration("ns"))
    ser = pd.Series(pd.arrays.ArrowExtensionArray(arr))
    result = ser.astype("string[pyarrow]")
    expected = pd.Series(
        ["-106752 days +00:12:43.145224192", None], dtype="string[pyarrow]"
    )
    tm.assert_series_equal(result, expected)


def test_string_dtype_error_message():
    # GH#55051
    pytest.importorskip("pyarrow")
    msg = "Storage must be 'python' or 'pyarrow'."
    with pytest.raises(ValueError, match=msg):
        StringDtype("bla")
