import pickle

import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm
from pandas.tests.copy_view.util import get_array


def test_astype_single_dtype():
    df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 5, 6], "c": 1.5})
    df_orig = df.copy()
    df2 = df.astype("float64")

    assert np.shares_memory(get_array(df2, "c"), get_array(df, "c"))
    assert not np.shares_memory(get_array(df2, "a"), get_array(df, "a"))

    # mutating df2 triggers a copy-on-write for that column/block
    df2.iloc[0, 2] = 5.5
    assert not np.shares_memory(get_array(df2, "c"), get_array(df, "c"))
    tm.assert_frame_equal(df, df_orig)

    # mutating parent also doesn't update result
    df2 = df.astype("float64")
    df.iloc[0, 2] = 5.5
    tm.assert_frame_equal(df2, df_orig.astype("float64"))


@pytest.mark.parametrize("dtype", ["int64", "Int64"])
@pytest.mark.parametrize("new_dtype", ["int64", "Int64", "int64[pyarrow]"])
def test_astype_avoids_copy(dtype, new_dtype):
    if new_dtype == "int64[pyarrow]":
        pytest.importorskip("pyarrow")
    df = pd.DataFrame({"a": [1, 2, 3]}, dtype=dtype)
    df_orig = df.copy()
    df2 = df.astype(new_dtype)
    assert np.shares_memory(get_array(df2, "a"), get_array(df, "a"))

    # mutating df2 triggers a copy-on-write for that column/block
    df2.iloc[0, 0] = 10
    assert not np.shares_memory(get_array(df2, "a"), get_array(df, "a"))
    tm.assert_frame_equal(df, df_orig)

    # mutating parent also doesn't update result
    df2 = df.astype(new_dtype)
    df.iloc[0, 0] = 100
    tm.assert_frame_equal(df2, df_orig.astype(new_dtype))


@pytest.mark.parametrize("dtype", ["float64", "int32", "Int32", "int32[pyarrow]"])
def test_astype_different_target_dtype(dtype):
    if dtype == "int32[pyarrow]":
        pytest.importorskip("pyarrow")
    df = pd.DataFrame({"a": [1, 2, 3]})
    df_orig = df.copy()
    df2 = df.astype(dtype)

    assert not np.shares_memory(get_array(df2, "a"), get_array(df, "a"))
    assert df2._mgr._has_no_reference(0)

    df2.iloc[0, 0] = 5
    tm.assert_frame_equal(df, df_orig)

    # mutating parent also doesn't update result
    df2 = df.astype(dtype)
    df.iloc[0, 0] = 100
    tm.assert_frame_equal(df2, df_orig.astype(dtype))


def test_astype_numpy_to_ea():
    ser = pd.Series([1, 2, 3])
    result = ser.astype("Int64")
    assert np.shares_memory(get_array(ser), get_array(result))


@pytest.mark.parametrize(
    "dtype, new_dtype", [("object", "string[python]"), ("string[python]", "object")]
)
def test_astype_string_and_object(dtype, new_dtype):
    df = pd.DataFrame({"a": ["a", "b", "c"]}, dtype=dtype)
    df_orig = df.copy()
    df2 = df.astype(new_dtype)
    assert np.shares_memory(get_array(df2, "a"), get_array(df, "a"))

    df2.iloc[0, 0] = "x"
    tm.assert_frame_equal(df, df_orig)


@pytest.mark.parametrize(
    "dtype, new_dtype", [("object", "string[python]"), ("string[python]", "object")]
)
def test_astype_string_and_object_update_original(dtype, new_dtype):
    df = pd.DataFrame({"a": ["a", "b", "c"]}, dtype=dtype)
    df2 = df.astype(new_dtype)
    df_orig = df2.copy()
    assert np.shares_memory(get_array(df2, "a"), get_array(df, "a"))

    df.iloc[0, 0] = "x"
    tm.assert_frame_equal(df2, df_orig)


def test_astype_str_copy_on_pickle_roundrip():
    # TODO(infer_string) this test can be removed after 3.0 (once str is the default)
    # https://github.com/pandas-dev/pandas/issues/54654
    # ensure_string_array may alter array inplace
    base = pd.Series(np.array([(1, 2), None, 1], dtype="object"))
    base_copy = pickle.loads(pickle.dumps(base))
    base_copy.astype(str)
    tm.assert_series_equal(base, base_copy)


def test_astype_string_copy_on_pickle_roundrip(any_string_dtype):
    # https://github.com/pandas-dev/pandas/issues/54654
    # ensure_string_array may alter array inplace
    base = pd.Series(np.array([(1, 2), None, 1], dtype="object"))
    base_copy = pickle.loads(pickle.dumps(base))
    base_copy.astype(any_string_dtype)
    tm.assert_series_equal(base, base_copy)


def test_astype_string_read_only_on_pickle_roundrip(any_string_dtype):
    # https://github.com/pandas-dev/pandas/issues/54654
    # ensure_string_array may alter read-only array inplace
    base = pd.Series(np.array([(1, 2), None, 1], dtype="object"))
    base_copy = pickle.loads(pickle.dumps(base))
    base_copy._values.flags.writeable = False
    base_copy.astype(any_string_dtype)
    tm.assert_series_equal(base, base_copy)


def test_astype_dict_dtypes():
    df = pd.DataFrame(
        {
            "a": [1, 2, 3],
            "b": [4, 5, 6],
            "c": pd.Series([1.5, 1.5, 1.5], dtype="float64"),
        }
    )
    df_orig = df.copy()
    df2 = df.astype({"a": "float64", "c": "float64"})

    assert np.shares_memory(get_array(df2, "c"), get_array(df, "c"))
    assert np.shares_memory(get_array(df2, "b"), get_array(df, "b"))
    assert not np.shares_memory(get_array(df2, "a"), get_array(df, "a"))

    # mutating df2 triggers a copy-on-write for that column/block
    df2.iloc[0, 2] = 5.5
    assert not np.shares_memory(get_array(df2, "c"), get_array(df, "c"))

    df2.iloc[0, 1] = 10
    assert not np.shares_memory(get_array(df2, "b"), get_array(df, "b"))
    tm.assert_frame_equal(df, df_orig)

    # mutating the parent doesn't modify an untouched column of the result
    df3 = df.astype({"a": "float64"})
    df.iloc[0, 1] = 100
    assert df3.iloc[0, 1] == 4


def test_astype_different_datetime_resos():
    df = pd.DataFrame({"a": pd.date_range("2019-12-31", periods=2, freq="D")})
    result = df.astype("datetime64[ms]")

    assert not np.shares_memory(get_array(df, "a"), get_array(result, "a"))
    assert result._mgr._has_no_reference(0)


def test_astype_different_timezones():
    df = pd.DataFrame(
        {
            "a": pd.date_range(
                "2019-12-31", periods=5, freq="D", tz="America/Los_Angeles", unit="ns"
            )
        }
    )
    result = df.astype("datetime64[ns, Europe/Berlin]")
    assert not result._mgr._has_no_reference(0)
    assert np.shares_memory(get_array(df, "a"), get_array(result, "a"))


def test_astype_different_timezones_different_reso():
    df = pd.DataFrame(
        {
            "a": pd.date_range(
                "2019-12-31", periods=5, freq="D", tz="America/Los_Angeles", unit="ns"
            )
        }
    )
    result = df.astype("datetime64[ms, Europe/Berlin]")
    assert result._mgr._has_no_reference(0)
    assert not np.shares_memory(get_array(df, "a"), get_array(result, "a"))


def test_astype_arrow_timestamp():
    pytest.importorskip("pyarrow")
    df = pd.DataFrame(
        {
            "a": [
                pd.Timestamp("2020-01-01 01:01:01.000001"),
                pd.Timestamp("2020-01-01 01:01:01.000001"),
            ]
        },
        dtype="M8[ns]",
    )
    result = df.astype("timestamp[ns][pyarrow]")
    assert not result._mgr._has_no_reference(0)
    assert np.shares_memory(get_array(df, "a"), get_array(result, "a")._pa_array)


def test_astype_arrow_timestamp_with_nat():
    # GH#71743
    pytest.importorskip("pyarrow")
    df = pd.DataFrame(
        {"a": [pd.Timestamp("2020-01-01 01:01:01.000001"), pd.NaT]}, dtype="M8[ns]"
    )
    df_orig = df.copy()
    result = df.astype("timestamp[ns][pyarrow]")
    tm.assert_frame_equal(df, df_orig)
    expected = pd.DataFrame(
        {"a": [pd.Timestamp("2020-01-01 01:01:01.000001"), None]},
        dtype="timestamp[ns][pyarrow]",
    )
    tm.assert_frame_equal(result, expected)


def test_convert_dtypes_infer_objects():
    ser = pd.Series(["a", "b", "c"])
    ser_orig = ser.copy()
    msg = "keyword in Series.convert_dtypes is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = ser.convert_dtypes(
            convert_integer=False,
            convert_boolean=False,
            convert_floating=False,
            convert_string=False,
        )

    assert tm.shares_memory(get_array(ser), get_array(result))
    result.iloc[0] = "x"
    tm.assert_series_equal(ser, ser_orig)


def test_convert_dtypes(using_infer_string):
    df = pd.DataFrame(
        {"a": ["a", "b"], "b": [1, 2], "c": [1.5, 2.5], "d": [True, False]}
    )
    df_orig = df.copy()
    df2 = df.convert_dtypes()

    if using_infer_string:
        # String column is already Arrow-backed, so memory is shared
        assert tm.shares_memory(get_array(df2, "a"), get_array(df, "a"))
    else:
        # String column converts from object to Arrow, no memory sharing
        assert not tm.shares_memory(get_array(df2, "a"), get_array(df, "a"))
    assert tm.shares_memory(get_array(df2, "d"), get_array(df, "d"))
    assert tm.shares_memory(get_array(df2, "b"), get_array(df, "b"))
    assert tm.shares_memory(get_array(df2, "c"), get_array(df, "c"))
    df2.iloc[0, 0] = "x"
    df2.iloc[0, 1] = 10
    tm.assert_frame_equal(df, df_orig)


@pytest.mark.parametrize(
    "values, dtype",
    [
        ([1, 2, 3], "Int32"),
        ([True, False, True], "boolean"),
        ([1, 2, 3], "int64[pyarrow]"),
        (pd.date_range("2020-01-01", periods=3, unit="ns"), "timestamp[ns][pyarrow]"),
    ],
)
def test_convert_dtypes_backend_default(values, dtype):
    # GH#35694 without missing values the result can be a view of the input
    if "pyarrow" in dtype:
        pytest.importorskip("pyarrow")
    df = pd.DataFrame({"a": pd.Series(values).astype(dtype)})
    df_orig = df.copy()
    result = df.convert_dtypes(dtype_backend="default")
    assert not result._mgr._has_no_reference(0)

    result.iloc[0, 0] = result.iloc[1, 0]
    tm.assert_frame_equal(df, df_orig)
    assert result.iloc[0, 0] == result.iloc[1, 0]
