import array
import builtins
from collections import (
    ChainMap,
    OrderedDict,
    UserDict,
    UserList,
    abc,
    defaultdict,
    namedtuple,
)
from collections.abc import Iterator
import ctypes
from dataclasses import (
    dataclass,
    make_dataclass,
)
from datetime import (
    date,
    datetime,
    timedelta,
)
from enum import IntEnum
import functools
import re
from types import MappingProxyType
import zoneinfo

import numpy as np
from numpy import ma
from numpy.ma import mrecords
import pytest

from pandas._libs import lib
from pandas.errors import (
    IntCastingNaNError,
    Pandas4Warning,
)
import pandas.util._test_decorators as td

from pandas.core.dtypes.common import is_integer_dtype
from pandas.core.dtypes.dtypes import (
    DatetimeTZDtype,
    IntervalDtype,
    NumpyEADtype,
    PeriodDtype,
)

import pandas as pd
import pandas._testing as tm
from pandas.arrays import (
    DatetimeArray,
    IntervalArray,
    NumpyExtensionArray,
    PeriodArray,
    SparseArray,
    TimedeltaArray,
)

MIXED_FLOAT_DTYPES = ["float16", "float32", "float64"]
MIXED_INT_DTYPES = [
    "uint8",
    "uint16",
    "uint32",
    "uint64",
    "int8",
    "int16",
    "int32",
    "int64",
]


@pytest.fixture
def frozendict_type():
    if not hasattr(builtins, "frozendict"):
        pytest.skip("builtin frozendict is not available")
    return builtins.frozendict


@pytest.fixture(params=["dict", "frozendict"])
def dict_or_frozendict(request):
    if request.param == "dict":
        return dict
    return request.getfixturevalue("frozendict_type")


class TestDataFrameConstructors:
    def test_constructor_from_ndarray_with_str_dtype(self):
        # If we don't ravel/reshape around ensure_str_array, we end up
        #  with an array of strings each of which is e.g. "[0 1 2]"
        arr = np.arange(12).reshape(4, 3)
        df = pd.DataFrame(arr, dtype=str)
        expected = pd.DataFrame(arr.astype(str), dtype="str")
        tm.assert_frame_equal(df, expected)

    def test_constructor_from_2d_datetimearray(self):
        dti = pd.date_range("2016-01-01", periods=6, tz="America/Los_Angeles")
        dta = dti._data.reshape(3, 2)

        df = pd.DataFrame(dta)
        expected = pd.DataFrame({0: dta[:, 0], 1: dta[:, 1]})
        tm.assert_frame_equal(df, expected)
        # GH#44724 big performance hit if we de-consolidate
        assert len(df._mgr.blocks) == 1

    def test_constructor_dict_with_tzaware_scalar(self):
        # GH#42505
        dt = pd.Timestamp("2019-11-03 01:00:00-0700").tz_convert("America/Los_Angeles")
        dt = dt.as_unit("ns")

        df = pd.DataFrame({"dt": dt}, index=[0])
        expected = pd.DataFrame({"dt": [dt]})
        tm.assert_frame_equal(df, expected, check_index_type=False)

        # Non-homogeneous
        df = pd.DataFrame({"dt": dt, "value": [1]})
        expected = pd.DataFrame({"dt": [dt], "value": [1]})
        tm.assert_frame_equal(df, expected)

    def test_construct_ndarray_with_nas_and_int_dtype(self):
        # GH#26919 match Series by not casting np.nan to meaningless int
        arr = np.array([[1, np.nan], [2, 3]])
        msg = r"Cannot convert non-finite values \(NA or inf\) to integer"
        with pytest.raises(IntCastingNaNError, match=msg):
            pd.DataFrame(arr, dtype="i8")

        # check this matches Series behavior
        with pytest.raises(IntCastingNaNError, match=msg):
            pd.Series(arr[0], dtype="i8", name=0)

    def test_construct_from_list_of_datetimes(self):
        df = pd.DataFrame([datetime(2011, 1, 1), datetime(2011, 1, 2)])
        assert df[0].dtype == np.dtype("M8[us]")

    def test_constructor_from_tzaware_datetimeindex(self):
        # don't cast a DatetimeIndex WITH a tz, leave as object
        # GH#6032
        naive = pd.DatetimeIndex(["2013-1-1 13:00", "2013-1-2 14:00"], name="B")
        idx = naive.tz_localize("America/Los_Angeles")

        expected = pd.Series(np.array(idx.tolist(), dtype="object"), name="B")
        assert expected.dtype == idx.dtype

        # convert index to series
        result = pd.Series(idx)
        tm.assert_series_equal(result, expected)

    def test_columns_with_leading_underscore_work_with_to_dict(self):
        col_underscore = "_b"
        df = pd.DataFrame({"a": [1, 2], col_underscore: [3, 4]})
        d = df.to_dict(orient="records")

        ref_d = [{"a": 1, col_underscore: 3}, {"a": 2, col_underscore: 4}]

        assert ref_d == d

    def test_columns_with_leading_number_and_underscore_work_with_to_dict(self):
        col_with_num = "1_b"
        df = pd.DataFrame({"a": [1, 2], col_with_num: [3, 4]})
        d = df.to_dict(orient="records")

        ref_d = [{"a": 1, col_with_num: 3}, {"a": 2, col_with_num: 4}]

        assert ref_d == d

    def test_array_of_dt64_nat_with_td64dtype_raises(self, frame_or_series):
        # GH#39462
        nat = np.datetime64("NaT", "ns")
        arr = np.array([nat], dtype=object)
        if frame_or_series is pd.DataFrame:
            arr = arr.reshape(1, 1)

        msg = "Invalid type for timedelta scalar: <class 'numpy.datetime64'>"
        with pytest.raises(TypeError, match=msg):
            frame_or_series(arr, dtype="m8[ns]")

    @pytest.mark.parametrize("kind", ["m", "M"])
    def test_datetimelike_values_with_object_dtype(self, kind, frame_or_series):
        # with dtype=object, we should cast dt64 values to Timestamps, not pydatetimes
        if kind == "M":
            dtype = "M8[ns]"
            scalar_type = pd.Timestamp
        else:
            dtype = "m8[ns]"
            scalar_type = pd.Timedelta

        arr = np.arange(6, dtype="i8").view(dtype).reshape(3, 2)
        if frame_or_series is pd.Series:
            arr = arr[:, 0]

        obj = frame_or_series(arr, dtype=object)
        assert obj._mgr.blocks[0].values.dtype == object
        assert isinstance(obj._mgr.blocks[0].values.ravel()[0], scalar_type)

        # go through a different path in internals.construction
        obj = frame_or_series(frame_or_series(arr), dtype=object)
        assert obj._mgr.blocks[0].values.dtype == object
        assert isinstance(obj._mgr.blocks[0].values.ravel()[0], scalar_type)

        obj = frame_or_series(frame_or_series(arr), dtype=NumpyEADtype(object))
        assert obj._mgr.blocks[0].values.dtype == object
        assert isinstance(obj._mgr.blocks[0].values.ravel()[0], scalar_type)

        if frame_or_series is pd.DataFrame:
            # other paths through internals.construction
            sers = [pd.Series(x) for x in arr]
            obj = frame_or_series(sers, dtype=object)
            assert obj._mgr.blocks[0].values.dtype == object
            assert isinstance(obj._mgr.blocks[0].values.ravel()[0], scalar_type)

    def test_series_with_name_not_matching_column(self):
        # GH#9232
        x = pd.Series(range(5), name=1)
        y = pd.Series(range(5), name=0)

        result = pd.DataFrame(x, columns=[0])
        expected = pd.DataFrame([], columns=[0])
        tm.assert_frame_equal(result, expected)

        result = pd.DataFrame(y, columns=[1])
        expected = pd.DataFrame([], columns=[1])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "constructor",
        [
            lambda: pd.DataFrame(),
            lambda: pd.DataFrame(None),
            lambda: pd.DataFrame(()),
            lambda: pd.DataFrame([]),
            lambda: pd.DataFrame(_ for _ in []),
            lambda: pd.DataFrame(range(0)),
            lambda: pd.DataFrame(data=None),
            lambda: pd.DataFrame(data=()),
            lambda: pd.DataFrame(data=[]),
            lambda: pd.DataFrame(data=(_ for _ in [])),
            lambda: pd.DataFrame(data=range(0)),
        ],
    )
    def test_empty_constructor(self, constructor):
        expected = pd.DataFrame()
        result = constructor()
        assert len(result.index) == 0
        assert len(result.columns) == 0
        tm.assert_frame_equal(result, expected)

    def test_empty_constructor_object_index(self):
        expected = pd.DataFrame(index=pd.RangeIndex(0), columns=pd.RangeIndex(0))
        result = pd.DataFrame({})
        assert len(result.index) == 0
        assert len(result.columns) == 0
        tm.assert_frame_equal(result, expected, check_index_type=True)

    @pytest.mark.parametrize(
        "emptylike,expected_index,expected_columns",
        [
            ([[]], pd.RangeIndex(1), pd.RangeIndex(0)),
            ([[], []], pd.RangeIndex(2), pd.RangeIndex(0)),
            ([(_ for _ in [])], pd.RangeIndex(1), pd.RangeIndex(0)),
        ],
    )
    def test_emptylike_constructor(self, emptylike, expected_index, expected_columns):
        expected = pd.DataFrame(index=expected_index, columns=expected_columns)
        result = pd.DataFrame(emptylike)
        tm.assert_frame_equal(result, expected)

    def test_constructor_mixed(self, float_string_frame, using_infer_string):
        dtype = "str" if using_infer_string else np.object_
        assert float_string_frame["foo"].dtype == dtype

    def test_constructor_cast_failure(self):
        # as of 2.0, we raise if we can't respect "dtype", previously we
        #  silently ignored
        msg = "could not convert string to float"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame({"a": ["a", "b", "c"]}, dtype=np.float64)

        # GH 3010, constructing with odd arrays
        df = pd.DataFrame(np.ones((4, 2)))

        # this is ok
        df["foo"] = np.ones((4, 2)).tolist()

        # this is not ok
        msg = "Expected a 1D array, got an array with shape \\(4, 2\\)"
        with pytest.raises(ValueError, match=msg):
            df["test"] = np.ones((4, 2))

        # this is ok
        df["foo2"] = np.ones((4, 2)).tolist()

    def test_constructor_dtype_copy(self):
        orig_df = pd.DataFrame({"col1": [1.0], "col2": [2.0], "col3": [3.0]})

        new_df = pd.DataFrame(orig_df, dtype=float, copy=True)

        new_df["col1"] = 200.0
        assert orig_df["col1"][0] == 1.0

    def test_constructor_dtype_nocast_view_dataframe(self):
        df = pd.DataFrame([[1, 2]])
        should_be_view = pd.DataFrame(df, dtype=df[0].dtype)
        should_be_view.iloc[0, 0] = 99
        assert df.values[0, 0] == 1

    def test_constructor_dtype_nocast_view_2d_array(self):
        df = pd.DataFrame([[1, 2], [3, 4]], dtype="int64")
        df2 = pd.DataFrame(df.values, dtype=df[0].dtype)
        assert df2._mgr.blocks[0].values.flags.c_contiguous

    @pytest.mark.parametrize("copy", [None, True])
    @pytest.mark.parametrize("dtype", [None, "float64"])
    def test_constructor_2d_ndarray_copy_is_column_major(self, copy, dtype):
        # GH#52438 blocks store columns as rows, so c_contiguous means column-major
        arr = np.arange(6, dtype="float64").reshape(3, 2)
        df = pd.DataFrame(arr, dtype=dtype, copy=copy)
        assert df._mgr.blocks[0].values.flags.c_contiguous

    def test_1d_object_array_does_not_copy(self, using_infer_string):
        # https://github.com/pandas-dev/pandas/issues/39272
        arr = np.array(["a", "b"], dtype="object")
        df = pd.DataFrame(arr, copy=False)
        if using_infer_string:
            if df[0].dtype.storage == "pyarrow":
                # object dtype strings are converted to arrow memory,
                # no numpy arrays to compare
                pass
            else:
                assert np.shares_memory(df[0].to_numpy(), arr)
        else:
            assert np.shares_memory(df.values, arr)

        df = pd.DataFrame(arr, dtype=object, copy=False)
        assert np.shares_memory(df.values, arr)

    def test_2d_object_array_does_not_copy(self, using_infer_string):
        # https://github.com/pandas-dev/pandas/issues/39272
        arr = np.array([["a", "b"], ["c", "d"]], dtype="object")
        df = pd.DataFrame(arr, copy=False)
        if using_infer_string:
            if df[0].dtype.storage == "pyarrow":
                # object dtype strings are converted to arrow memory,
                # no numpy arrays to compare
                pass
            else:
                assert np.shares_memory(df[0].to_numpy(), arr)
        else:
            assert np.shares_memory(df.values, arr)

        df = pd.DataFrame(arr, dtype=object, copy=False)
        assert np.shares_memory(df.values, arr)

    def test_constructor_dtype_list_data(self):
        df = pd.DataFrame([[1, "2"], [None, "a"]], dtype=object)
        assert df.loc[1, 0] is None
        assert df.loc[0, 1] == "2"

    def test_constructor_list_of_2d_raises(self):
        # https://github.com/pandas-dev/pandas/issues/32289
        a = pd.DataFrame()
        b = np.empty((0, 0))
        with pytest.raises(ValueError, match=r"shape=\(1, 0, 0\)"):
            pd.DataFrame([a])

        with pytest.raises(ValueError, match=r"shape=\(1, 0, 0\)"):
            pd.DataFrame([b])

        a = pd.DataFrame({"A": [1, 2]})
        with pytest.raises(ValueError, match=r"shape=\(2, 2, 1\)"):
            pd.DataFrame([a, a])

    @pytest.mark.parametrize(
        "typ, ad",
        [
            # mixed floating and integer coexist in the same frame
            ["float", {}],
            # add lots of types
            ["float", {"A": 1, "B": "foo", "C": "bar"}],
            # GH 622
            ["int", {}],
        ],
    )
    def test_constructor_mixed_dtypes(self, typ, ad):
        if typ == "int":
            dtypes = MIXED_INT_DTYPES
            arrays = [
                np.array(np.random.default_rng(2).random(10), dtype=d) for d in dtypes
            ]
        elif typ == "float":
            dtypes = MIXED_FLOAT_DTYPES
            arrays = [
                np.array(np.random.default_rng(2).integers(10, size=10), dtype=d)
                for d in dtypes
            ]

        for d, a in zip(dtypes, arrays, strict=True):
            assert a.dtype == d
        ad.update(dict(zip(dtypes, arrays, strict=True)))
        df = pd.DataFrame(ad)

        dtypes = MIXED_FLOAT_DTYPES + MIXED_INT_DTYPES
        for d in dtypes:
            if d in df:
                assert df.dtypes[d] == d

    def test_constructor_complex_dtypes(self):
        # GH10952
        a = np.random.default_rng(2).random(10).astype(np.complex64)
        b = np.random.default_rng(2).random(10).astype(np.complex128)

        df = pd.DataFrame({"a": a, "b": b})
        assert a.dtype == df.a.dtype
        assert b.dtype == df.b.dtype

    def test_constructor_dtype_str_na_values(self, string_dtype):
        # https://github.com/pandas-dev/pandas/issues/21083
        df = pd.DataFrame({"A": ["x", None]}, dtype=string_dtype)
        result = df.isna()
        expected = pd.DataFrame({"A": [False, True]})
        tm.assert_frame_equal(result, expected)
        assert df.iloc[1, 0] is None

        df = pd.DataFrame({"A": ["x", np.nan]}, dtype=string_dtype)
        assert np.isnan(df.iloc[1, 0])

    def test_constructor_rec(self, float_frame):
        rec = float_frame.to_records(index=False)
        rec.dtype.names = list(rec.dtype.names)[::-1]

        index = float_frame.index

        df = pd.DataFrame(rec)
        tm.assert_index_equal(df.columns, pd.Index(rec.dtype.names))

        df2 = pd.DataFrame(rec, index=index)
        tm.assert_index_equal(df2.columns, pd.Index(rec.dtype.names))
        tm.assert_index_equal(df2.index, index)

        # case with columns != the ones we would infer from the data
        rng = np.arange(len(rec))[::-1]
        df3 = pd.DataFrame(rec, index=rng, columns=["C", "B"])
        expected = pd.DataFrame(rec, index=rng).reindex(columns=["C", "B"])
        tm.assert_frame_equal(df3, expected)

    def test_constructor_bool(self):
        df = pd.DataFrame({0: np.ones(10, dtype=bool), 1: np.zeros(10, dtype=bool)})
        assert df.values.dtype == np.bool_

    def test_constructor_overflow_int64(self):
        # see gh-14881
        values = np.array([2**64 - i for i in range(1, 10)], dtype=np.uint64)

        result = pd.DataFrame({"a": values})
        assert result["a"].dtype == np.uint64

        # see gh-2355
        data_scores = [
            (6311132704823138710, 273),
            (2685045978526272070, 23),
            (8921811264899370420, 45),
            (17019687244989530680, 270),
            (9930107427299601010, 273),
        ]
        dtype = [("uid", "u8"), ("score", "u8")]
        data = np.zeros((len(data_scores),), dtype=dtype)
        data[:] = data_scores
        df_crawls = pd.DataFrame(data)
        assert df_crawls["uid"].dtype == np.uint64

    @pytest.mark.parametrize(
        "values",
        [
            np.array([2**64], dtype=object),
            np.array([2**65]),
            [2**64 + 1],
            np.array([-(2**63) - 4], dtype=object),
            np.array([-(2**64) - 1]),
            [-(2**65) - 2],
        ],
    )
    def test_constructor_int_overflow(self, values):
        # see gh-18584
        value = values[0]
        result = pd.DataFrame(values)

        assert result[0].dtype == object
        assert result[0][0] == value

    @pytest.mark.parametrize(
        "values",
        [
            np.array([1], dtype=np.uint16),
            np.array([1], dtype=np.uint32),
            np.array([1], dtype=np.uint64),
            [np.uint16(1)],
            [np.uint32(1)],
            [np.uint64(1)],
        ],
    )
    def test_constructor_numpy_uints(self, values):
        # GH#47294
        value = values[0]
        result = pd.DataFrame(values)

        assert result[0].dtype == value.dtype
        assert result[0][0] == value

    def test_constructor_ordereddict(self):
        nitems = 100
        nums = list(range(nitems))
        np.random.default_rng(2).shuffle(nums)
        expected = [f"A{i:d}" for i in nums]
        df = pd.DataFrame(OrderedDict(zip(expected, [[0]] * nitems, strict=True)))
        assert expected == list(df.columns)

    def test_constructor_dict(self):
        datetime_series = pd.Series(
            np.arange(30, dtype=np.float64),
            index=pd.date_range("2020-01-01", periods=30),
        )
        # test expects index shifted by 5
        datetime_series_short = datetime_series[5:]

        frame = pd.DataFrame({"col1": datetime_series, "col2": datetime_series_short})

        # col2 is padded with NaN
        assert len(datetime_series) == 30
        assert len(datetime_series_short) == 25

        tm.assert_series_equal(frame["col1"], datetime_series.rename("col1"))

        exp = pd.Series(
            np.concatenate([[np.nan] * 5, datetime_series_short.values]),
            index=datetime_series.index,
            name="col2",
        )
        tm.assert_series_equal(exp, frame["col2"])

        frame = pd.DataFrame(
            {"col1": datetime_series, "col2": datetime_series_short},
            columns=["col2", "col3", "col4"],
        )

        assert len(frame) == len(datetime_series_short)
        assert "col1" not in frame
        assert pd.isna(frame["col3"]).all()

        # Corner cases
        assert len(pd.DataFrame()) == 0

        # mix dict and array, wrong size - no spec for which error should raise
        # first
        msg = "Mixing dicts with non-Series may lead to ambiguous ordering."
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame({"A": {"a": "a", "b": "b"}, "B": ["a", "b", "c"]})

    def test_constructor_dict_length1(self):
        # Length-one dict micro-optimization
        frame = pd.DataFrame({"A": {"1": 1, "2": 2}})
        tm.assert_index_equal(frame.index, pd.Index(["1", "2"]))

    def test_constructor_dict_of_series_datetimeindex_freq(self):
        # GH#64253 - the union of the series indexes should keep a freq that
        # cannot be inferred from the values, whatever the column order
        freq = pd.offsets.CustomBusinessDay(holidays=["2020-01-10"])
        d1 = pd.Series(1, index=pd.date_range("2020-01-01", periods=5, freq=freq))
        d2 = pd.Series(1, index=pd.date_range(d1.index[3], periods=5, freq=freq))
        d3 = pd.Series(1, index=pd.date_range(d2.index[3], periods=5, freq=freq))

        result = pd.DataFrame({"a": d1, "c": d3, "b": d2}).index
        expected = pd.date_range(d1.index[0], d3.index[-1], freq=freq)
        tm.assert_index_equal(result, expected)
        # Not checked by assert_index_equal
        assert result.freq == expected.freq

    def test_constructor_dict_with_index(self):
        # empty dict plus index
        idx = pd.Index([0, 1, 2])
        frame = pd.DataFrame({}, index=idx)
        assert frame.index is idx

    def test_constructor_dict_with_index_and_columns(self):
        # empty dict with index and columns
        idx = pd.Index([0, 1, 2])
        frame = pd.DataFrame({}, index=idx, columns=idx)
        tm.assert_index_equal(frame.index, idx)
        tm.assert_index_equal(frame.columns, idx)
        # GH#42934 the two axes must not be the same object, otherwise mutating
        #  metadata on one (e.g. names) would silently affect the other
        assert frame.index is not frame.columns
        assert len(frame._series) == 3

    def test_constructor_same_index_and_columns_no_alias(self):
        # GH#42934 passing one Index as both index and columns should not
        #  alias the two axes, so mutating names on one leaves the other intact
        idx = pd.Index(["a", "b"])
        frame = pd.DataFrame([[1, 2], [3, 4]], index=idx, columns=idx)
        assert frame.index is not frame.columns

        frame.index.names = ["zzz"]
        assert frame.columns.names == [None]
        assert idx.names == [None]

    def test_constructor_dict_of_empty_lists(self):
        # with dict of empty list and Series
        frame = pd.DataFrame({"A": [], "B": []}, columns=["A", "B"])
        tm.assert_index_equal(frame.index, pd.RangeIndex(0), exact=True)

    def test_constructor_dict_with_none(self):
        # GH 14381
        # Dict with None value
        frame_none = pd.DataFrame({"a": None}, index=[0])
        frame_none_list = pd.DataFrame({"a": [None]}, index=[0])
        assert frame_none._get_value(0, "a") is None
        assert frame_none_list._get_value(0, "a") is None
        tm.assert_frame_equal(frame_none, frame_none_list)

    def test_constructor_dict_errors(self, dict_or_frozendict):
        # GH10856
        # dict with scalar values should raise error, even if columns passed
        msg = "If using all scalar values, you must pass an index"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(dict_or_frozendict({"a": 0.7}))

        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(dict_or_frozendict({"a": 0.7}), columns=["a"])

    @pytest.mark.parametrize("scalar", [2, np.nan, None, "D"])
    def test_constructor_invalid_items_unused(self, scalar):
        # No error if invalid (scalar) value is in fact not used:
        result = pd.DataFrame({"a": scalar}, columns=["b"])
        expected = pd.DataFrame(columns=["b"])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("value", [4, np.nan, None, float("nan")])
    def test_constructor_dict_nan_key(self, value):
        # GH 18455
        cols = [1, value, 3]
        idx = ["a", value]
        values = [[0, 3], [1, 4], [2, 5]]
        data = {cols[c]: pd.Series(values[c], index=idx) for c in range(3)}
        result = pd.DataFrame(data).sort_values(1).sort_values("a", axis=1)
        expected = pd.DataFrame(
            np.arange(6, dtype="int64").reshape(2, 3), index=idx, columns=cols
        )
        tm.assert_frame_equal(result, expected)

        result = pd.DataFrame(data, index=idx).sort_values("a", axis=1)
        tm.assert_frame_equal(result, expected)

        result = pd.DataFrame(data, index=idx, columns=cols)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("value", [np.nan, None, float("nan")])
    def test_constructor_dict_nan_tuple_key(self, value):
        # GH 18455
        cols = pd.Index([(11, 21), (value, 22), (13, value)])
        idx = pd.Index([("a", value), (value, 2)])
        values = [[0, 3], [1, 4], [2, 5]]
        data = {cols[c]: pd.Series(values[c], index=idx) for c in range(3)}
        result = (
            pd.DataFrame(data).sort_values((11, 21)).sort_values(("a", value), axis=1)
        )
        expected = pd.DataFrame(
            np.arange(6, dtype="int64").reshape(2, 3), index=idx, columns=cols
        )
        tm.assert_frame_equal(result, expected)

        result = pd.DataFrame(data, index=idx).sort_values(("a", value), axis=1)
        tm.assert_frame_equal(result, expected)

        result = pd.DataFrame(data, index=idx, columns=cols)
        tm.assert_frame_equal(result, expected)

    def test_constructor_dict_order_insertion(self):
        datetime_series = pd.Series(
            np.arange(10, dtype=np.float64),
            index=pd.date_range("2020-01-01", periods=10),
        )
        datetime_series_short = datetime_series[:5]

        # GH19018
        # initialization ordering: by insertion order if python>= 3.6
        d = {"b": datetime_series_short, "a": datetime_series}
        frame = pd.DataFrame(data=d)
        expected = pd.DataFrame(data=d, columns=list("ba"))
        tm.assert_frame_equal(frame, expected)

    def test_constructor_dict_nan_key_and_columns(self):
        # GH 16894
        result = pd.DataFrame({np.nan: [1, 2], 2: [2, 3]}, columns=[np.nan, 2])
        expected = pd.DataFrame([[1, 2], [2, 3]], columns=[np.nan, 2])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("missing_value", [None, np.nan, pd.NA])
    def test_constructor_list_of_dict_with_str_na_key(
        self, missing_value, using_infer_string
    ):
        # https://github.com/pandas-dev/pandas/issues/63889
        # preserve values when None key is converted to NaN column name
        dict_data = [
            {"colA": 1, missing_value: 2},
            {"colA": 3, missing_value: 4},
        ]
        result = pd.DataFrame(dict_data)
        expected = pd.DataFrame(
            [[1, 2], [3, 4]],
            columns=["colA", np.nan if using_infer_string else missing_value],
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("missing_value", [None, np.nan, pd.NA])
    def test_constructor_dict_of_dict_with_str_na_key(
        self, missing_value, using_infer_string
    ):
        # https://github.com/pandas-dev/pandas/issues/63889
        dict_data = {"col": {"row1": 1, missing_value: 2, "row3": 3}}
        result = pd.DataFrame(dict_data)
        expected = pd.DataFrame(
            {"col": [1, 2, 3]},
            index=pd.Index(
                ["row1", np.nan if using_infer_string else missing_value, "row3"]
            ),
        )
        tm.assert_frame_equal(result, expected)

    def test_constructor_multi_index(self):
        # GH 4078
        # construction error with mi and all-nan frame
        tuples = [(2, 3), (3, 3), (3, 3)]
        mi = pd.MultiIndex.from_tuples(tuples)
        df = pd.DataFrame(index=mi, columns=mi)
        assert pd.isna(df).values.ravel().all()

        tuples = [(3, 3), (2, 3), (3, 3)]
        mi = pd.MultiIndex.from_tuples(tuples)
        df = pd.DataFrame(index=mi, columns=mi)
        assert pd.isna(df).values.ravel().all()

    def test_constructor_2d_index(self):
        # GH 25416
        # handling of 2d index in construction
        with tm.assert_produces_warning(
            Pandas4Warning, match="Passing a list of arrays as an index"
        ):
            df = pd.DataFrame([[1]], columns=[[1]], index=[1, 2])
        expected = pd.DataFrame(
            [1, 1],
            index=pd.Index([1, 2], dtype="int64"),
            columns=pd.MultiIndex(levels=[[1]], codes=[[0]]),
        )
        tm.assert_frame_equal(df, expected)

        with tm.assert_produces_warning(
            Pandas4Warning, match="Passing a list of arrays as an index"
        ):
            df = pd.DataFrame([[1]], columns=[[1]], index=[[1, 2]])
        expected = pd.DataFrame(
            [1, 1],
            index=pd.MultiIndex(levels=[[1, 2]], codes=[[0, 1]]),
            columns=pd.MultiIndex(levels=[[1]], codes=[[0]]),
        )
        tm.assert_frame_equal(df, expected)

    def test_constructor_error_msgs(self):
        msg = "Empty data passed with indices specified."
        # passing an empty array with columns specified.
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(np.empty(0), index=[1])

        msg = "Mixing dicts with non-Series may lead to ambiguous ordering."
        # mix dict and array, wrong size
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame({"A": {"a": "a", "b": "b"}, "B": ["a", "b", "c"]})

        # wrong size ndarray, GH 3105
        msg = r"Shape of passed values is \(4, 3\), indices imply \(3, 3\)"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(
                np.arange(12).reshape((4, 3)),
                columns=["foo", "bar", "baz"],
                index=pd.date_range("2000-01-01", periods=3),
            )

        arr = np.array([[4, 5, 6]])
        msg = r"Shape of passed values is \(1, 3\), indices imply \(1, 4\)"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(index=[0], columns=range(4), data=arr)

        arr = np.array([4, 5, 6])
        msg = r"Shape of passed values is \(3, 1\), indices imply \(1, 4\)"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(index=[0], columns=range(4), data=arr)

        # higher dim raise exception
        with pytest.raises(ValueError, match="Must pass 2-d input"):
            pd.DataFrame(np.zeros((3, 3, 3)), columns=["A", "B", "C"], index=[1])

        # wrong size axis labels
        msg = r"Shape of passed values is \(2, 3\), indices imply \(1, 3\)"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(
                np.random.default_rng(2).random((2, 3)),
                columns=["A", "B", "C"],
                index=[1],
            )

        msg = r"Shape of passed values is \(2, 3\), indices imply \(2, 2\)"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(
                np.random.default_rng(2).random((2, 3)),
                columns=["A", "B"],
                index=[1, 2],
            )

        # gh-26429
        msg = "2 columns passed, passed data had 10 columns"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame((range(10), range(10, 20)), columns=("ones", "twos"))

        msg = "If using all scalar values, you must pass an index"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame({"a": False, "b": True})

    def test_constructor_subclass_dict(self, dict_subclass):
        # Test for passing dict subclass to constructor
        data = {
            "col1": dict_subclass((x, 10.0 * x) for x in range(10)),
            "col2": dict_subclass((x, 20.0 * x) for x in range(10)),
        }
        df = pd.DataFrame(data)
        refdf = pd.DataFrame({col: dict(val.items()) for col, val in data.items()})
        tm.assert_frame_equal(refdf, df)

        data = dict_subclass(data.items())
        df = pd.DataFrame(data)
        tm.assert_frame_equal(refdf, df)

    @pytest.mark.parametrize("mapping_cls", [MappingProxyType, UserDict, ChainMap])
    def test_constructor_non_dict_mapping_preserved(self, mapping_cls):
        # GH#71853: non-dict mappings continue to follow the list-like path
        # iterating over keys, preserving existing behavior until a deprecation cycle.
        data = {"a": [1, 2], "b": [3, 4]}
        mapping = mapping_cls(data)
        result = pd.DataFrame(mapping)
        expected = pd.DataFrame(list(data.keys()))
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "data, kwargs",
        [
            ({"b": [3, 4], "a": [1, 2]}, {}),
            ({}, {}),
            ({}, {"index": ["x"], "columns": ["a"]}),
            ({"b": 3, "a": 1}, {"index": ["x", "y"]}),
            (
                {"b": [3, 4], "unused": [5, 6], "a": [1, 2]},
                {"columns": ["a", "missing", "b", "a"]},
            ),
            ({("b", 1): [3, 4], ("a", 2): [1, 2]}, {}),
        ],
    )
    def test_constructor_frozendict(self, frozendict_type, data, kwargs):
        # GH#71853
        mapping = frozendict_type(data)
        result = pd.DataFrame(mapping, **kwargs)
        expected = pd.DataFrame(data, **kwargs)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("values_type", ["dict", "series", "frozendict"])
    @pytest.mark.parametrize("outer_mapping", [False, True])
    @pytest.mark.parametrize("index", [None, ["z", "x", "missing"]])
    def test_constructor_frozendict_alignment(
        self, frozendict_type, values_type, outer_mapping, index
    ):
        # GH#71853
        data = {"b": {"y": 3, "x": 4}, "a": {"z": 1, "y": 2}}
        constructor = {
            "dict": dict,
            "series": pd.Series,
            "frozendict": frozendict_type,
        }[values_type]
        mappings = {key: constructor(value) for key, value in data.items()}
        if outer_mapping:
            mappings = frozendict_type(mappings)
        result = pd.DataFrame(mappings, index=index)
        expected = pd.DataFrame(data, index=index)
        if values_type == "series" and index is None:
            expected = expected.sort_index()
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "index",
        [
            pd.date_range("2020-01-01", periods=2),
            pd.timedelta_range("0 days", periods=2),
            pd.Index([np.nan, "x"]),
            pd.MultiIndex.from_tuples([("a", 1), ("b", 2)]),
        ],
    )
    def test_constructor_frozendict_index(self, frozendict_type, index):
        # GH#71853: keep dict key conversion and missing-key alignment.
        values = dict(zip(index, [1, 2], strict=True))
        result = pd.DataFrame({"a": frozendict_type(values)}, index=index[::-1])
        expected = pd.DataFrame({"a": values}, index=index[::-1])
        tm.assert_frame_equal(result, expected)

    def test_constructor_frozendict_mixed_array(self, frozendict_type):
        # GH#71853: preserve the error for ambiguous mapping/array ordering.
        data = {"a": frozendict_type({"x": 1}), "b": [2]}
        msg = "Mixing dicts with non-Series may lead to ambiguous ordering"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(data)

    @pytest.mark.parametrize("dtype", [None, "float64", "Int64"])
    def test_constructor_frozendict_dtype(self, frozendict_type, dtype):
        # GH#71853
        data = {"b": pd.Series([3, None], dtype="Int64"), "a": [1, 2]}
        result = pd.DataFrame(frozendict_type(data), dtype=dtype)
        expected = pd.DataFrame(data, dtype=dtype)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("copy", [None, True, False])
    def test_constructor_frozendict_copy(self, frozendict_type, copy):
        # GH#71853
        array = np.array([1, 2])
        series = pd.Series([3, 4])
        extension = pd.array([5, None], dtype="Int64")
        data = {"array": array, "series": series, "extension": extension}
        result = pd.DataFrame(frozendict_type(data), copy=copy)
        expected = pd.DataFrame(data, copy=copy)
        tm.assert_frame_equal(result, expected)
        assert np.shares_memory(result["array"].to_numpy(), array) is (copy is False)
        assert np.shares_memory(result["series"].to_numpy(), series.to_numpy()) is (
            copy is False
        )
        assert (result["extension"].array is extension) is (copy is False)
        result.iloc[0, 1] = 99
        assert series.iloc[0] == 3

    def test_constructor_defaultdict(self, float_frame):
        # try with defaultdict
        data = {}
        float_frame.loc[: float_frame.index[10], "B"] = np.nan

        for k, v in float_frame.items():
            dct = defaultdict(dict)
            dct.update(v.to_dict())
            data[k] = dct
        frame = pd.DataFrame(data)
        expected = frame.reindex(index=float_frame.index)
        tm.assert_frame_equal(float_frame, expected)

    def test_constructor_dict_block(self):
        expected = np.array([[4.0, 3.0, 2.0, 1.0]])
        df = pd.DataFrame(
            {"d": [4.0], "c": [3.0], "b": [2.0], "a": [1.0]},
            columns=["d", "c", "b", "a"],
        )
        tm.assert_numpy_array_equal(df.values, expected)

    def test_constructor_dict_cast(self, using_infer_string):
        # cast float tests
        test_data = {"A": {"1": 1, "2": 2}, "B": {"1": "1", "2": "2", "3": "3"}}
        frame = pd.DataFrame(test_data, dtype=float)
        assert len(frame) == 3
        assert frame["B"].dtype == np.float64
        assert frame["A"].dtype == np.float64

        frame = pd.DataFrame(test_data)
        assert len(frame) == 3
        assert frame["B"].dtype == np.object_ if not using_infer_string else "str"
        assert frame["A"].dtype == np.float64

    def test_constructor_dict_cast2(self):
        # can't cast to float
        test_data = {
            "A": dict(zip(range(20), [f"word_{i}" for i in range(20)], strict=True)),
            "B": dict(
                zip(
                    range(15), np.random.default_rng(2).standard_normal(15), strict=True
                )
            ),
        }
        with pytest.raises(ValueError, match="could not convert string"):
            pd.DataFrame(test_data, dtype=float)

    def test_constructor_dict_dont_upcast(self):
        d = {"Col1": {"Row1": "A String", "Row2": np.nan}}
        df = pd.DataFrame(d)
        assert isinstance(df["Col1"]["Row2"], float)

    def test_constructor_dict_dont_upcast2(self):
        dm = pd.DataFrame([[1, 2], ["a", "b"]], index=[1, 2], columns=[1, 2])
        assert isinstance(dm[1][1], int)

    def test_constructor_dict_of_tuples(self):
        # GH #1491
        data = {"a": (1, 2, 3), "b": (4, 5, 6)}

        result = pd.DataFrame(data)
        expected = pd.DataFrame({k: list(v) for k, v in data.items()})
        tm.assert_frame_equal(result, expected)

    def test_constructor_dict_of_ranges(self):
        # GH 26356
        data = {"a": range(3), "b": range(3, 6)}

        result = pd.DataFrame(data)
        expected = pd.DataFrame({"a": [0, 1, 2], "b": [3, 4, 5]})
        tm.assert_frame_equal(result, expected)

    def test_constructor_dict_of_iterators(self):
        # GH 26349
        data = {"a": iter(range(3)), "b": reversed(range(3))}

        result = pd.DataFrame(data)
        expected = pd.DataFrame({"a": [0, 1, 2], "b": [2, 1, 0]})
        tm.assert_frame_equal(result, expected)

    def test_constructor_dict_of_generators(self):
        # GH 26349
        data = {"a": (i for i in (range(3))), "b": (i for i in reversed(range(3)))}
        result = pd.DataFrame(data)
        expected = pd.DataFrame({"a": [0, 1, 2], "b": [2, 1, 0]})
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "arr",
        [
            np.rec.fromarrays([np.arange(2.0)], names=["c"]),
            np.array([(1.0, 2), (3.0, 4)], dtype=[("x", "f8"), ("y", "i8")]),
        ],
    )
    @pytest.mark.parametrize("dtype", [None, object])
    def test_constructor_dict_of_structured_ndarray_deprecated(self, arr, dtype):
        # GH#49388
        msg = r"compound \(structured\) dtype is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            pd.DataFrame({"c": arr}, dtype=dtype)

    def test_constructor_list_of_structured_ndarray_deprecated(self):
        # GH#49388
        arr = np.array([(1.0, 2), (3.0, 4)], dtype=[("x", "f8"), ("y", "i8")])
        msg = r"compound \(structured\) dtype is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            pd.DataFrame([arr, arr])
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            pd.DataFrame([arr[0:1].reshape(()), arr[1:2].reshape(())])

    def test_constructor_list_of_void_ndarray_no_warning(self):
        # GH#49388 unstructured void is not deprecated
        arr = np.zeros(3, dtype="V8")
        with tm.assert_produces_warning(None):
            pd.DataFrame([arr, arr])

    @pytest.mark.parametrize("wrap_in_dict", [True, False])
    def test_constructor_masked_structured_ndarray_raises(self, wrap_in_dict):
        # GH#49388
        arr = ma.masked_array(
            np.array([(1.0, 2), (3.0, 4)], dtype=[("x", "f8"), ("y", "i8")]),
            mask=[(False, False), (True, False)],
        )
        data = {"c": arr} if wrap_in_dict else arr
        msg = "Cannot construct a pandas object from a masked array with compound"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(data)

    def test_constructor_dict_multiindex(self):
        d = {
            ("a", "a"): {("i", "i"): 0, ("i", "j"): 1, ("j", "i"): 2},
            ("b", "a"): {("i", "i"): 6, ("i", "j"): 5, ("j", "i"): 4},
            ("b", "c"): {("i", "i"): 7, ("i", "j"): 8, ("j", "i"): 9},
        }
        _d = sorted(d.items())
        df = pd.DataFrame(d)
        expected = pd.DataFrame(
            [x[1] for x in _d], index=pd.MultiIndex.from_tuples([x[0] for x in _d])
        ).T
        expected.index = pd.MultiIndex.from_tuples(expected.index)
        tm.assert_frame_equal(
            df,
            expected,
        )

        d["z"] = {"y": 123.0, ("i", "i"): 111, ("i", "j"): 111, ("j", "i"): 111}
        _d.insert(0, ("z", d["z"]))
        expected = pd.DataFrame(
            [x[1] for x in _d], index=pd.Index([x[0] for x in _d], tupleize_cols=False)
        ).T
        expected.index = pd.Index(expected.index, tupleize_cols=False)
        df = pd.DataFrame(d)
        df = df.reindex(columns=expected.columns, index=expected.index)
        tm.assert_frame_equal(df, expected)

    def test_constructor_dict_datetime64_index(self):
        # GH 10160
        dates_as_str = ["1984-02-19", "1988-11-06", "1989-12-03", "1990-03-15"]

        def create_data(constructor):
            return {i: {constructor(s): 2 * i} for i, s in enumerate(dates_as_str)}

        data_datetime64 = create_data(np.datetime64)
        data_datetime = create_data(lambda x: datetime.strptime(x, "%Y-%m-%d"))
        data_Timestamp = create_data(pd.Timestamp)

        expected = pd.DataFrame(
            [
                [0, None, None, None],
                [None, 2, None, None],
                [None, None, 4, None],
                [None, None, None, 6],
            ],
            index=[pd.Timestamp(dt) for dt in dates_as_str],
        )

        result_datetime64 = pd.DataFrame(data_datetime64)
        assert result_datetime64.index.unit == "s"
        result_datetime64.index = result_datetime64.index.as_unit("us")
        result_datetime = pd.DataFrame(data_datetime)
        assert result_datetime.index.unit == "us"
        result_Timestamp = pd.DataFrame(data_Timestamp)
        tm.assert_frame_equal(result_datetime64, expected)
        tm.assert_frame_equal(result_datetime, expected)
        tm.assert_frame_equal(result_Timestamp, expected)

    @pytest.mark.parametrize(
        "klass,exp_dtype",
        [
            (lambda x: np.timedelta64(x, "D"), "m8[s]"),
            (lambda x: timedelta(days=x), "m8[us]"),
            (lambda x: pd.Timedelta(x, "D"), "m8[us]"),
            (lambda x: pd.Timedelta(x, "D").as_unit("ms"), "m8[ms]"),
        ],
    )
    def test_constructor_dict_timedelta64_index(self, klass, exp_dtype):
        # GH 10160
        td_as_int = [1, 2, 3, 4]

        data = {i: {klass(s): 2 * i} for i, s in enumerate(td_as_int)}

        expected = pd.DataFrame(
            [
                {0: 0, 1: None, 2: None, 3: None},
                {0: None, 1: 2, 2: None, 3: None},
                {0: None, 1: None, 2: 4, 3: None},
                {0: None, 1: None, 2: None, 3: 6},
            ],
            index=[pd.Timedelta(td, "D") for td in td_as_int],
        )
        expected.index = expected.index.astype(exp_dtype)

        result = pd.DataFrame(data)

        tm.assert_frame_equal(result, expected)

    def test_constructor_period_dict(self):
        # PeriodIndex
        a = pd.PeriodIndex(["2012-01", "NaT", "2012-04"], freq="M")
        b = pd.PeriodIndex(["2012-02-01", "2012-03-01", "NaT"], freq="D")
        df = pd.DataFrame({"a": a, "b": b})
        assert df["a"].dtype == a.dtype
        assert df["b"].dtype == b.dtype

        # list of periods
        df = pd.DataFrame(
            {"a": a.astype(object).tolist(), "b": b.astype(object).tolist()}
        )
        assert df["a"].dtype == a.dtype
        assert df["b"].dtype == b.dtype

    def test_constructor_dict_extension_scalar(self, ea_scalar_and_dtype):
        ea_scalar, ea_dtype = ea_scalar_and_dtype
        df = pd.DataFrame({"a": ea_scalar}, index=[0])
        assert df["a"].dtype == ea_dtype

        expected = pd.DataFrame(index=[0], columns=["a"], data=ea_scalar)

        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "data,dtype",
        [
            (pd.Period("2020-01"), PeriodDtype("M")),
            (pd.Interval(left=0, right=5), IntervalDtype("int64", "right")),
            (
                pd.Timestamp("2011-01-01", tz="America/New_York").as_unit("s"),
                DatetimeTZDtype(unit="s", tz="America/New_York"),
            ),
        ],
    )
    def test_constructor_extension_scalar_data(self, data, dtype):
        # GH 34832
        df = pd.DataFrame(index=range(2), columns=["a", "b"], data=data)

        assert df["a"].dtype == dtype
        assert df["b"].dtype == dtype

        arr = pd.array([data] * 2, dtype=dtype)
        expected = pd.DataFrame({"a": arr, "b": arr})

        tm.assert_frame_equal(df, expected)

    def test_nested_dict_frame_constructor(self):
        rng = pd.period_range("1/1/2000", periods=5)
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((10, 5)), columns=rng
        )

        data = {}
        for col in df.columns:
            for row in df.index:
                data.setdefault(col, {})[row] = df._get_value(row, col)

        result = pd.DataFrame(data, columns=rng)
        tm.assert_frame_equal(result, df)

        data = {}
        for col in df.columns:
            for row in df.index:
                data.setdefault(row, {})[col] = df._get_value(row, col)

        result = pd.DataFrame(data, index=rng).T
        tm.assert_frame_equal(result, df)

    def _check_basic_constructor(self, empty):
        # mat: 2d matrix with shape (3, 2) to input. empty - makes sized
        # objects
        mat = empty((2, 3), dtype=float)
        # 2-D input
        frame = pd.DataFrame(mat, columns=["A", "B", "C"], index=[1, 2])

        assert len(frame.index) == 2
        assert len(frame.columns) == 3

        # 1-D input
        frame = pd.DataFrame(empty((3,)), columns=["A"], index=[1, 2, 3])
        assert len(frame.index) == 3
        assert len(frame.columns) == 1

        if empty is not np.ones:
            msg = r"Cannot convert non-finite values \(NA or inf\) to integer"
            with pytest.raises(IntCastingNaNError, match=msg):
                pd.DataFrame(mat, columns=["A", "B", "C"], index=[1, 2], dtype=np.int64)
            return
        else:
            frame = pd.DataFrame(
                mat, columns=["A", "B", "C"], index=[1, 2], dtype=np.int64
            )
            assert frame.values.dtype == np.int64

        # wrong size axis labels
        msg = r"Shape of passed values is \(2, 3\), indices imply \(1, 3\)"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(mat, columns=["A", "B", "C"], index=[1])
        msg = r"Shape of passed values is \(2, 3\), indices imply \(2, 2\)"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(mat, columns=["A", "B"], index=[1, 2])

        # higher dim raise exception
        with pytest.raises(ValueError, match="Must pass 2-d input"):
            pd.DataFrame(empty((3, 3, 3)), columns=["A", "B", "C"], index=[1])

        # automatic labeling
        frame = pd.DataFrame(mat)
        tm.assert_index_equal(frame.index, pd.Index(range(2)), exact=True)
        tm.assert_index_equal(frame.columns, pd.Index(range(3)), exact=True)

        frame = pd.DataFrame(mat, index=[1, 2])
        tm.assert_index_equal(frame.columns, pd.Index(range(3)), exact=True)

        frame = pd.DataFrame(mat, columns=["A", "B", "C"])
        tm.assert_index_equal(frame.index, pd.Index(range(2)), exact=True)

        # 0-length axis
        frame = pd.DataFrame(empty((0, 3)))
        assert len(frame.index) == 0

        frame = pd.DataFrame(empty((3, 0)))
        assert len(frame.columns) == 0

    def test_constructor_ndarray(self):
        self._check_basic_constructor(np.ones)

        frame = pd.DataFrame(["foo", "bar"], index=[0, 1], columns=["A"])
        assert len(frame) == 2

    def test_constructor_maskedarray(self):
        self._check_basic_constructor(ma.masked_all)

        # Check non-masked values
        mat = ma.masked_all((2, 3), dtype=float)
        mat[0, 0] = 1.0
        mat[1, 2] = 2.0
        frame = pd.DataFrame(mat, columns=["A", "B", "C"], index=[1, 2])
        assert 1.0 == frame["A"][1]
        assert 2.0 == frame["C"][2]

        # what is this even checking??
        mat = ma.masked_all((2, 3), dtype=float)
        frame = pd.DataFrame(mat, columns=["A", "B", "C"], index=[1, 2])
        assert np.all(~np.asarray(frame == frame))

    def test_constructor_maskedarray_nonfloat(self):
        # masked int promoted to float
        mat = ma.masked_all((2, 3), dtype=int)
        # 2-D input
        frame = pd.DataFrame(mat, columns=["A", "B", "C"], index=[1, 2])

        assert len(frame.index) == 2
        assert len(frame.columns) == 3
        assert np.all(~np.asarray(frame == frame))

        # cast type
        frame = pd.DataFrame(
            mat, columns=["A", "B", "C"], index=[1, 2], dtype=np.float64
        )
        assert frame.values.dtype == np.float64

        # Check non-masked values
        mat2 = ma.copy(mat)
        mat2[0, 0] = 1
        mat2[1, 2] = 2
        frame = pd.DataFrame(mat2, columns=["A", "B", "C"], index=[1, 2])
        assert 1 == frame["A"][1]
        assert 2 == frame["C"][2]

        # masked np.datetime64 stays (use NaT as null)
        mat = ma.masked_all((2, 3), dtype="M8[ns]")
        # 2-D input
        frame = pd.DataFrame(mat, columns=["A", "B", "C"], index=[1, 2])

        assert len(frame.index) == 2
        assert len(frame.columns) == 3
        assert pd.isna(frame).values.all()

        # cast type, GH#55140
        frame = pd.DataFrame(mat, columns=["A", "B", "C"], index=[1, 2], dtype=np.int64)
        expected = np.full((2, 3), np.iinfo(np.int64).min, dtype=np.int64)
        tm.assert_numpy_array_equal(frame.values, expected)

        # Check non-masked values
        mat2 = ma.copy(mat)
        mat2[0, 0] = 1
        mat2[1, 2] = 2
        frame = pd.DataFrame(mat2, columns=["A", "B", "C"], index=[1, 2])
        assert 1 == frame["A"].astype("i8")[1]
        assert 2 == frame["C"].astype("i8")[2]

        # masked bool promoted to object
        mat = ma.masked_all((2, 3), dtype=bool)
        # 2-D input
        frame = pd.DataFrame(mat, columns=["A", "B", "C"], index=[1, 2])

        assert len(frame.index) == 2
        assert len(frame.columns) == 3
        assert np.all(~np.asarray(frame == frame))

        # cast type
        frame = pd.DataFrame(mat, columns=["A", "B", "C"], index=[1, 2], dtype=object)
        assert frame.values.dtype == object

        # Check non-masked values
        mat2 = ma.copy(mat)
        mat2[0, 0] = True
        mat2[1, 2] = False
        frame = pd.DataFrame(mat2, columns=["A", "B", "C"], index=[1, 2])
        assert frame["A"][1] is True
        assert frame["C"][2] is False

    def test_constructor_maskedarray_hardened(self):
        # Check numpy masked arrays with hard masks -- from GH24574
        mat_hard = ma.masked_all((2, 2), dtype=float).harden_mask()
        result = pd.DataFrame(mat_hard, columns=["A", "B"], index=[1, 2])
        expected = pd.DataFrame(
            {"A": [np.nan, np.nan], "B": [np.nan, np.nan]},
            columns=["A", "B"],
            index=[1, 2],
            dtype=float,
        )
        tm.assert_frame_equal(result, expected)
        # Check case where mask is hard but no data are masked
        mat_hard = ma.ones((2, 2), dtype=float).harden_mask()
        result = pd.DataFrame(mat_hard, columns=["A", "B"], index=[1, 2])
        expected = pd.DataFrame(
            {"A": [1.0, 1.0], "B": [1.0, 1.0]},
            columns=["A", "B"],
            index=[1, 2],
            dtype=float,
        )
        tm.assert_frame_equal(result, expected)

    def test_constructor_maskedrecarray_dtype(self):
        # Ensure constructor honors dtype
        data = np.ma.array(
            np.ma.zeros(5, dtype=[("date", "<f8"), ("price", "<f8")]), mask=[False] * 5
        )
        data = data.view(mrecords.mrecarray)
        with pytest.raises(TypeError, match=r"Pass \{name: data\[name\]"):
            # Support for MaskedRecords deprecated GH#40363
            pd.DataFrame(data, dtype=int)

    def test_constructor_corner_shape(self):
        df = pd.DataFrame(index=[])
        assert df.values.shape == (0, 0)

    @pytest.mark.parametrize(
        "data, index, columns, dtype, expected",
        [
            (None, list(range(10)), ["a", "b"], object, np.object_),
            (None, None, ["a", "b"], "int64", np.dtype("int64")),
            (None, list(range(10)), ["a", "b"], int, np.dtype("float64")),
            ({}, None, ["foo", "bar"], None, np.object_),
            ({"b": 1}, list(range(10)), list("abc"), int, np.dtype("float64")),
        ],
    )
    def test_constructor_dtype(self, data, index, columns, dtype, expected):
        df = pd.DataFrame(data, index, columns, dtype)
        assert df.values.dtype == expected

    @pytest.mark.parametrize(
        "data,input_dtype,expected_dtype",
        (
            ([True, False, None], "boolean", pd.BooleanDtype),
            ([1.0, 2.0, None], "Float64", pd.Float64Dtype),
            ([1, 2, None], "Int64", pd.Int64Dtype),
            (["a", "b", "c"], "string", pd.StringDtype),
        ),
    )
    def test_constructor_dtype_nullable_extension_arrays(
        self, data, input_dtype, expected_dtype
    ):
        df = pd.DataFrame({"a": data}, dtype=input_dtype)
        assert df["a"].dtype == expected_dtype()

    def test_constructor_scalar_inference(self, using_infer_string):
        data = {"int": 1, "bool": True, "float": 3.0, "complex": 4j, "object": "foo"}
        df = pd.DataFrame(data, index=np.arange(10))

        assert df["int"].dtype == np.int64
        assert df["bool"].dtype == np.bool_
        assert df["float"].dtype == np.float64
        assert df["complex"].dtype == np.complex128
        assert df["object"].dtype == np.object_ if not using_infer_string else "str"

    def test_constructor_arrays_and_scalars(self):
        df = pd.DataFrame(
            {"a": np.random.default_rng(2).standard_normal(10), "b": True}
        )
        exp = pd.DataFrame({"a": df["a"].values, "b": [True] * 10})

        tm.assert_frame_equal(df, exp)
        with pytest.raises(ValueError, match="must pass an index"):
            pd.DataFrame({"a": False, "b": True})

    def test_constructor_DataFrame(self, float_frame):
        df = pd.DataFrame(float_frame)
        tm.assert_frame_equal(df, float_frame)

        df_casted = pd.DataFrame(float_frame, dtype=np.int64)
        assert df_casted.values.dtype == np.int64

    def test_constructor_empty_dataframe(self):
        # GH 20624
        actual = pd.DataFrame(pd.DataFrame(), dtype="object")
        expected = pd.DataFrame([], dtype="object")
        tm.assert_frame_equal(actual, expected)

    def test_constructor_more(self, float_frame):
        # used to be in test_matrix.py
        arr = np.random.default_rng(2).standard_normal(10)
        dm = pd.DataFrame(arr, columns=["A"], index=np.arange(10))
        assert dm.values.ndim == 2

        arr = np.random.default_rng(2).standard_normal(0)
        dm = pd.DataFrame(arr)
        assert dm.values.ndim == 2
        assert dm.values.ndim == 2

        # no data specified
        dm = pd.DataFrame(columns=["A", "B"], index=np.arange(10))
        assert dm.values.shape == (10, 2)

        dm = pd.DataFrame(columns=["A", "B"])
        assert dm.values.shape == (0, 2)

        dm = pd.DataFrame(index=np.arange(10))
        assert dm.values.shape == (10, 0)

        # can't cast
        mat = np.array(["foo", "bar"], dtype=object).reshape(2, 1)
        msg = "could not convert string to float: 'foo'"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(mat, index=[0, 1], columns=[0], dtype=float)

        dm = pd.DataFrame(pd.DataFrame(float_frame._series))
        tm.assert_frame_equal(dm, float_frame)

        # int cast
        dm = pd.DataFrame(
            {"A": np.ones(10, dtype=int), "B": np.ones(10, dtype=np.float64)},
            index=np.arange(10),
        )

        assert len(dm.columns) == 2
        assert dm.values.dtype == np.float64

    def test_constructor_empty_list(self):
        df = pd.DataFrame([], index=[])
        expected = pd.DataFrame(index=[])
        tm.assert_frame_equal(df, expected)

        # GH 9939
        df = pd.DataFrame([], columns=["A", "B"])
        expected = pd.DataFrame({}, columns=["A", "B"])
        tm.assert_frame_equal(df, expected)

        # Empty generator: list(empty_gen()) == []
        def empty_gen():
            yield from ()

        df = pd.DataFrame(empty_gen(), columns=["A", "B"])
        tm.assert_frame_equal(df, expected)

    def test_constructor_list_of_lists(self, using_infer_string):
        # GH #484
        df = pd.DataFrame(data=[[1, "a"], [2, "b"]], columns=["num", "str"])
        assert is_integer_dtype(df["num"])
        assert df["str"].dtype == np.object_ if not using_infer_string else "str"

        # GH 4851
        # list of 0-dim ndarrays
        expected = pd.DataFrame(np.arange(10))
        data = [np.array(x) for x in range(10)]
        result = pd.DataFrame(data)
        tm.assert_frame_equal(result, expected)

    def test_nested_pandasarray_matches_nested_ndarray(self):
        # GH#43986
        ser = pd.Series([1, 2])

        arr = np.array([None, None], dtype=object)
        arr[0] = ser
        arr[1] = ser * 2

        df = pd.DataFrame(arr)
        expected = pd.DataFrame(pd.array(arr))
        tm.assert_frame_equal(df, expected)
        assert df.shape == (2, 1)
        tm.assert_numpy_array_equal(df[0].values, arr)

    def test_constructor_list_like_data_nested_list_column(self):
        # GH 32173
        arrays = [list("abcd"), list("cdef")]
        with tm.assert_produces_warning(
            Pandas4Warning, match="Passing a list of arrays as an index"
        ):
            result = pd.DataFrame([[1, 2, 3, 4], [4, 5, 6, 7]], columns=arrays)

        mi = pd.MultiIndex.from_arrays(arrays)
        expected = pd.DataFrame([[1, 2, 3, 4], [4, 5, 6, 7]], columns=mi)

        tm.assert_frame_equal(result, expected)

    def test_constructor_wrong_length_nested_list_column(self):
        # GH 32173
        arrays = [list("abc"), list("cde")]

        msg = "3 columns passed, passed data had 4"
        with tm.assert_produces_warning(
            Pandas4Warning, match="Passing a list of arrays as an index"
        ):
            with pytest.raises(ValueError, match=msg):
                pd.DataFrame([[1, 2, 3, 4], [4, 5, 6, 7]], columns=arrays)

    def test_constructor_unequal_length_nested_list_column(self):
        # GH 32173
        arrays = [list("abcd"), list("cde")]

        # exception raised inside MultiIndex constructor
        msg = "all arrays must be same length"
        with tm.assert_produces_warning(
            Pandas4Warning, match="Passing a list of arrays as an index"
        ):
            with pytest.raises(ValueError, match=msg):
                pd.DataFrame([[1, 2, 3, 4], [4, 5, 6, 7]], columns=arrays)

    @pytest.mark.parametrize(
        "data",
        [
            [[pd.Timestamp("2021-01-01")]],
            [{"x": pd.Timestamp("2021-01-01")}],
            {"x": [pd.Timestamp("2021-01-01")]},
            {"x": pd.Timestamp("2021-01-01")},
        ],
    )
    def test_constructor_one_element_data_list(self, data):
        # GH#42810
        result = pd.DataFrame(data, index=range(3), columns=["x"])
        expected = pd.DataFrame({"x": [pd.Timestamp("2021-01-01")] * 3})
        tm.assert_frame_equal(result, expected)

    def test_constructor_sequence_like(self):
        # GH 3783
        # collections.Sequence like

        class DummyContainer(abc.Sequence):
            def __init__(self, lst) -> None:
                self._lst = lst

            def __getitem__(self, n):
                return self._lst.__getitem__(n)

            def __len__(self) -> int:
                return self._lst.__len__()

        lst_containers = [DummyContainer([1, "a"]), DummyContainer([2, "b"])]
        columns = ["num", "str"]
        result = pd.DataFrame(lst_containers, columns=columns)
        expected = pd.DataFrame([[1, "a"], [2, "b"]], columns=columns)
        tm.assert_frame_equal(result, expected)

    def test_constructor_stdlib_array(self):
        # GH 4297
        # support Array
        result = pd.DataFrame({"A": array.array("i", range(10))})
        expected = pd.DataFrame({"A": list(range(10))})
        tm.assert_frame_equal(result, expected)

        expected = pd.DataFrame([list(range(10)), list(range(10))])
        result = pd.DataFrame(
            [array.array("i", range(10)), array.array("i", range(10))]
        )
        tm.assert_frame_equal(result, expected)

    def test_constructor_range(self):
        # GH26342
        result = pd.DataFrame(range(10))
        expected = pd.DataFrame(list(range(10)))
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_ranges(self):
        result = pd.DataFrame([range(10), range(10)])
        expected = pd.DataFrame([list(range(10)), list(range(10))])
        tm.assert_frame_equal(result, expected)

    def test_constructor_iterable(self):
        # GH 21987
        class Iter:
            def __iter__(self) -> Iterator:
                for i in range(10):
                    yield [1, 2, 3]

        expected = pd.DataFrame([[1, 2, 3]] * 10)
        result = pd.DataFrame(Iter())
        tm.assert_frame_equal(result, expected)

    def test_constructor_iterator(self):
        result = pd.DataFrame(iter(range(10)))
        expected = pd.DataFrame(list(range(10)))
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_iterators(self):
        result = pd.DataFrame([iter(range(10)), iter(range(10))])
        expected = pd.DataFrame([list(range(10)), list(range(10))])
        tm.assert_frame_equal(result, expected)

    def test_constructor_generator(self):
        # related #2305

        gen1 = (i for i in range(10))
        gen2 = (i for i in range(10))

        expected = pd.DataFrame([list(range(10)), list(range(10))])
        result = pd.DataFrame([gen1, gen2])
        tm.assert_frame_equal(result, expected)

        gen = ([i, "a"] for i in range(10))
        result = pd.DataFrame(gen)
        expected = pd.DataFrame({0: range(10), 1: "a"})
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_dicts(self):
        result = pd.DataFrame([{}])
        expected = pd.DataFrame(index=pd.RangeIndex(1), columns=[])
        tm.assert_frame_equal(result, expected)

    def test_constructor_ordered_dict_nested_preserve_order(self):
        # see gh-18166
        nested1 = OrderedDict([("b", 1), ("a", 2)])
        nested2 = OrderedDict([("b", 2), ("a", 5)])
        data = OrderedDict([("col2", nested1), ("col1", nested2)])
        result = pd.DataFrame(data)
        data = {"col2": [1, 2], "col1": [2, 5]}
        expected = pd.DataFrame(data=data, index=["b", "a"])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("dict_type", [dict, OrderedDict])
    def test_constructor_ordered_dict_preserve_order(self, dict_type):
        # see gh-13304
        expected = pd.DataFrame([[2, 1]], columns=["b", "a"])

        data = dict_type()
        data["b"] = [2]
        data["a"] = [1]

        result = pd.DataFrame(data)
        tm.assert_frame_equal(result, expected)

        data = dict_type()
        data["b"] = 2
        data["a"] = 1

        result = pd.DataFrame([data])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("dict_type", [dict, OrderedDict])
    def test_constructor_ordered_dict_conflicting_orders(self, dict_type):
        # the first dict element sets the ordering for the DataFrame,
        # even if there are conflicting orders from subsequent ones
        row_one = dict_type()
        row_one["b"] = 2
        row_one["a"] = 1

        row_two = dict_type()
        row_two["a"] = 1
        row_two["b"] = 2

        row_three = {"b": 2, "a": 1}

        expected = pd.DataFrame([[2, 1], [2, 1]], columns=["b", "a"])
        result = pd.DataFrame([row_one, row_two])
        tm.assert_frame_equal(result, expected)

        expected = pd.DataFrame([[2, 1], [2, 1], [2, 1]], columns=["b", "a"])
        result = pd.DataFrame([row_one, row_two, row_three])
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_series_aligned_index(self):
        series = [pd.Series(i, index=["b", "a", "c"], name=str(i)) for i in range(3)]
        result = pd.DataFrame(series)
        expected = pd.DataFrame(
            {"b": [0, 1, 2], "a": [0, 1, 2], "c": [0, 1, 2]},
            columns=["b", "a", "c"],
            index=["0", "1", "2"],
        )
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_empty_ea_series(self):
        # GH#56231
        result = pd.DataFrame([pd.Series([], dtype="Int64")], columns=[1, 2, 3])
        expected = pd.DataFrame(
            {col: pd.array([pd.NA], dtype="Int64") for col in [1, 2, 3]}
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "values, dtype",
        [
            ([1, 2], "Int64"),
            ([True, False], "boolean"),
            (["a", "b"], "string[python]"),
            (["a", "b"], "category"),
            (["2020-01-01", "2020-01-02"], "datetime64[ns, UTC]"),
            (["2020-01-01", "2020-01-02"], "period[D]"),
            ([1.0, 0.0], "Sparse[float64]"),
            pytest.param([1, 2], "int64[pyarrow]", marks=td.skip_if_no("pyarrow")),
        ],
    )
    def test_constructor_list_of_ea_series_preserves_dtype(self, values, dtype):
        # GH#56231 column "c" is missing from every row, so is all-NA
        arr = pd.array(values, dtype=dtype)
        rows = [
            pd.Series(arr, index=["a", "b"], name="x"),
            pd.Series(arr[::-1], index=["b", "a"], name="y"),
        ]
        result = pd.DataFrame(rows, columns=["a", "b", "c"])
        expected = pd.DataFrame(
            {
                "a": arr.take([0, 0]),
                "b": arr.take([1, 1]),
                "c": arr.take([-1, -1], allow_fill=True),
            },
            index=["x", "y"],
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "dtype1, dtype2, expected_dtype",
        [
            ("Int64", "Float64", "Float64"),
            ("Int8", "Int64", "Int64"),
            ("Int64", "int64", "Int64"),
            (
                "Sparse[int64]",
                pd.SparseDtype("float64", 0),
                pd.SparseDtype("float64", 0),
            ),
        ],
    )
    def test_constructor_list_of_mixed_ea_series(self, dtype1, dtype2, expected_dtype):
        # GH#56231 columns get the rows' common dtype, as in concat
        rows = [
            pd.Series([1, 0], index=["a", "b"], dtype=dtype1),
            pd.Series([2, 0], index=["a", "b"], dtype=dtype2),
        ]
        result = pd.DataFrame(rows)
        expected = pd.DataFrame({"a": [1, 2], "b": [0, 0]}, dtype=expected_dtype)
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_mixed_ea_series_missing_key(self):
        # GH#56231 the int64 row lacks "b"; casting it via float64 would lose
        #  precision and make the common dtype Float64
        big = 2**60 + 1
        rows = [
            pd.Series([1, 2], index=["a", "b"], dtype="Int64"),
            pd.Series([big], index=["a"]),
        ]
        result = pd.DataFrame(rows)
        expected = pd.DataFrame(
            {"a": [1, big], "b": pd.array([2, pd.NA], dtype="Int64")}, dtype="Int64"
        )
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_ea_series_lossy_dtype_raises(self):
        # GH#56231 dtype casts EA rows like numpy rows, not via a lossy astype
        ser = pd.Series([300, -1], dtype="Int64")
        with pytest.raises(ValueError, match="losslessly"):
            pd.DataFrame([ser], dtype="uint8")

    def test_constructor_list_of_derived_dicts(self):
        class CustomDict(dict):
            pass

        d = {"a": 1.5, "b": 3}

        data_custom = [CustomDict(d)]
        data = [d]

        result_custom = pd.DataFrame(data_custom)
        result = pd.DataFrame(data)
        tm.assert_frame_equal(result, result_custom)

    def test_constructor_ragged(self, dict_or_frozendict):
        data = {
            "A": np.random.default_rng(2).standard_normal(10),
            "B": np.random.default_rng(2).standard_normal(8),
        }
        with pytest.raises(ValueError, match="All arrays must be of the same length"):
            pd.DataFrame(dict_or_frozendict(data))

    def test_constructor_scalar(self):
        idx = pd.Index(range(3))
        df = pd.DataFrame({"a": 0}, index=idx)
        expected = pd.DataFrame({"a": [0, 0, 0]}, index=idx)
        tm.assert_frame_equal(df, expected)

    def test_constructor_Series_copy_bug(self, float_frame):
        df = pd.DataFrame(float_frame["A"], index=float_frame.index, columns=["A"])
        df.copy()

    def test_constructor_mixed_dict_and_Series(self):
        data = {}
        data["A"] = {"foo": 1, "bar": 2, "baz": 3}
        data["B"] = pd.Series([4, 3, 2, 1], index=["bar", "qux", "baz", "foo"])

        result = pd.DataFrame(data)
        assert result.index.is_monotonic_increasing

        # ordering ambiguous, raise exception
        with pytest.raises(ValueError, match="ambiguous ordering"):
            pd.DataFrame({"A": ["a", "b"], "B": {"a": "a", "b": "b"}})

        # this is OK though
        result = pd.DataFrame(
            {"A": ["a", "b"], "B": pd.Series(["a", "b"], index=["a", "b"])}
        )
        expected = pd.DataFrame({"A": ["a", "b"], "B": ["a", "b"]}, index=["a", "b"])
        tm.assert_frame_equal(result, expected)

    def test_constructor_mixed_type_rows(self):
        # Issue 25075
        data = [[1, 2], (3, 4)]
        result = pd.DataFrame(data)
        expected = pd.DataFrame([[1, 2], [3, 4]])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "tuples,lists",
        [
            ((), []),
            (((),), [[]]),
            (((), ()), [(), ()]),
            (((), ()), [[], []]),
            (([], []), [[], []]),
            (([1], [2]), [[1], [2]]),  # GH 32776
            (([1, 2, 3], [4, 5, 6]), [[1, 2, 3], [4, 5, 6]]),
        ],
    )
    def test_constructor_tuple(self, tuples, lists):
        # GH 25691
        result = pd.DataFrame(tuples)
        expected = pd.DataFrame(lists)
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_tuples(self):
        result = pd.DataFrame({"A": [(1, 2), (3, 4)]})
        expected = pd.DataFrame({"A": pd.Series([(1, 2), (3, 4)])})
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_namedtuples(self):
        # GH11181
        named_tuple = namedtuple("Pandas", list("ab"))
        tuples = [named_tuple(1, 3), named_tuple(2, 4)]
        expected = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
        result = pd.DataFrame(tuples)
        tm.assert_frame_equal(result, expected)

        # with columns
        expected = pd.DataFrame({"y": [1, 2], "z": [3, 4]})
        result = pd.DataFrame(tuples, columns=["y", "z"])
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_dataclasses(self):
        # GH21910
        Point = make_dataclass("Point", [("x", int), ("y", int)])

        data = [Point(0, 3), Point(1, 3)]
        expected = pd.DataFrame({"x": [0, 1], "y": [3, 3]})
        result = pd.DataFrame(data)
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_dataclasses_with_varying_types(self):
        # GH21910
        # varying types
        Point = make_dataclass("Point", [("x", int), ("y", int)])
        HLine = make_dataclass("HLine", [("x0", int), ("x1", int), ("y", int)])

        data = [Point(0, 3), HLine(1, 3, 3)]

        expected = pd.DataFrame(
            {"x": [0, np.nan], "y": [3, 3], "x0": [np.nan, 1], "x1": [np.nan, 3]}
        )
        result = pd.DataFrame(data)
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_dataclasses_error_thrown(self):
        # GH21910
        Point = make_dataclass("Point", [("x", int), ("y", int)])

        # expect TypeError
        msg = "asdict() should be called on dataclass instances"
        with pytest.raises(TypeError, match=re.escape(msg)):
            pd.DataFrame([Point(0, 0), {"x": 1, "y": 0}])

    def test_constructor_list_of_list_like_dataclasses(self):
        # GH#41682 a dataclass that is also list-like (e.g. a UserList subclass)
        # is treated as list-like, not converted to a dict of its fields
        @dataclass(frozen=True)
        class MyList(UserList):
            data: list

        result = pd.DataFrame([MyList([1, 2, 3]), [4, 5, 6]])
        expected = pd.DataFrame([[1, 2, 3], [4, 5, 6]])
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_dict_order(self):
        # GH10056
        data = [
            {"First": 1, "Second": 4, "Third": 7, "Fourth": 10},
            {"Second": 5, "First": 2, "Fourth": 11, "Third": 8},
            {"Second": 6, "First": 3, "Fourth": 12, "Third": 9, "YYY": 14, "XXX": 13},
        ]
        expected = pd.DataFrame(
            {
                "First": [1, 2, 3],
                "Second": [4, 5, 6],
                "Third": [7, 8, 9],
                "Fourth": [10, 11, 12],
                "YYY": [None, None, 14],
                "XXX": [None, None, 13],
            }
        )
        result = pd.DataFrame(data)
        tm.assert_frame_equal(result, expected)

    def test_constructor_Series_named(self):
        a = pd.Series([1, 2, 3], index=["a", "b", "c"], name="x")
        df = pd.DataFrame(a)
        assert df.columns[0] == "x"
        tm.assert_index_equal(df.index, a.index)

        # ndarray like
        arr = np.random.default_rng(2).standard_normal(10)
        s = pd.Series(arr, name="x")
        df = pd.DataFrame(s)
        expected = pd.DataFrame({"x": s})
        tm.assert_frame_equal(df, expected)

        s = pd.Series(arr, index=range(3, 13))
        df = pd.DataFrame(s)
        expected = pd.DataFrame({0: s})
        tm.assert_frame_equal(df, expected, check_column_type=False)

        msg = r"Shape of passed values is \(10, 1\), indices imply \(10, 2\)"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(s, columns=[1, 2])

        # #2234
        a = pd.Series([], name="x", dtype=object)
        df = pd.DataFrame(a)
        assert df.columns[0] == "x"

        # series with name and w/o
        s1 = pd.Series(arr, name="x")
        df = pd.DataFrame([s1, arr]).T
        expected = pd.DataFrame({"x": s1, "Unnamed 0": arr}, columns=["x", "Unnamed 0"])
        tm.assert_frame_equal(df, expected)

        # this is a bit non-intuitive here; the series collapse down to arrays
        df = pd.DataFrame([arr, s1]).T
        expected = pd.DataFrame({1: s1, 0: arr}, columns=range(2))
        tm.assert_frame_equal(df, expected)

    def test_constructor_Series_named_and_columns(self):
        # GH 9232 validation

        s0 = pd.Series(range(5), name=0)
        s1 = pd.Series(range(5), name=1)

        # matching name and column gives standard frame
        tm.assert_frame_equal(pd.DataFrame(s0, columns=[0]), s0.to_frame())
        tm.assert_frame_equal(pd.DataFrame(s1, columns=[1]), s1.to_frame())

        # non-matching produces empty frame
        assert pd.DataFrame(s0, columns=[1]).empty
        assert pd.DataFrame(s1, columns=[0]).empty

    def test_constructor_Series_differently_indexed(self):
        # name
        s1 = pd.Series([1, 2, 3], index=["a", "b", "c"], name="x")

        # no name
        s2 = pd.Series([1, 2, 3], index=["a", "b", "c"])

        other_index = pd.Index(["a", "b"])

        df1 = pd.DataFrame(s1, index=other_index)
        exp1 = pd.DataFrame(s1.reindex(other_index))
        assert df1.columns[0] == "x"
        tm.assert_frame_equal(df1, exp1)

        df2 = pd.DataFrame(s2, index=other_index)
        exp2 = pd.DataFrame(s2.reindex(other_index))
        assert df2.columns[0] == 0
        tm.assert_index_equal(df2.index, other_index)
        tm.assert_frame_equal(df2, exp2)

    @pytest.mark.parametrize(
        "name_in1,name_in2,name_in3,name_out",
        [
            ("idx", "idx", "idx", "idx"),
            ("idx", "idx", None, None),
            ("idx", None, None, None),
            ("idx1", "idx2", None, None),
            ("idx1", "idx1", "idx2", None),
            ("idx1", "idx2", "idx3", None),
            (None, None, None, None),
        ],
    )
    def test_constructor_index_names(self, name_in1, name_in2, name_in3, name_out):
        # GH13475
        indices = [
            pd.Index(["a", "b", "c"], name=name_in1),
            pd.Index(["b", "c", "d"], name=name_in2),
            pd.Index(["c", "d", "e"], name=name_in3),
        ]
        series = {
            c: pd.Series([0, 1, 2], index=i)
            for i, c in zip(indices, ["x", "y", "z"], strict=True)
        }
        result = pd.DataFrame(series)

        exp_ind = pd.Index(["a", "b", "c", "d", "e"], name=name_out)
        expected = pd.DataFrame(
            {
                "x": [0, 1, 2, np.nan, np.nan],
                "y": [np.nan, 0, 1, 2, np.nan],
                "z": [np.nan, np.nan, 0, 1, 2],
            },
            index=exp_ind,
        )

        tm.assert_frame_equal(result, expected)

    def test_constructor_manager_resize(self, float_frame):
        index = list(float_frame.index[:5])
        columns = list(float_frame.columns[:3])

        msg = "Passing a BlockManager to DataFrame"
        with tm.assert_produces_warning(
            DeprecationWarning, match=msg, check_stacklevel=False
        ):
            result = pd.DataFrame(float_frame._mgr, index=index, columns=columns)
        tm.assert_index_equal(result.index, pd.Index(index))
        tm.assert_index_equal(result.columns, pd.Index(columns))

    def test_constructor_mix_series_nonseries(self, float_frame):
        df = pd.DataFrame(
            {"A": float_frame["A"], "B": list(float_frame["B"])}, columns=["A", "B"]
        )
        tm.assert_frame_equal(df, float_frame.loc[:, ["A", "B"]])

        msg = "does not match index length"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame({"A": float_frame["A"], "B": list(float_frame["B"])[:-2]})

    def test_constructor_miscast_na_int_dtype(self):
        msg = r"Cannot convert non-finite values \(NA or inf\) to integer"

        with pytest.raises(IntCastingNaNError, match=msg):
            pd.DataFrame([[np.nan, 1], [1, 0]], dtype=np.int64)

    def test_constructor_column_duplicates(self):
        # it works! #2079
        df = pd.DataFrame([[8, 5]], columns=["a", "a"])
        edf = pd.DataFrame([[8, 5]])
        edf.columns = ["a", "a"]

        tm.assert_frame_equal(df, edf)

        idf = pd.DataFrame.from_records([(8, 5)], columns=["a", "a"])

        tm.assert_frame_equal(idf, edf)

    def test_constructor_empty_with_string_dtype(self, using_infer_string):
        # GH 9428
        expected = pd.DataFrame(index=[0, 1], columns=[0, 1], dtype=object)
        expected_str = pd.DataFrame(
            index=[0, 1], columns=[0, 1], dtype=pd.StringDtype(na_value=np.nan)
        )

        df = pd.DataFrame(index=[0, 1], columns=[0, 1], dtype=str)
        if using_infer_string:
            tm.assert_frame_equal(df, expected_str)
        else:
            tm.assert_frame_equal(df, expected)
        df = pd.DataFrame(index=[0, 1], columns=[0, 1], dtype=np.str_)
        tm.assert_frame_equal(df, expected)
        df = pd.DataFrame(index=[0, 1], columns=[0, 1], dtype="U5")
        tm.assert_frame_equal(df, expected)

    def test_constructor_empty_with_string_extension(self, nullable_string_dtype):
        # GH 34915
        expected = pd.DataFrame(columns=["c1"], dtype=nullable_string_dtype)
        df = pd.DataFrame(columns=["c1"], dtype=nullable_string_dtype)
        tm.assert_frame_equal(df, expected)

    def test_constructor_single_value(self):
        # expecting single value upcasting here
        df = pd.DataFrame(0.0, index=[1, 2, 3], columns=["a", "b", "c"])
        tm.assert_frame_equal(
            df, pd.DataFrame(np.zeros(df.shape).astype("float64"), df.index, df.columns)
        )

        df = pd.DataFrame(0, index=[1, 2, 3], columns=["a", "b", "c"])
        tm.assert_frame_equal(
            df, pd.DataFrame(np.zeros(df.shape).astype("int64"), df.index, df.columns)
        )

        df = pd.DataFrame("a", index=[1, 2], columns=["a", "c"])
        tm.assert_frame_equal(
            df,
            pd.DataFrame(
                np.array([["a", "a"], ["a", "a"]], dtype=object),
                index=[1, 2],
                columns=["a", "c"],
            ),
        )

        msg = "DataFrame constructor not properly called!"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame("a", [1, 2])
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame("a", columns=["a", "c"])

        msg = "incompatible data and dtype"
        with pytest.raises(TypeError, match=msg):
            pd.DataFrame("a", [1, 2], ["a", "c"], float)

    def test_constructor_with_datetimes(self, using_infer_string):
        intname = np.dtype(int).name
        floatname = np.dtype(np.float64).name
        objectname = np.dtype(np.object_).name

        # single item
        df = pd.DataFrame(
            {
                "A": 1,
                "B": "foo",
                "C": "bar",
                "D": pd.Timestamp("20010101").as_unit("s"),
                "E": datetime(2001, 1, 2, 0, 0),
            },
            index=np.arange(10),
        )
        result = df.dtypes
        expected = pd.Series(
            [np.dtype("int64")]
            + [
                np.dtype(objectname)
                if not using_infer_string
                else pd.StringDtype(na_value=np.nan)
            ]
            * 2
            + [np.dtype("M8[s]"), np.dtype("M8[us]")],
            index=list("ABCDE"),
        )
        tm.assert_series_equal(result, expected)

        # check with ndarray construction ndim==0 (e.g. we are passing an ndim 0
        # ndarray with a dtype specified)
        df = pd.DataFrame(
            {
                "a": 1.0,
                "b": 2,
                "c": "foo",
                floatname: np.array(1.0, dtype=floatname),
                intname: np.array(1, dtype=intname),
            },
            index=np.arange(10),
        )
        result = df.dtypes
        expected = pd.Series(
            [
                np.dtype("float64"),
                np.dtype("int64"),
                np.dtype("object")
                if not using_infer_string
                else pd.StringDtype(na_value=np.nan),
                np.dtype("float64"),
                np.dtype(intname),
            ],
            index=["a", "b", "c", floatname, intname],
        )
        tm.assert_series_equal(result, expected)

        # check with ndarray construction ndim>0
        df = pd.DataFrame(
            {
                "a": 1.0,
                "b": 2,
                "c": "foo",
                floatname: np.array([1.0] * 10, dtype=floatname),
                intname: np.array([1] * 10, dtype=intname),
            },
            index=np.arange(10),
        )
        result = df.dtypes
        expected = pd.Series(
            [
                np.dtype("float64"),
                np.dtype("int64"),
                np.dtype("object")
                if not using_infer_string
                else pd.StringDtype(na_value=np.nan),
                np.dtype("float64"),
                np.dtype(intname),
            ],
            index=["a", "b", "c", floatname, intname],
        )
        tm.assert_series_equal(result, expected)

    def test_constructor_with_datetimes1(self):
        # GH 2809
        ind = pd.date_range(start="2000-01-01", freq="D", periods=10)
        datetimes = [ts.to_pydatetime() for ts in ind]
        datetime_s = pd.Series(datetimes)
        assert datetime_s.dtype == "M8[us]"

    def test_constructor_with_datetimes2(self):
        # GH 2810
        ind = pd.date_range(start="2000-01-01", freq="D", periods=10)
        datetimes = [ts.to_pydatetime() for ts in ind]
        dates = [ts.date() for ts in ind]
        df = pd.DataFrame(datetimes, columns=["datetimes"])
        df["dates"] = dates
        result = df.dtypes
        expected = pd.Series(
            [np.dtype("datetime64[us]"), np.dtype("object")],
            index=["datetimes", "dates"],
        )
        tm.assert_series_equal(result, expected)

    def test_constructor_with_datetimes3(self):
        # GH 7594
        # don't coerce tz-aware
        dt = datetime(2012, 1, 1, tzinfo=zoneinfo.ZoneInfo("America/New_York"))

        df = pd.DataFrame({"End Date": dt}, index=[0])
        assert df.iat[0, 0] == dt
        tm.assert_series_equal(
            df.dtypes,
            pd.Series({"End Date": "datetime64[us, America/New_York]"}, dtype=object),
        )

        df = pd.DataFrame([{"End Date": dt}])
        assert df.iat[0, 0] == dt
        tm.assert_series_equal(
            df.dtypes,
            pd.Series({"End Date": "datetime64[us, America/New_York]"}, dtype=object),
        )

    def test_constructor_with_datetimes4(self):
        # tz-aware (UTC and other tz's)
        # GH 8411
        dr = pd.date_range("20130101", periods=3)
        df = pd.DataFrame({"value": dr})
        assert df.iat[0, 0].tz is None
        dr = pd.date_range("20130101", periods=3, tz="UTC")
        df = pd.DataFrame({"value": dr})
        assert str(df.iat[0, 0].tz) == "UTC"
        dr = pd.date_range("20130101", periods=3, tz="America/New_York")
        df = pd.DataFrame({"value": dr})
        assert str(df.iat[0, 0].tz) == "America/New_York"

    def test_constructor_with_datetimes5(self):
        # GH 7822
        # preserver an index with a tz on dict construction
        i = pd.date_range("1/1/2011", periods=5, freq="10s", tz="America/New_York")

        expected = pd.DataFrame({"a": i.to_series().reset_index(drop=True)})
        df = pd.DataFrame()
        df["a"] = i
        tm.assert_frame_equal(df, expected)

        df = pd.DataFrame({"a": i})
        tm.assert_frame_equal(df, expected)

    def test_constructor_with_datetimes6(self):
        # multiples
        i = pd.date_range("1/1/2011", periods=5, freq="10s", tz="America/New_York")
        i_no_tz = pd.date_range("1/1/2011", periods=5, freq="10s")
        df = pd.DataFrame({"a": i, "b": i_no_tz})
        expected = pd.DataFrame(
            {"a": i.to_series().reset_index(drop=True), "b": i_no_tz}
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "arr",
        [
            np.array([None, None, None, None, datetime(2011, 1, 1), None]),
            np.array([None, None, datetime(2011, 1, 1), None]),
            [[np.datetime64("NaT", "ns")], [None]],
            [[np.datetime64("NaT", "ns")], [pd.NaT]],
            [[None], [np.datetime64("NaT", "ns")]],
            [[None], [pd.NaT]],
            [[pd.NaT], [np.datetime64("NaT", "ns")]],
            [[pd.NaT], [None]],
        ],
    )
    def test_constructor_datetimes_with_nulls(self, arr):
        # gh-15869, GH#11220
        result = pd.DataFrame(arr).dtypes
        unit = "ns"
        if isinstance(arr, np.ndarray):
            # inferred from a pydatetime object
            unit = "us"
        elif not any(isinstance(x, np.datetime64) for y in arr for x in y):
            # TODO: this condition is not clear about why we have different behavior
            unit = "s"
        expected = pd.Series([np.dtype(f"datetime64[{unit}]")])
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("order", ["K", "A", "C", "F"])
    @pytest.mark.parametrize(
        "unit",
        ["M", "D", "h", "m", "s", "ms", "us", "ns"],
    )
    def test_constructor_datetimes_non_ns(self, order, unit):
        dtype = f"datetime64[{unit}]"
        na = np.array(
            [
                ["2015-01-01", "2015-01-02", "2015-01-03"],
                ["2017-01-01", "2017-01-02", "2017-02-03"],
            ],
            dtype=dtype,
            order=order,
        )
        df = pd.DataFrame(na)
        expected = pd.DataFrame(na.astype("M8[ns]"))
        if unit in ["M", "D", "h", "m"]:
            with pytest.raises(TypeError, match="Cannot cast"):
                expected.astype(dtype)

            # instead the constructor casts to the closest supported reso, i.e. "s"
            expected = expected.astype("datetime64[s]")
        else:
            expected = expected.astype(dtype=dtype)

        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("order", ["K", "A", "C", "F"])
    @pytest.mark.parametrize(
        "unit",
        [
            "D",
            "h",
            "m",
            "s",
            "ms",
            "us",
            "ns",
        ],
    )
    def test_constructor_timedelta_non_ns(self, order, unit):
        dtype = f"timedelta64[{unit}]"
        na = np.array(
            [
                [np.timedelta64(1, "D"), np.timedelta64(2, "D")],
                [np.timedelta64(4, "D"), np.timedelta64(5, "D")],
            ],
            dtype=dtype,
            order=order,
        )
        df = pd.DataFrame(na)
        if unit in ["D", "h", "m"]:
            # we get the nearest supported unit, i.e. "s"
            exp_unit = "s"
        else:
            exp_unit = unit
        exp_dtype = np.dtype(f"m8[{exp_unit}]")
        expected = pd.DataFrame(
            [
                [pd.Timedelta(1, "D"), pd.Timedelta(2, "D")],
                [pd.Timedelta(4, "D"), pd.Timedelta(5, "D")],
            ],
            dtype=exp_dtype,
        )
        # TODO(2.0): ideally we should get the same 'expected' without passing
        #  dtype=exp_dtype.
        tm.assert_frame_equal(df, expected)

    def test_constructor_list_of_timedeltaindex_with_nat(self):
        # GH#23985 NaT in TimedeltaIndex should not be cast to datetime64
        tdi = pd.TimedeltaIndex(["1 Day", "NaT"])
        result = pd.DataFrame([tdi])
        expected = pd.DataFrame(
            [[pd.Timedelta("1 Day"), pd.NaT]], dtype="timedelta64[us]"
        )
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_datetimeindex_with_nat(self):
        # GH#23985
        dti = pd.DatetimeIndex(["2020-01-01", "NaT"])
        result = pd.DataFrame([dti])
        expected = pd.DataFrame(
            [[pd.Timestamp("2020-01-01"), pd.NaT]], dtype="datetime64[us]"
        )
        tm.assert_frame_equal(result, expected)

    @td.skip_if_no("pyarrow")
    def test_constructor_list_of_ea_preserves_dtype(self):
        # GH#49593 uniform EA dtypes should be preserved
        arrs = [
            pd.array([1, 2, 3], dtype="int64[pyarrow]"),
            pd.array([4, 5, 6], dtype="int64[pyarrow]"),
        ]
        result = pd.DataFrame(arrs)
        expected = pd.DataFrame(
            {
                0: pd.array([1, 4], dtype="int64[pyarrow]"),
                1: pd.array([2, 5], dtype="int64[pyarrow]"),
                2: pd.array([3, 6], dtype="int64[pyarrow]"),
            }
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("box", [pd.Series, np.array])
    def test_constructor_dict_preserves_byteorder(self, box):
        # GH#43042 same-dtype columns get consolidated into one block; the
        #  non-native byteorder (and the values) must be preserved;
        #  GH#53234 deprecated
        with tm.assert_produces_warning(Pandas4Warning, match="non-native"):
            df = pd.DataFrame(
                {
                    "a": box([0, 256], dtype=">i8"),
                    "b": box([1, 257], dtype=">i4"),
                    "c": box([2, 258], dtype=">i8"),
                }
            )
        assert df["a"].dtype == np.dtype(">i8")
        assert df["b"].dtype == np.dtype(">i4")
        assert df["c"].dtype == np.dtype(">i8")
        assert df["a"].tolist() == [0, 256]
        assert df["b"].tolist() == [1, 257]
        assert df["c"].tolist() == [2, 258]

    def test_constructor_non_native_byteorder_deprecated(self):
        # GH#53234
        arr = np.array([0, 256], dtype=">i8")
        df = pd.DataFrame({"a": [1, 2]})
        msg = "non-native byte order"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            pd.DataFrame(arr.reshape(1, 2))
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            pd.DataFrame.from_records(np.array([(1,)], dtype=[("a", ">i4")]))
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            df.astype(">i8")
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            df["b"] = arr

    def test_constructor_list_of_ragged_arrays_first_shortest(self):
        # GH#64958 the uniform-dtype fast path must not silently truncate
        # ragged rows; they should be padded to max width with NaN
        # (pin int64 so the result dtype matches on 32- and 64-bit platforms)
        # GH#65751 the ragged padding itself is deprecated
        msg = "Constructing a DataFrame from a list of sequences with mismatched"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.DataFrame(
                [np.array([1, 2], dtype=np.int64), np.array([3, 4, 5], dtype=np.int64)]
            )
        expected = pd.DataFrame([[1, 2, np.nan], [3, 4, 5]])
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_of_ragged_arrays_first_longest(self):
        # GH#64958 a longer first row must not raise IndexError; ragged rows
        # should be padded to max width with NaN
        # GH#65751 the ragged padding itself is deprecated
        msg = "Constructing a DataFrame from a list of sequences with mismatched"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.DataFrame(
                [np.array([1, 2, 3], dtype=np.int64), np.array([4, 5], dtype=np.int64)]
            )
        expected = pd.DataFrame([[1, 2, 3], [4, 5, np.nan]])
        tm.assert_frame_equal(result, expected)

    def test_constructor_for_list_with_dtypes(self, using_infer_string):
        # test list of lists/ndarrays
        df = pd.DataFrame([np.arange(5) for x in range(5)])
        result = df.dtypes
        expected = pd.Series([np.dtype("int")] * 5)
        tm.assert_series_equal(result, expected)

        df = pd.DataFrame([np.array(np.arange(5), dtype="int32") for x in range(5)])
        result = df.dtypes
        expected = pd.Series([np.dtype("int32")] * 5)
        tm.assert_series_equal(result, expected)

        # overflow issue? (we always expected int64 upcasting here)
        df = pd.DataFrame({"a": [2**31, 2**31 + 1]})
        assert df.dtypes.iloc[0] == np.dtype("int64")

        # GH #2751 (construction with no index specified), make sure we cast to
        # platform values
        df = pd.DataFrame([1, 2])
        assert df.dtypes.iloc[0] == np.dtype("int64")

        df = pd.DataFrame([1.0, 2.0])
        assert df.dtypes.iloc[0] == np.dtype("float64")

        df = pd.DataFrame({"a": [1, 2]})
        assert df.dtypes.iloc[0] == np.dtype("int64")

        df = pd.DataFrame({"a": [1.0, 2.0]})
        assert df.dtypes.iloc[0] == np.dtype("float64")

        df = pd.DataFrame({"a": 1}, index=range(3))
        assert df.dtypes.iloc[0] == np.dtype("int64")

        df = pd.DataFrame({"a": 1.0}, index=range(3))
        assert df.dtypes.iloc[0] == np.dtype("float64")

        # with object list
        df = pd.DataFrame(
            {
                "a": [1, 2, 4, 7],
                "b": [1.2, 2.3, 5.1, 6.3],
                "c": list("abcd"),
                "d": [datetime(2000, 1, 1) for i in range(4)],
                "e": [1.0, 2, 4.0, 7],
            }
        )
        result = df.dtypes
        expected = pd.Series(
            [
                np.dtype("int64"),
                np.dtype("float64"),
                np.dtype("object")
                if not using_infer_string
                else pd.StringDtype(na_value=np.nan),
                np.dtype("datetime64[us]"),
                np.dtype("float64"),
            ],
            index=list("abcde"),
        )
        tm.assert_series_equal(result, expected)

    def test_constructor_frame_copy(self, float_frame):
        cop = pd.DataFrame(float_frame, copy=True)
        cop["A"] = 5
        assert (cop["A"] == 5).all()
        assert not (float_frame["A"] == 5).all()

    def test_constructor_frame_shallow_copy(self, float_frame):
        # constructing a DataFrame from DataFrame with copy=False should still
        # give a "shallow" copy (share data, not attributes)
        # https://github.com/pandas-dev/pandas/issues/49523
        orig = float_frame.copy()
        cop = pd.DataFrame(float_frame)
        assert cop._mgr is not float_frame._mgr
        # Overwriting index of copy doesn't change original
        cop.index = np.arange(len(cop))
        tm.assert_frame_equal(float_frame, orig)

    def test_constructor_ndarray_copy(self, float_frame):
        arr = float_frame.values.copy()
        df = pd.DataFrame(arr)

        arr[5] = 5
        assert not (df.values[5] == 5).all()
        df = pd.DataFrame(arr, copy=True)
        arr[6] = 6
        assert not (df.values[6] == 6).all()

    def test_constructor_series_copy(self, float_frame):
        series = float_frame._series

        df = pd.DataFrame({"A": series["A"]}, copy=True)
        # TODO can be replaced with `df.loc[:, "A"] = 5` after deprecation about
        # inplace mutation is enforced
        df.loc[df.index[0] : df.index[-1], "A"] = 5

        assert not (series["A"] == 5).all()

    @pytest.mark.parametrize(
        "df",
        [
            pd.DataFrame([[1, 2, 3], [4, 5, 6]], index=[1, np.nan]),
            pd.DataFrame([[1, 2, 3], [4, 5, 6]], columns=[1.1, 2.2, np.nan]),
            pd.DataFrame(
                [[0, 1, 2, 3], [4, 5, 6, 7]], columns=[np.nan, 1.1, 2.2, np.nan]
            ),
            pd.DataFrame(
                [[0.0, 1, 2, 3.0], [4, 5, 6, 7]], columns=[np.nan, 1.1, 2.2, np.nan]
            ),
            pd.DataFrame([[0.0, 1, 2, 3.0], [4, 5, 6, 7]], columns=[np.nan, 1, 2, 2]),
        ],
    )
    def test_constructor_with_nas(self, df):
        # GH 5016
        # na's in indices
        # GH 21428 (non-unique columns)

        for i in range(len(df.columns)):
            df.iloc[:, i]

        indexer = np.arange(len(df.columns))[pd.isna(df.columns)]

        # No NaN found -> error
        if len(indexer) == 0:
            with pytest.raises(KeyError, match="^nan$"):
                df.loc[:, np.nan]
        # single nan should result in Series
        elif len(indexer) == 1:
            tm.assert_series_equal(df.iloc[:, indexer[0]], df.loc[:, np.nan])
        # multiple nans should result in DataFrame
        else:
            tm.assert_frame_equal(df.iloc[:, indexer], df.loc[:, np.nan])

    def test_constructor_lists_to_object_dtype(self):
        # from #1074
        d = pd.DataFrame({"a": [np.nan, False]})
        assert d["a"].dtype == np.object_
        assert not d["a"][1]

    def test_constructor_ndarray_categorical_dtype(self):
        cat = pd.Categorical(["A", "B", "C"])
        arr = np.array(cat).reshape(-1, 1)
        arr = np.broadcast_to(arr, (3, 4))

        result = pd.DataFrame(arr, dtype=cat.dtype)

        expected = pd.DataFrame({0: cat, 1: cat, 2: cat, 3: cat})
        tm.assert_frame_equal(result, expected)

    def test_constructor_categorical(self):
        # GH8626

        # dict creation
        df = pd.DataFrame({"A": list("abc")}, dtype="category")
        expected = pd.Series(list("abc"), dtype="category", name="A")
        tm.assert_series_equal(df["A"], expected)

        # to_frame
        s = pd.Series(list("abc"), dtype="category")
        result = s.to_frame()
        expected = pd.Series(list("abc"), dtype="category", name=0)
        tm.assert_series_equal(result[0], expected)
        result = s.to_frame(name="foo")
        expected = pd.Series(list("abc"), dtype="category", name="foo")
        tm.assert_series_equal(result["foo"], expected)

        # list-like creation
        df = pd.DataFrame(list("abc"), dtype="category")
        expected = pd.Series(list("abc"), dtype="category", name=0)
        tm.assert_series_equal(df[0], expected)

    def test_construct_from_1item_list_of_categorical(self):
        # pre-2.0 this behaved as DataFrame({0: cat}), in 2.0 we remove
        #  Categorical special case
        # pre-3.1 this lost the Categorical dtype, going through object
        #  inference; GH#49593 preserves uniform EA dtypes
        cat = pd.Categorical(list("abc"))
        df = pd.DataFrame([cat])
        expected = pd.DataFrame(
            {idx: pd.Categorical([val], dtype=cat.dtype) for idx, val in enumerate(cat)}
        )
        tm.assert_frame_equal(df, expected)

    def test_construct_from_list_of_categoricals(self):
        # pre-2.0 this behaved as DataFrame({0: cat}), in 2.0 we remove
        #  Categorical special case

        df = pd.DataFrame([pd.Categorical(list("abc")), pd.Categorical(list("abd"))])
        expected = pd.DataFrame([["a", "b", "c"], ["a", "b", "d"]])
        tm.assert_frame_equal(df, expected)

    def test_from_nested_listlike_mixed_types(self):
        # pre-2.0 this behaved as DataFrame({0: cat}), in 2.0 we remove
        #  Categorical special case
        # mixed
        df = pd.DataFrame([pd.Categorical(list("abc")), list("def")])
        expected = pd.DataFrame([["a", "b", "c"], ["d", "e", "f"]])
        tm.assert_frame_equal(df, expected)

    def test_construct_from_listlikes_mismatched_lengths(self):
        # GH#65751 ragged input is padded with NaN, which is deprecated
        msg = "Constructing a DataFrame from a list of sequences with mismatched"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            df = pd.DataFrame(
                [pd.Categorical(list("abc")), pd.Categorical(list("abdefg"))]
            )
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            expected = pd.DataFrame([list("abc"), list("abdefg")])
        tm.assert_frame_equal(df, expected)

    def test_construct_ragged_list_deprecated(self):
        # GH#65751 constructing from sequences of mismatched lengths pads the
        #  shorter ones with NaN out to the longest, which is deprecated
        msg = "Constructing a DataFrame from a list of sequences with mismatched"
        expected = pd.DataFrame({0: [1, 3], 1: [2, 4], 2: [np.nan, 5]})

        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.DataFrame([[1, 2], [3, 4, 5]])
        tm.assert_frame_equal(result, expected)

        # list of tuples takes the same code path
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.DataFrame([(1, 2), (3, 4, 5)])
        tm.assert_frame_equal(result, expected)

        # equal-length sequences are unaffected
        with tm.assert_produces_warning(None):
            pd.DataFrame([[1, 2], [3, 4]])

    @pytest.mark.parametrize(
        "first_row",
        [
            ["A1", "A2"],
            ("A1", "A2"),
            np.array(["A1", "A2"], dtype=object),
            np.array(["A1", "A2"]),
            np.array([b"A1", b"A2"]),
        ],
    )
    @pytest.mark.parametrize("str_row", ["BC", np.str_("BC"), b"BC", np.bytes_(b"BC")])
    def test_construct_listlike_then_str_row_deprecated(self, first_row, str_row):
        # GH#50461 a str or bytes row is split into its elements
        msg = "a str or bytes row after a list-like row is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            pd.DataFrame([first_row, str_row])

    @pytest.mark.parametrize("first_row", [[1, 2], np.array([1, 2]), {1, 2}], ids=type)
    @pytest.mark.parametrize(
        "row",
        [3, np.int64(3), np.array(3), np.nan, None, pd.Timestamp("2020-01-01")],
    )
    def test_construct_listlike_then_scalar_row_raises(self, first_row, row):
        # GH#29213
        msg = "the row at position 2 has type"
        with pytest.raises(TypeError, match=msg):
            pd.DataFrame([first_row, first_row, row])

    @pytest.mark.parametrize(
        "row", [3, np.int64(3), np.array(3), pd.Timestamp("2020-01-01")]
    )
    def test_construct_tuple_then_scalar_row_raises(self, row):
        # GH#29213 null rows are padded, see test_construct_tuple_then_null_row_padded
        msg = "the row at position 2 has type"
        with pytest.raises(TypeError, match=msg):
            pd.DataFrame([(1, 2), (1, 2), row])

    @pytest.mark.parametrize("row", [np.nan, None])
    def test_construct_tuple_then_null_row_padded(self, row):
        # GH#29213 a null row after a tuple row is still padded with NaN
        msg = "mismatched lengths is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.DataFrame([(1, 2), (1, 2), row])
        expected = pd.DataFrame([[1.0, 2.0], [1.0, 2.0], [np.nan, np.nan]])
        tm.assert_frame_equal(result, expected)

    def test_construct_listlike_then_iterable_row(self):
        # GH#29213 a row that is iterable but not list-like is still accepted
        row = (ctypes.c_int * 2)(5, 6)
        result = pd.DataFrame([np.array([1, 2]), row])
        expected = pd.DataFrame([[1, 2], [5, 6]])
        tm.assert_frame_equal(result, expected)

    def test_constructor_categorical_series(self):
        items = [1, 2, 3, 1]
        exp = pd.Series(items).astype("category")
        res = pd.Series(items, dtype="category")
        tm.assert_series_equal(res, exp)

        items = ["a", "b", "c", "a"]
        exp = pd.Series(items).astype("category")
        res = pd.Series(items, dtype="category")
        tm.assert_series_equal(res, exp)

        # insert into frame with different index
        # GH 8076
        index = pd.date_range("20000101", periods=3)
        expected = pd.Series(
            pd.Categorical(values=[np.nan, np.nan, np.nan], categories=["a", "b", "c"])
        )
        expected.index = index

        expected = pd.DataFrame({"x": expected})
        df = pd.DataFrame(
            {"x": pd.Series(["a", "b", "c"], dtype="category")}, index=index
        )
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize(
        "dtype",
        tm.ALL_NUMERIC_DTYPES
        + tm.DATETIME64_DTYPES
        + tm.TIMEDELTA64_DTYPES
        + tm.BOOL_DTYPES,
    )
    def test_check_dtype_empty_numeric_column(self, dtype):
        # GH24386: Ensure dtypes are set correctly for an empty DataFrame.
        # Empty DataFrame is generated via dictionary data with non-overlapping columns.
        data = pd.DataFrame({"a": [1, 2]}, columns=["b"], dtype=dtype)

        assert data.b.dtype == dtype

    @pytest.mark.parametrize(
        "dtype", tm.STRING_DTYPES + tm.BYTES_DTYPES + tm.OBJECT_DTYPES
    )
    def test_check_dtype_empty_string_column(self, dtype):
        # GH24386: Ensure dtypes are set correctly for an empty DataFrame.
        # Empty DataFrame is generated via dictionary data with non-overlapping columns.
        data = pd.DataFrame({"a": [1, 2]}, columns=["b"], dtype=dtype)
        assert data.b.dtype.name == "object"

    def test_to_frame_with_falsey_names(self):
        # GH 16114
        result = pd.Series(name=0, dtype=object).to_frame().dtypes
        expected = pd.Series({0: object})
        tm.assert_series_equal(result, expected)

        result = pd.DataFrame(pd.Series(name=0, dtype=object)).dtypes
        tm.assert_series_equal(result, expected)

    @pytest.mark.arm_slow
    @pytest.mark.parametrize("dtype", [None, "uint8", "category"])
    def test_constructor_range_dtype(self, dtype):
        expected = pd.DataFrame({"A": [0, 1, 2, 3, 4]}, dtype=dtype or "int64")

        # GH 26342
        result = pd.DataFrame(range(5), columns=["A"], dtype=dtype)
        tm.assert_frame_equal(result, expected)

        # GH 16804
        result = pd.DataFrame({"A": range(5)}, dtype=dtype)
        tm.assert_frame_equal(result, expected)

    def test_frame_from_list_subclass(self):
        # GH21226
        class List(list):
            pass

        expected = pd.DataFrame([[1, 2, 3], [4, 5, 6]])
        result = pd.DataFrame(List([List([1, 2, 3]), List([4, 5, 6])]))
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "extension_arr",
        [
            pd.Categorical(list("aabbc")),
            SparseArray([1, np.nan, np.nan, np.nan]),
            IntervalArray([pd.Interval(0, 1), pd.Interval(1, 5)]),
            PeriodArray(pd.period_range(start="1/1/2017", end="1/1/2018", freq="M")),
        ],
    )
    def test_constructor_with_extension_array(self, extension_arr):
        # GH11363
        expected = pd.DataFrame(pd.Series(extension_arr))
        result = pd.DataFrame(extension_arr)
        tm.assert_frame_equal(result, expected)

    def test_datetime_date_tuple_columns_from_dict(self):
        # GH 10863
        v = date(2011, 1, 1)
        tup = v, v
        result = pd.DataFrame(
            {tup: pd.Series(range(3), index=range(3))},
            columns=pd.Index([tup], tupleize_cols=False),
        )
        expected = pd.DataFrame([0, 1, 2], columns=pd.Index(pd.Series([tup])))
        tm.assert_frame_equal(result, expected)

    def test_datetime_date_tuple_columns_from_dict_timestamp_keys(self):
        # GH#36131 a Timestamp key does not match a date column, so this behaves
        #  like any other non-matching key and gives an empty frame
        day = date(2011, 1, 1)
        tup = day, day
        ts = pd.Timestamp(day) + timedelta(hours=1)
        result = pd.DataFrame(
            {(ts, ts): pd.Series(range(3), index=range(3))},
            columns=pd.Index([tup], tupleize_cols=False),
        )
        expected = pd.DataFrame(columns=pd.Index(pd.Series([tup])))
        tm.assert_frame_equal(result, expected)

    def test_construct_with_two_categoricalindex_series(self):
        # GH 14600
        s1 = pd.Series(
            [39, 6, 4], index=pd.CategoricalIndex(["female", "male", "unknown"])
        )
        s2 = pd.Series(
            [2, 152, 2, 242, 150],
            index=pd.CategoricalIndex(["f", "female", "m", "male", "unknown"]),
        )
        result = pd.DataFrame([s1, s2])
        expected = pd.DataFrame(
            np.array([[39, 6, 4, np.nan, np.nan], [152.0, 242.0, 150.0, 2.0, 2.0]]),
            columns=["female", "male", "unknown", "f", "m"],
        )
        tm.assert_frame_equal(result, expected)

    def test_constructor_series_nonexact_categoricalindex(self):
        # GH 42424
        ser = pd.Series(range(100))
        ser1 = pd.cut(ser, 10).value_counts().head(5)
        ser2 = pd.cut(ser, 10).value_counts().tail(5)
        result = pd.DataFrame({"1": ser1, "2": ser2})
        index = pd.CategoricalIndex(
            [
                pd.Interval(-0.099, 9.9, closed="right"),
                pd.Interval(9.9, 19.8, closed="right"),
                pd.Interval(19.8, 29.7, closed="right"),
                pd.Interval(29.7, 39.6, closed="right"),
                pd.Interval(39.6, 49.5, closed="right"),
                pd.Interval(49.5, 59.4, closed="right"),
                pd.Interval(59.4, 69.3, closed="right"),
                pd.Interval(69.3, 79.2, closed="right"),
                pd.Interval(79.2, 89.1, closed="right"),
                pd.Interval(89.1, 99, closed="right"),
            ],
            ordered=True,
        )
        expected = pd.DataFrame(
            {"1": [10] * 5 + [np.nan] * 5, "2": [np.nan] * 5 + [10] * 5}, index=index
        )
        tm.assert_frame_equal(expected, result)

    def test_from_M8_structured(self):
        dates = [(datetime(2012, 9, 9, 0, 0), datetime(2012, 9, 8, 15, 10))]
        arr = np.array(dates, dtype=[("Date", "M8[us]"), ("Forecasting", "M8[us]")])
        df = pd.DataFrame(arr)

        assert df["Date"][0] == dates[0][0]
        assert df["Forecasting"][0] == dates[0][1]

        s = pd.Series(arr["Date"])
        assert isinstance(s[0], pd.Timestamp)
        assert s[0] == dates[0][0]

    def test_from_datetime_subclass(self):
        # GH21142 Verify whether Datetime subclasses are also of dtype datetime
        class DatetimeSubclass(datetime):
            pass

        data = pd.DataFrame({"datetime": [DatetimeSubclass(2020, 1, 1, 1, 1)]})
        assert data.datetime.dtype == "datetime64[us]"

    def test_with_mismatched_index_length_raises(self):
        # GH#33437
        dti = pd.date_range("2016-01-01", periods=3, tz="America/Los_Angeles")
        msg = "|".join(
            ["Shape of passed values", "Passed arrays should have the same length"]
        )
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(dti, index=range(4))

    def test_frame_ctor_datetime64_column(self):
        rng = pd.date_range("1/1/2000 00:00:00", "1/1/2000 1:59:50", freq="10s")
        dates = np.asarray(rng)

        df = pd.DataFrame(
            {"A": np.random.default_rng(2).standard_normal(len(rng)), "B": dates}
        )
        assert np.issubdtype(df["B"].dtype, np.dtype("M8[ns]"))

    def test_dataframe_constructor_infer_multiindex(self):
        index_lists = [["a", "a", "b", "b"], ["x", "y", "x", "y"]]

        with tm.assert_produces_warning(
            Pandas4Warning, match="Passing a list of arrays as an index"
        ):
            multi = pd.DataFrame(
                np.random.default_rng(2).standard_normal((4, 4)),
                index=[np.array(x) for x in index_lists],
            )
        assert isinstance(multi.index, pd.MultiIndex)
        assert not isinstance(multi.columns, pd.MultiIndex)

        with tm.assert_produces_warning(
            Pandas4Warning, match="Passing a list of arrays as an index"
        ):
            multi = pd.DataFrame(
                np.random.default_rng(2).standard_normal((4, 4)), columns=index_lists
            )
        assert isinstance(multi.columns, pd.MultiIndex)

    def test_constructor_reindex_integer_multiindex_to_flat(self):
        # GH#26460 constructing from a unique integer-MultiIndex DataFrame with a
        #  flat integer index reindexes rather than raising a buffer-dtype error
        df = pd.DataFrame(
            np.arange(9.0).reshape(3, 3),
            columns=pd.MultiIndex.from_arrays([[2, 2, 4], [6, 8, 10]]),
            index=pd.MultiIndex.from_arrays([[4, 4, 8], [8, 10, 12]]),
        )
        result = pd.DataFrame(df.iloc[[0, 1]], index=[8, 10])
        expected = pd.DataFrame(np.nan, index=pd.Index([8, 10]), columns=df.columns)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "input_vals",
        [
            ([1, 2]),
            (["1", "2"]),
            (list(pd.date_range("1/1/2011", periods=2, freq="h"))),
            (
                list(
                    pd.date_range(
                        "1/1/2011", periods=2, freq="h", tz="America/New_York"
                    )
                )
            ),
            ([pd.Interval(left=0, right=5)]),
        ],
    )
    def test_constructor_list_str(self, input_vals, string_dtype):
        # GH#16605
        # Ensure that data elements are converted to strings when
        # dtype is str, 'str', or 'U'

        result = pd.DataFrame({"A": input_vals}, dtype=string_dtype)
        expected = pd.DataFrame({"A": input_vals}).astype({"A": string_dtype})
        tm.assert_frame_equal(result, expected)

    def test_constructor_list_str_na(self, string_dtype):
        result = pd.DataFrame({"A": [1.0, 2.0, None]}, dtype=string_dtype)
        expected = pd.DataFrame({"A": ["1.0", "2.0", None]}, dtype=object)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("copy", [False, True])
    def test_dict_nocopy(
        self,
        copy,
        any_numeric_ea_dtype,
        any_numpy_dtype,
    ):
        a = np.array([1, 2], dtype=any_numpy_dtype)
        b = np.array([3, 4], dtype=any_numpy_dtype)
        if b.dtype.kind in ["S", "U"]:
            # These get cast, making the checks below more cumbersome
            pytest.skip(f"{b.dtype} get cast, making the checks below more cumbersome")

        c = pd.array([1, 2], dtype=any_numeric_ea_dtype)
        c_orig = c.copy()
        df = pd.DataFrame({"a": a, "b": b, "c": c}, copy=copy)

        def get_base(obj):
            if isinstance(obj, np.ndarray):
                return obj.base
            elif isinstance(obj.dtype, np.dtype):
                # i.e. DatetimeArray, TimedeltaArray
                return obj._ndarray.base
            else:
                raise TypeError

        def check_views(c_only: bool = False):
            # Check that the underlying data behind df["c"] is still `c`
            #  after setting with iloc.  Since we don't know which entry in
            #  df._mgr.blocks corresponds to df["c"], we just check that exactly
            #  one of these arrays is `c`.  GH#38939
            assert sum(x.values is c for x in df._mgr.blocks) == 1
            if c_only:
                # If we ever stop consolidating in setitem_with_indexer,
                #  this will become unnecessary.
                return

            assert (
                sum(
                    get_base(x.values) is a
                    for x in df._mgr.blocks
                    if isinstance(x.values.dtype, np.dtype)
                )
                == 1
            )
            assert (
                sum(
                    get_base(x.values) is b
                    for x in df._mgr.blocks
                    if isinstance(x.values.dtype, np.dtype)
                )
                == 1
            )

        if not copy:
            # constructor preserves views
            check_views()

        # TODO: most of the rest of this test belongs in indexing tests
        should_raise = not lib.is_np_dtype(df.dtypes.iloc[0], "fciuO")
        if should_raise:
            with pytest.raises(TypeError, match="Invalid value"):
                df.iloc[0, 0] = 0
                df.iloc[0, 1] = 0
            return
        else:
            df.iloc[0, 0] = 0
            df.iloc[0, 1] = 0
        if not copy:
            check_views(True)

        # FIXME(GH#35417): until GH#35417, iloc.setitem into EA values does not preserve
        #  view, so we have to check in the other direction
        df.iloc[:, 2] = pd.array([45, 46], dtype=c.dtype)
        assert df.dtypes.iloc[2] == c.dtype
        if copy:
            if a.dtype.kind == "M":
                assert a[0] == a.dtype.type(1, "ns")
                assert b[0] == b.dtype.type(3, "ns")
            else:
                assert a[0] == a.dtype.type(1)
                assert b[0] == b.dtype.type(3)
            # FIXME(GH#35417): enable after GH#35417
            assert c[0] == c_orig[0]  # i.e. df.iloc[0, 2]=45 did *not* update c

    def test_construct_from_dict_ea_series(self):
        # GH#53744 - default of copy=True should also apply for Series with
        # extension dtype
        ser = pd.Series([1, 2, 3], dtype="Int64")
        df = pd.DataFrame({"a": ser})
        assert not np.shares_memory(ser.values._data, df["a"].values._data)

    def test_from_series_with_name_with_columns(self):
        # GH 7893
        result = pd.DataFrame(pd.Series(1, name="foo"), columns=["bar"])
        expected = pd.DataFrame(columns=["bar"])
        tm.assert_frame_equal(result, expected)

    def test_nested_list_columns(self):
        # GH 14467
        msg = "Passing a list of arrays as an index"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.DataFrame(
                [[1, 2, 3], [4, 5, 6]], columns=[["A", "A", "A"], ["a", "b", "c"]]
            )
        expected = pd.DataFrame(
            [[1, 2, 3], [4, 5, 6]],
            columns=pd.MultiIndex.from_tuples([("A", "a"), ("A", "b"), ("A", "c")]),
        )
        tm.assert_frame_equal(result, expected)

    def test_from_2d_object_array_of_periods_or_intervals(self):
        # Period analogue to GH#26825
        pi = pd.period_range("2016-04-05", periods=3)
        data = pi._data.astype(object).reshape(1, -1)
        df = pd.DataFrame(data)
        assert df.shape == (1, 3)
        assert (df.dtypes == pi.dtype).all()
        assert (df == pi).all().all()

        ii = pd.IntervalIndex.from_breaks([3, 4, 5, 6])
        data2 = ii._data.astype(object).reshape(1, -1)
        df2 = pd.DataFrame(data2)
        assert df2.shape == (1, 3)
        assert (df2.dtypes == ii.dtype).all()
        assert (df2 == ii).all().all()

        # mixed
        data3 = np.r_[data, data2, data, data2].T
        df3 = pd.DataFrame(data3)
        expected = pd.DataFrame({0: pi, 1: ii, 2: pi, 3: ii})
        tm.assert_frame_equal(df3, expected)

    @pytest.mark.parametrize(
        "col_a, col_b",
        [
            ([[1], [2]], np.array([[1], [2]])),
            (np.array([[1], [2]]), [[1], [2]]),
            (np.array([[1], [2]]), np.array([[1], [2]])),
        ],
    )
    def test_error_from_2darray(self, col_a, col_b):
        msg = "Per-column arrays must each be 1-dimensional"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame({"a": col_a, "b": col_b})

    def test_from_dict_with_missing_copy_false(self):
        # GH#45369 filled columns should not be views of one another
        df = pd.DataFrame(index=[1, 2, 3], columns=["a", "b", "c"], copy=False)
        assert not np.shares_memory(df["a"]._values, df["b"]._values)

        df.iloc[0, 0] = 0
        expected = pd.DataFrame(
            {
                "a": [0, np.nan, np.nan],
                "b": [np.nan, np.nan, np.nan],
                "c": [np.nan, np.nan, np.nan],
            },
            index=[1, 2, 3],
            dtype=object,
        )
        tm.assert_frame_equal(df, expected)

    def test_construction_empty_array_multi_column_raises(self):
        # GH#46822
        msg = r"Shape of passed values is \(0, 1\), indices imply \(0, 2\)"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(data=np.array([]), columns=["a", "b"])

    def test_construct_with_strings_and_none(self):
        # GH#32218
        df = pd.DataFrame(["1", "2", None], columns=["a"], dtype="str")
        expected = pd.DataFrame({"a": ["1", "2", None]}, dtype="str")
        tm.assert_frame_equal(df, expected)

    @pytest.mark.filterwarnings(
        "ignore:The 'future.infer_string' option:pandas.errors.Pandas4Warning"
    )
    def test_frame_string_inference(self):
        # GH#54430
        dtype = pd.StringDtype(na_value=np.nan)
        expected = pd.DataFrame(
            {"a": ["a", "b"]}, dtype=dtype, columns=pd.Index(["a"], dtype=dtype)
        )
        with pd.option_context("future.infer_string", True):
            df = pd.DataFrame({"a": ["a", "b"]})
        tm.assert_frame_equal(df, expected)

        expected = pd.DataFrame(
            {"a": ["a", "b"]},
            dtype=dtype,
            columns=pd.Index(["a"], dtype=dtype),
            index=pd.Index(["x", "y"], dtype=dtype),
        )
        with pd.option_context("future.infer_string", True):
            df = pd.DataFrame({"a": ["a", "b"]}, index=["x", "y"])
        tm.assert_frame_equal(df, expected)

        expected = pd.DataFrame(
            {"a": ["a", 1]}, dtype="object", columns=pd.Index(["a"], dtype=dtype)
        )
        with pd.option_context("future.infer_string", True):
            df = pd.DataFrame({"a": ["a", 1]})
        tm.assert_frame_equal(df, expected)

        expected = pd.DataFrame(
            {"a": ["a", "b"]}, dtype="object", columns=pd.Index(["a"], dtype=dtype)
        )
        with pd.option_context("future.infer_string", True):
            df = pd.DataFrame({"a": ["a", "b"]}, dtype="object")
        tm.assert_frame_equal(df, expected)

    @pytest.mark.filterwarnings(
        "ignore:The 'future.infer_string' option:pandas.errors.Pandas4Warning"
    )
    def test_frame_string_inference_array_string_dtype(self):
        # GH#54496
        dtype = pd.StringDtype(na_value=np.nan)
        expected = pd.DataFrame(
            {"a": ["a", "b"]}, dtype=dtype, columns=pd.Index(["a"], dtype=dtype)
        )
        with pd.option_context("future.infer_string", True):
            df = pd.DataFrame({"a": np.array(["a", "b"])})
        tm.assert_frame_equal(df, expected)

        expected = pd.DataFrame({0: ["a", "b"], 1: ["c", "d"]}, dtype=dtype)
        with pd.option_context("future.infer_string", True):
            df = pd.DataFrame(np.array([["a", "c"], ["b", "d"]]))
        tm.assert_frame_equal(df, expected)

        expected = pd.DataFrame(
            {"a": ["a", "b"], "b": ["c", "d"]},
            dtype=dtype,
            columns=pd.Index(["a", "b"], dtype=dtype),
        )
        with pd.option_context("future.infer_string", True):
            df = pd.DataFrame(np.array([["a", "c"], ["b", "d"]]), columns=["a", "b"])
        tm.assert_frame_equal(df, expected)

    @pytest.mark.filterwarnings(
        "ignore:The 'future.infer_string' option:pandas.errors.Pandas4Warning"
    )
    def test_frame_string_inference_block_dim(self):
        # GH#55363
        with pd.option_context("future.infer_string", True):
            df = pd.DataFrame(np.array([["hello", "goodbye"], ["hello", "Hello"]]))
        assert df._mgr.blocks[0].ndim == 2

    @pytest.mark.parametrize("klass", [pd.Series, pd.Index])
    def test_inference_on_pandas_objects(self, klass):
        # GH#56012
        obj = klass([pd.Timestamp("2019-12-31")], dtype=object)
        result = pd.DataFrame(obj, columns=["a"])
        assert result.dtypes.iloc[0] == np.object_

        result = pd.DataFrame({"a": obj})
        assert result.dtypes.iloc[0] == np.object_

    def test_dict_keys_returns_rangeindex(self):
        result = pd.DataFrame({0: [1], 1: [2]}).columns
        expected = pd.RangeIndex(2)
        tm.assert_index_equal(result, expected, exact=True)

    @pytest.mark.parametrize(
        "cons",
        [pd.Series, pd.Index, pd.DatetimeIndex, pd.DataFrame, pd.array, pd.to_datetime],
    )
    def test_construction_datetime_resolution_inference(self, cons):
        ts = pd.Timestamp(2999, 1, 1)
        ts2 = ts.tz_localize("America/Los_Angeles")

        obj = cons([ts])
        res_dtype = tm.get_dtype(obj)
        assert res_dtype == "M8[us]", res_dtype

        obj2 = cons([ts2])
        res_dtype2 = tm.get_dtype(obj2)
        assert res_dtype2 == "M8[us, America/Los_Angeles]", res_dtype2

    def test_construction_nan_value_timedelta64_dtype(self):
        # GH#60064
        result = pd.DataFrame([None, 1], dtype="timedelta64[ns]")
        expected = pd.DataFrame(
            ["NaT", "0 days 00:00:00.000000001"], dtype="timedelta64[ns]"
        )
        tm.assert_frame_equal(result, expected)

    def test_dataframe_from_array_like_with_name_attribute(self):
        # GH#61443
        class DummyArray(np.ndarray):
            def __new__(cls, input_array):
                obj = np.asarray(input_array).view(cls)
                obj.name = "foo"
                return obj

        dummy = DummyArray(np.eye(3))
        df = pd.DataFrame(dummy)
        expected = pd.DataFrame(np.eye(3))
        tm.assert_frame_equal(df, expected)


class TestDataFrameConstructorIndexInference:
    def test_frame_from_dict_of_series_overlapping_monthly_period_indexes(self):
        rng1 = pd.period_range("1/1/1999", "1/1/2012", freq="M")
        s1 = pd.Series(np.random.default_rng(2).standard_normal(len(rng1)), rng1)

        rng2 = pd.period_range("1/1/1980", "12/1/2001", freq="M")
        s2 = pd.Series(np.random.default_rng(2).standard_normal(len(rng2)), rng2)
        df = pd.DataFrame({"s1": s1, "s2": s2})

        exp = pd.period_range("1/1/1980", "1/1/2012", freq="M")
        tm.assert_index_equal(df.index, exp)

    def test_frame_from_dict_with_mixed_tzaware_indexes(self):
        # GH#44091
        dti = pd.date_range("2016-01-01", periods=3)

        ser1 = pd.Series(range(3), index=dti)
        ser2 = pd.Series(range(3), index=dti.tz_localize("UTC"))
        ser3 = pd.Series(range(3), index=dti.tz_localize("America/Chicago"))
        ser4 = pd.Series(range(3))

        # no tz-naive, but we do have mixed tzs and a non-DTI
        df1 = pd.DataFrame({"A": ser2, "B": ser3, "C": ser4})
        exp_index = pd.Index(
            list(ser2.index) + list(ser3.index) + list(ser4.index), dtype=object
        )
        tm.assert_index_equal(df1.index, exp_index)

        df2 = pd.DataFrame({"A": ser2, "C": ser4, "B": ser3})
        exp_index3 = pd.Index(
            list(ser2.index) + list(ser4.index) + list(ser3.index), dtype=object
        )
        tm.assert_index_equal(df2.index, exp_index3)

        df3 = pd.DataFrame({"B": ser3, "A": ser2, "C": ser4})
        exp_index3 = pd.Index(
            list(ser3.index) + list(ser2.index) + list(ser4.index), dtype=object
        )
        tm.assert_index_equal(df3.index, exp_index3)

        df4 = pd.DataFrame({"C": ser4, "B": ser3, "A": ser2})
        exp_index4 = pd.Index(
            list(ser4.index) + list(ser3.index) + list(ser2.index), dtype=object
        )
        tm.assert_index_equal(df4.index, exp_index4)

        # TODO: not clear if these raising is desired (no extant tests),
        #  but this is de facto behavior 2021-12-22
        msg = "Cannot join tz-naive with tz-aware DatetimeIndex"
        with pytest.raises(TypeError, match=msg):
            pd.DataFrame({"A": ser2, "B": ser3, "C": ser4, "D": ser1})
        with pytest.raises(TypeError, match=msg):
            pd.DataFrame({"A": ser2, "B": ser3, "D": ser1})
        with pytest.raises(TypeError, match=msg):
            pd.DataFrame({"D": ser1, "A": ser2, "B": ser3})

    @pytest.mark.parametrize(
        "key_val, col_vals, col_type",
        [
            ["3", ["3", "4"], "utf8"],
            [3, [3, 4], "int8"],
        ],
    )
    def test_dict_data_arrow_column_expansion(self, key_val, col_vals, col_type):
        # GH 53617
        pa = pytest.importorskip("pyarrow")
        cols = pd.arrays.ArrowExtensionArray(
            pa.array(col_vals, type=pa.dictionary(pa.int8(), getattr(pa, col_type)()))
        )
        result = pd.DataFrame({key_val: [1, 2]}, columns=cols)
        expected = pd.DataFrame([[1, np.nan], [2, np.nan]], columns=cols)
        expected.isetitem(1, expected.iloc[:, 1].astype(object))
        tm.assert_frame_equal(result, expected)


class TestDataFrameConstructorWithDtypeCoercion:
    def test_floating_values_integer_dtype(self):
        # GH#40110 make DataFrame behavior with arraylike floating data and
        #  inty dtype match Series behavior

        arr = np.random.default_rng(2).standard_normal((10, 5))

        # GH#49599 in 2.0 we raise instead of either
        #  a) silently ignoring dtype and returningfloat (the old Series behavior) or
        #  b) rounding (the old DataFrame behavior)
        msg = "Trying to coerce float values to integers"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(arr, dtype="i8")

        df = pd.DataFrame(arr.round(), dtype="i8")
        assert (df.dtypes == "i8").all()

        # with NaNs, we go through a different path with a different warning
        arr[0, 0] = np.nan
        msg = r"Cannot convert non-finite values \(NA or inf\) to integer"
        with pytest.raises(IntCastingNaNError, match=msg):
            pd.DataFrame(arr, dtype="i8")
        with pytest.raises(IntCastingNaNError, match=msg):
            pd.Series(arr[0], dtype="i8")
        # The future (raising) behavior matches what we would get via astype:
        msg = r"Cannot convert non-finite values \(NA or inf\) to integer"
        with pytest.raises(IntCastingNaNError, match=msg):
            pd.DataFrame(arr).astype("i8")
        with pytest.raises(IntCastingNaNError, match=msg):
            pd.Series(arr[0]).astype("i8")

    def test_intenum_dtype_object_preserved(self):
        # GH#59380 - IntEnum members should not be cast to int when
        # dtype=object is specified, matching Series behavior.
        class Color(IntEnum):
            BLUE = 1
            RED = 2

        colors = [Color.BLUE, Color.RED]

        result = pd.DataFrame(colors, columns=["color"], dtype=object)
        assert result["color"].dtype == object
        assert all(isinstance(v, Color) for v in result["color"])

        # Series with dtype=object correctly preserves IntEnum
        ser = pd.Series(colors, dtype=object)
        assert all(isinstance(v, Color) for v in ser)

        # GH#59380 - mixed-type data with dtype=object preserves the
        # original Python scalar types instead of converting them
        mixed = pd.DataFrame([1, 2.5, 3], dtype=object)
        assert [type(v) for v in mixed[0]] == [int, float, int]


@pytest.mark.parametrize("data", [[[1], [np.nan]], {0: [1, np.nan]}])
def test_constructor_nan_masked_dtype_distinguish_nan_and_na(data):
    # GH#71870 list-of-lists NaN was inferred as NA, unlike dict-of-lists
    with pd.option_context("future.distinguish_nan_and_na", True):
        result = pd.DataFrame(data, dtype="Float64")
        expected = pd.DataFrame({0: pd.array([1.0, np.nan], dtype="Float64")})
        tm.assert_frame_equal(result, expected)

        with pytest.raises(ValueError, match="Cannot cast NaN value to Integer"):
            pd.DataFrame(data, dtype="Int64")


class TestDataFrameConstructorWithDatetimeTZ:
    @pytest.mark.parametrize("tz", ["America/New_York", "dateutil/America/New_York"])
    def test_construction_preserves_tzaware_dtypes(self, tz):
        # after GH#7822
        # these retain the timezones on dict construction
        dr = pd.date_range("2011/1/1", "2012/1/1", freq="W-FRI", unit="ns")
        dr_tz = dr.tz_localize(tz)
        df = pd.DataFrame({"A": "foo", "B": dr_tz}, index=dr)
        tz_expected = DatetimeTZDtype("ns", dr_tz.tzinfo)
        assert df["B"].dtype == tz_expected

        # GH#2810 (with timezones)
        datetimes_naive = [ts.to_pydatetime() for ts in dr]
        datetimes_with_tz = [ts.to_pydatetime() for ts in dr_tz]
        df = pd.DataFrame({"dr": dr})
        df["dr_tz"] = dr_tz
        df["datetimes_naive"] = datetimes_naive
        df["datetimes_with_tz"] = datetimes_with_tz
        result = df.dtypes
        expected = pd.Series(
            [
                np.dtype("datetime64[ns]"),
                DatetimeTZDtype(tz=tz),
                np.dtype("datetime64[us]"),
                DatetimeTZDtype(tz=tz, unit="us"),
            ],
            index=["dr", "dr_tz", "datetimes_naive", "datetimes_with_tz"],
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("pydt", [True, False])
    def test_constructor_data_aware_dtype_naive(self, tz_aware_fixture, pydt):
        # GH#25843, GH#41555, GH#33401
        tz = tz_aware_fixture
        ts = pd.Timestamp("2019", tz=tz)
        if pydt:
            ts = ts.to_pydatetime()

        msg = (
            "Cannot convert timezone-aware data to timezone-naive dtype. "
            r"Use pd.Series\(values\).dt.tz_localize\(None\) instead."
        )
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame({0: [ts]}, dtype="datetime64[ns]")

        msg2 = "Cannot unbox tzaware Timestamp to tznaive dtype"
        with pytest.raises(TypeError, match=msg2):
            pd.DataFrame({0: ts}, index=[0], dtype="datetime64[ns]")

        with pytest.raises(ValueError, match=msg):
            pd.DataFrame([ts], dtype="datetime64[ns]")

        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(np.array([ts], dtype=object), dtype="datetime64[ns]")

        with pytest.raises(TypeError, match=msg2):
            pd.DataFrame(ts, index=[0], columns=[0], dtype="datetime64[ns]")

        with pytest.raises(ValueError, match=msg):
            pd.DataFrame([pd.Series([ts])], dtype="datetime64[ns]")

        with pytest.raises(ValueError, match=msg):
            pd.DataFrame([[ts]], columns=[0], dtype="datetime64[ns]")

    def test_from_dict(self):
        # 8260
        # support datetime64 with tz

        idx = pd.Index(
            pd.date_range("20130101", periods=3, tz="America/New_York"), name="foo"
        )
        dr = pd.date_range("20130110", periods=3)

        # construction
        df = pd.DataFrame({"A": idx, "B": dr})
        assert df["A"].dtype, "M8[ns, America/New_York"
        assert df["A"].name == "A"
        tm.assert_series_equal(df["A"], pd.Series(idx, name="A"))
        tm.assert_series_equal(df["B"], pd.Series(dr, name="B"))

    def test_from_index(self):
        # from index
        idx2 = pd.date_range("20130101", periods=3, tz="America/New_York", name="foo")
        df2 = pd.DataFrame(idx2)
        tm.assert_series_equal(df2["foo"], pd.Series(idx2, name="foo"))
        df2 = pd.DataFrame(pd.Series(idx2))
        tm.assert_series_equal(df2["foo"], pd.Series(idx2, name="foo"))

        idx2 = pd.date_range("20130101", periods=3, tz="America/New_York")
        df2 = pd.DataFrame(idx2)
        tm.assert_series_equal(df2[0], pd.Series(idx2, name=0))
        df2 = pd.DataFrame(pd.Series(idx2))
        tm.assert_series_equal(df2[0], pd.Series(idx2, name=0))

    def test_frame_dict_constructor_datetime64_1680(self):
        dr = pd.date_range("1/1/2012", periods=10)
        s = pd.Series(dr, index=dr)

        # it works!
        pd.DataFrame({"a": "foo", "b": s}, index=dr)
        pd.DataFrame({"a": "foo", "b": s.values}, index=dr)

    def test_frame_datetime64_mixed_index_ctor_1681(self):
        dr = pd.date_range("2011/1/1", "2012/1/1", freq="W-FRI")
        ts = pd.Series(dr)

        # it works!
        d = pd.DataFrame({"A": "foo", "B": ts}, index=dr)
        assert d["B"].isna().all()

    def test_frame_timeseries_column(self):
        # GH19157
        dr = pd.date_range(
            start="20130101T10:00:00",
            periods=3,
            freq="min",
            tz="America/New_York",
            unit="ns",
        )
        result = pd.DataFrame(dr, columns=["timestamps"])
        expected = pd.DataFrame(
            {
                "timestamps": [
                    pd.Timestamp("20130101T10:00:00", tz="America/New_York"),
                    pd.Timestamp("20130101T10:01:00", tz="America/New_York"),
                    pd.Timestamp("20130101T10:02:00", tz="America/New_York"),
                ]
            },
            dtype="M8[ns, America/New_York]",
        )
        tm.assert_frame_equal(result, expected)

    def test_nested_dict_construction(self):
        # GH22227
        columns = ["Nevada", "Ohio"]
        pop = {
            "Nevada": {2001: 2.4, 2002: 2.9},
            "Ohio": {2000: 1.5, 2001: 1.7, 2002: 3.6},
        }
        result = pd.DataFrame(pop, index=[2001, 2002, 2003], columns=columns)
        expected = pd.DataFrame(
            [(2.4, 1.7), (2.9, 3.6), (np.nan, np.nan)],
            columns=columns,
            index=pd.Index([2001, 2002, 2003]),
        )
        tm.assert_frame_equal(result, expected)

    def test_from_tzaware_object_array(self):
        # GH#26825 2D object array of tzaware timestamps should not raise
        dti = pd.date_range("2016-04-05 04:30", periods=3, tz="UTC")
        data = dti._data.astype(object).reshape(1, -1)
        df = pd.DataFrame(data)
        assert df.shape == (1, 3)
        assert (df.dtypes == dti.dtype).all()
        assert (df == dti).all().all()

    def test_from_tzaware_mixed_object_array(self):
        # GH#26825
        arr = np.array(
            [
                [
                    pd.Timestamp("2013-01-01 00:00:00"),
                    pd.Timestamp("2013-01-02 00:00:00"),
                    pd.Timestamp("2013-01-03 00:00:00"),
                ],
                [
                    pd.Timestamp("2013-01-01 00:00:00-0500", tz="America/New_York"),
                    pd.NaT,
                    pd.Timestamp("2013-01-03 00:00:00-0500", tz="America/New_York"),
                ],
                [
                    pd.Timestamp("2013-01-01 00:00:00+0100", tz="CET"),
                    pd.NaT,
                    pd.Timestamp("2013-01-03 00:00:00+0100", tz="CET"),
                ],
            ],
            dtype=object,
        ).T
        res = pd.DataFrame(arr, columns=["A", "B", "C"])

        expected_dtypes = [
            "datetime64[us]",
            "datetime64[us, America/New_York]",
            "datetime64[us, CET]",
        ]
        assert (res.dtypes == expected_dtypes).all()

    def test_from_2d_ndarray_with_dtype(self):
        # GH#12513
        array_dim2 = np.arange(10).reshape((5, 2))
        df = pd.DataFrame(array_dim2, dtype="datetime64[ns, UTC]")

        expected = pd.DataFrame(array_dim2).astype("datetime64[ns, UTC]")
        tm.assert_frame_equal(df, expected)

    def test_from_2d_dt64_ndarray_with_tz_dtype(self):
        # GH#58517
        arr = np.array(
            ["2020-01-01", "2020-06-01", "2021-01-01", "2021-06-01"], dtype="M8[ns]"
        ).reshape(2, 2)
        result = pd.DataFrame(arr, dtype="datetime64[ns, America/New_York]")

        expected = pd.DataFrame(
            {
                i: pd.DatetimeIndex(arr[:, i]).tz_localize("America/New_York")
                for i in range(2)
            }
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("typ", [set, frozenset])
    def test_construction_from_set_raises(self, typ):
        # https://github.com/pandas-dev/pandas/issues/32582
        values = typ({1, 2, 3})
        msg = f"'{typ.__name__}' type is unordered"
        with pytest.raises(TypeError, match=msg):
            pd.DataFrame({"a": values})

        with pytest.raises(TypeError, match=msg):
            pd.Series(values)

    def test_construction_from_ndarray_datetimelike(self):
        # ensure the underlying arrays are properly wrapped as EA when
        # constructed from 2D ndarray
        arr = np.arange(0, 12, dtype="datetime64[ns]").reshape(4, 3)
        df = pd.DataFrame(arr)
        assert all(isinstance(block.values, DatetimeArray) for block in df._mgr.blocks)

    def test_construction_from_ndarray_with_eadtype_mismatched_columns(self):
        arr = np.random.default_rng(2).standard_normal((10, 2))
        dtype = pd.array([2.0]).dtype
        msg = r"len\(arrays\) must match len\(columns\)"
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(arr, columns=["foo"], dtype=dtype)

        arr2 = pd.array([2.0, 3.0, 4.0])
        with pytest.raises(ValueError, match=msg):
            pd.DataFrame(arr2, columns=["foo", "bar"])

    def test_columns_indexes_raise_on_sets(self):
        # GH 47215
        data = [[1, 2, 3], [4, 5, 6]]
        with pytest.raises(ValueError, match="index cannot be a set"):
            pd.DataFrame(data, index={"a", "b"})
        with pytest.raises(ValueError, match="columns cannot be a set"):
            pd.DataFrame(data, columns={"a", "b", "c"})

    def test_from_dict_with_columns_na_scalar(self):
        result = pd.DataFrame({"a": pd.NaT}, columns=["a"], index=range(2))
        expected = pd.DataFrame({"a": pd.Series([pd.NaT, pd.NaT])})
        tm.assert_frame_equal(result, expected)

    # TODO: make this not cast to object in pandas 3.0
    @pytest.mark.parametrize(
        "data",
        [
            {"a": ["a", "b", "c"], "b": [1.0, 2.0, 3.0], "c": ["d", "e", "f"]},
        ],
    )
    def test_np_string_array_object_cast(self, data):
        from numpy.dtypes import StringDType

        data["a"] = np.array(data["a"], dtype=StringDType())
        res = pd.DataFrame(data)
        assert res["a"].dtype == np.object_
        assert (res["a"] == data["a"]).all()

    def test_2d_ea_with_dtype_cast(self):
        # GH#64634 - Constructing a DataFrame from a 2D tz-aware DatetimeArray
        # with a different dtype
        dta = pd.array(pd.date_range("2020-01-01", periods=6, tz="UTC"))
        arr2d = dta.reshape(3, 2)

        result = pd.DataFrame(arr2d, dtype="datetime64[ns, America/New_York]")
        expected = pd.DataFrame(
            {
                0: arr2d[:, 0].astype("datetime64[ns, America/New_York]"),
                1: arr2d[:, 1].astype("datetime64[ns, America/New_York]"),
            }
        )
        tm.assert_frame_equal(result, expected)


def get1(obj):  # TODO: make a helper in tm?
    if isinstance(obj, pd.Series):
        return obj.iloc[0]
    else:
        return obj.iloc[0, 0]


class TestFromScalar:
    @pytest.fixture(params=[list, dict, None])
    def box(self, request):
        return request.param

    @pytest.fixture
    def constructor(self, frame_or_series, box):
        extra = {"index": range(2)}
        if frame_or_series is pd.DataFrame:
            extra["columns"] = ["A"]

        if box is None:
            return functools.partial(frame_or_series, **extra)

        elif box is dict:
            if frame_or_series is pd.Series:
                return lambda x, **kwargs: frame_or_series(
                    {0: x, 1: x}, **extra, **kwargs
                )
            else:
                return lambda x, **kwargs: frame_or_series({"A": x}, **extra, **kwargs)
        elif frame_or_series is pd.Series:
            return lambda x, **kwargs: frame_or_series([x, x], **extra, **kwargs)
        else:
            return lambda x, **kwargs: frame_or_series({"A": [x, x]}, **extra, **kwargs)

    @pytest.mark.parametrize("dtype", ["M8[ns]", "m8[ns]"])
    def test_from_nat_scalar(self, dtype, constructor):
        obj = constructor(pd.NaT, dtype=dtype)
        assert np.all(obj.dtypes == dtype)
        assert np.all(obj.isna())

    def test_from_timedelta_scalar_preserves_nanos(self, constructor):
        td = pd.Timedelta(1)

        obj = constructor(td, dtype="m8[ns]")
        assert get1(obj) == td

    def test_from_timestamp_scalar_preserves_nanos(self, constructor, fixed_now_ts):
        ts = fixed_now_ts + pd.Timedelta(1)

        obj = constructor(ts, dtype="M8[ns]")
        assert get1(obj) == ts

    def test_from_timedelta64_scalar_object(self, constructor):
        td = pd.Timedelta(1)
        td64 = td.to_timedelta64()

        obj = constructor(td64, dtype=object)
        assert isinstance(get1(obj), np.timedelta64)

    @pytest.mark.parametrize("cls", [np.datetime64, np.timedelta64])
    def test_from_scalar_datetimelike_mismatched(self, constructor, cls):
        scalar = cls("NaT", "ns")
        dtype = {np.datetime64: "m8[ns]", np.timedelta64: "M8[ns]"}[cls]

        if cls is np.datetime64:
            msg1 = "Invalid type for timedelta scalar: <class 'numpy.datetime64'>"
        else:
            msg1 = "<class 'numpy.timedelta64'> is not convertible to datetime"
        msg = "|".join(["Cannot cast", msg1])

        with pytest.raises(TypeError, match=msg):
            constructor(scalar, dtype=dtype)

        scalar = cls(4, "ns")
        with pytest.raises(TypeError, match=msg):
            constructor(scalar, dtype=dtype)

    @pytest.mark.parametrize("cls", [datetime, np.datetime64])
    def test_from_out_of_bounds_ns_datetime(
        self, constructor, cls, request, box, frame_or_series
    ):
        # scalar that won't fit in nanosecond dt64, but will fit in microsecond
        scalar = datetime(9999, 1, 1)
        exp_dtype = "M8[us]"  # pydatetime objects default to this reso

        if cls is np.datetime64:
            scalar = np.datetime64(scalar, "D")
            exp_dtype = "M8[s]"  # closest reso to input
        result = constructor(scalar)

        item = get1(result)
        dtype = tm.get_dtype(result)

        assert type(item) is pd.Timestamp
        assert item.asm8.dtype == exp_dtype
        assert dtype == exp_dtype

    def test_out_of_s_bounds_datetime64(self, constructor):
        scalar = np.datetime64(np.iinfo(np.int64).max, "D")
        result = constructor(scalar)
        item = get1(result)
        assert type(item) is np.datetime64
        dtype = tm.get_dtype(result)
        assert dtype == object

    @pytest.mark.parametrize("cls", [timedelta, np.timedelta64])
    def test_from_out_of_bounds_ns_timedelta(
        self, constructor, cls, box, frame_or_series
    ):
        scalar = datetime(9999, 1, 1) - datetime(1970, 1, 1)
        exp_dtype = "m8[us]"  # smallest reso that fits
        if cls is np.timedelta64:
            scalar = np.timedelta64(scalar, "D")
            exp_dtype = "m8[s]"  # closest reso to input
        result = constructor(scalar)

        item = get1(result)
        dtype = tm.get_dtype(result)

        assert type(item) is pd.Timedelta
        assert item.asm8.dtype == exp_dtype
        assert dtype == exp_dtype

    @pytest.mark.parametrize("cls", [np.datetime64, np.timedelta64])
    def test_out_of_s_bounds_timedelta64(self, constructor, cls):
        scalar = cls(np.iinfo(np.int64).max, "D")
        result = constructor(scalar)
        item = get1(result)
        assert type(item) is cls
        dtype = tm.get_dtype(result)
        assert dtype == object

    def test_tzaware_data_tznaive_dtype(self, constructor, box, frame_or_series):
        tz = "America/New_York"
        ts = pd.Timestamp("2019", tz=tz)

        if box is None or (frame_or_series is pd.DataFrame and box is dict):
            msg = "Cannot unbox tzaware Timestamp to tznaive dtype"
            err = TypeError
        else:
            msg = (
                "Cannot convert timezone-aware data to timezone-naive dtype. "
                r"Use pd.Series\(values\).dt.tz_localize\(None\) instead."
            )
            err = ValueError

        with pytest.raises(err, match=msg):
            constructor(ts, dtype="M8[ns]")


# TODO: better location for this test?
class TestAllowNonNano:
    # Until 2.0, we do not preserve non-nano dt64/td64 when passed as ndarray,
    #  but do preserve it when passed as DTA/TDA

    @pytest.fixture(params=[True, False])
    def as_td(self, request):
        return request.param

    @pytest.fixture
    def arr(self, as_td):
        values = np.arange(5).astype(np.int64).view("M8[s]")
        if as_td:
            values = values - values[0]
            return TimedeltaArray._simple_new(values, dtype=values.dtype)
        else:
            return DatetimeArray._simple_new(values, dtype=values.dtype)

    def test_index_allow_non_nano(self, arr):
        idx = pd.Index(arr)
        assert idx.dtype == arr.dtype

    def test_dti_tdi_allow_non_nano(self, arr, as_td):
        if as_td:
            idx = pd.TimedeltaIndex(arr)
        else:
            idx = pd.DatetimeIndex(arr)
        assert idx.dtype == arr.dtype

    def test_series_allow_non_nano(self, arr):
        ser = pd.Series(arr)
        assert ser.dtype == arr.dtype

    def test_frame_allow_non_nano(self, arr):
        df = pd.DataFrame(arr)
        assert df.dtypes[0] == arr.dtype

    def test_frame_from_dict_allow_non_nano(self, arr):
        df = pd.DataFrame({0: arr})
        assert df.dtypes[0] == arr.dtype


@pytest.mark.parametrize(
    "data, kwargs",
    [
        ({"a": [1, None], "b": [3, 4]}, {}),
        ({"a": pd.Series([1, None]), "b": pd.Series([3, 4], index=[1, 2])}, {}),
        ([{"a": 1, "b": 3}, {"b": 4}], {}),
        ([[1, 3], [None, 4]], {"columns": ["a", "b"]}),
        ([pd.Series({"a": 1, "b": 3}), pd.Series({"b": 4})], {}),
        (np.array([[1, 3], [None, 4]], dtype=object), {"columns": ["a", "b"]}),
        (np.array([[1.0, 2.0], [np.nan, 3.0]]), {"columns": ["a", "b"]}),
        (np.array([(1, 2.0)], dtype=[("a", "i8"), ("b", "f8")]), {}),
        ({"a": [1, 2]}, {"columns": ["a", "b"]}),
        ([], {"columns": ["a", "b"]}),
        (1, {"index": [0, 1], "columns": ["a", "b"]}),
    ],
)
def test_dtype_dict(data, kwargs):
    # GH#71142 a listed column matches dtype=<its dtype>, others are inferred,
    #  and keys that match no column are ignored
    result = pd.DataFrame(data, dtype={"a": "Int64", "zz": "int8"}, **kwargs)
    expected = pd.DataFrame(data, **kwargs)
    expected["a"] = pd.DataFrame(data, dtype="Int64", **kwargs)["a"]
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "data, kwargs",
    [
        ({"a": [2**53 + 1, None]}, {}),
        ([{"a": 2**53 + 1}, {"a": None}], {}),
        ([[2**53 + 1], [None]], {"columns": ["a"]}),
    ],
)
def test_dtype_dict_int_with_missing_not_rounded(data, kwargs):
    # GH#71142 cast from the raw values, not via float64 as astype after would
    result = pd.DataFrame(data, dtype={"a": "Int64"}, **kwargs)
    expected = pd.DataFrame({"a": pd.array([2**53 + 1, None], dtype="Int64")})
    tm.assert_frame_equal(result, expected)


def test_dtype_dict_list_of_ea_series():
    # GH#71142 a listed column casts as dtype=<its dtype> would, not via
    #  EA.astype, and an unlisted one keeps the common EA dtype
    rows = [
        pd.Series([1.5, 1.0], index=["a", "b"], dtype="Float64"),
        pd.Series([2.0, 3.0], index=["a", "b"], dtype="Float64"),
    ]
    with pytest.raises(ValueError, match="Trying to coerce float values to integers"):
        pd.DataFrame(rows, dtype={"a": "int64"})

    result = pd.DataFrame(rows, dtype={"a": "float32"})
    expected = pd.DataFrame(
        {
            "a": np.array([1.5, 2.0], dtype="float32"),
            "b": pd.array([1.0, 3.0], dtype="Float64"),
        }
    )
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "values, dtype, target",
    [
        ([[1, 2], [3, None]], "Int64", "float64"),
        ([[1, 2], [3, None]], "Int64", "complex128"),
        ([[1, 2], [3, None]], "Int64", "bool"),
        ([[1, 2], [3, None]], "Int64", "object"),
        ([[True, False], [True, None]], "boolean", "object"),
        ([[True, False], [True, None]], "boolean", "Int64"),
    ],
)
def test_dtype_dict_list_of_ea_series_with_na(values, dtype, target):
    # GH#71142 NA in a listed column converts as with dtype=<its dtype>
    rows = [pd.Series(row, index=["a", "b"], dtype=dtype) for row in values]
    result = pd.DataFrame(rows, dtype={"b": target})
    expected = pd.DataFrame(rows)
    expected["b"] = pd.DataFrame(rows, dtype=target)["b"]
    tm.assert_frame_equal(result, expected)


def test_dtype_dict_1d_ea_input():
    # GH#71142
    cat = pd.Categorical(["x", "y"])
    result = pd.DataFrame(cat, columns=["a"], dtype={"a": "object"})
    expected = pd.DataFrame(cat, columns=["a"], dtype="object")
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "data, kwargs",
    [
        ({"a": [1], "b": [2], "c": [3]}, {}),
        ([[1, 2, 3]], {"columns": ["a", "b", "c"]}),
        (np.array([[1, 2, 3]]), {"columns": ["a", "b", "c"]}),
        (pd.DataFrame({"a": [1], "b": [2], "c": [3]}), {}),
    ],
)
def test_dtype_dict_defaultdict(data, kwargs):
    # GH#71142 like read_csv, the default applies to columns not listed
    dtype = defaultdict(lambda: "float32", a="int8")
    result = pd.DataFrame(data, dtype=dtype, **kwargs)
    expected = pd.DataFrame(
        {
            "a": np.array([1], dtype="int8"),
            "b": np.array([2], dtype="float32"),
            "c": np.array([3], dtype="float32"),
        }
    )
    tm.assert_frame_equal(result, expected)
    assert list(dtype) == ["a"]


def test_dtype_dict_duplicate_columns():
    # GH#71142 a key applies to every column with that label
    result = pd.DataFrame([[1, 2, 3]], columns=["a", "a", "b"], dtype={"a": "int8"})
    assert list(result.dtypes) == [np.dtype("int8")] * 2 + [np.dtype("int64")]


def test_dtype_dict_missing_column_int():
    # GH#71142 a missing column listed as int is float, as with dtype="int64"
    result = pd.DataFrame({"a": [1, 2]}, columns=["a", "b"], dtype={"b": "int64"})
    expected = pd.DataFrame({"a": [1, 2], "b": [np.nan, np.nan]})
    tm.assert_frame_equal(result, expected)


def test_dtype_dict_object_ndarray_not_inferred():
    # GH#71142 a column listed as object keeps the values, as with dtype=object
    arr = np.array([[pd.Timestamp("2020"), 1]], dtype=object)
    result = pd.DataFrame(arr, columns=["a", "b"], dtype={"a": object})
    expected = pd.DataFrame(arr, columns=["a", "b"], dtype=object)
    tm.assert_frame_equal(result, expected)


def test_dtype_dict_columns_length_mismatch():
    # GH#71142 the same error as without a dict
    msg = r"len\(arrays\) must match len\(columns\)"
    with pytest.raises(ValueError, match=msg):
        pd.DataFrame(pd.array([1, 2]), columns=["a", "b"], dtype={"a": "Int64"})


def test_dtype_dict_invalid_dtype():
    # GH#71142 validated even when the key matches no column
    with pytest.raises(TypeError, match="data type 'foo' not understood"):
        pd.DataFrame({"a": [1]}, dtype={"b": "foo"})


@pytest.mark.parametrize("copy", [None, False])
def test_dtype_dict_frame_input(copy):
    # GH#71142 writing to the result does not modify the input
    df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
    result = pd.DataFrame(df, dtype={"a": "Int64"}, copy=copy)
    expected = pd.DataFrame({"a": pd.array([1, 2], dtype="Int64"), "b": [3, 4]})
    tm.assert_frame_equal(result, expected)

    result.iloc[0, 1] = 100
    tm.assert_frame_equal(df, pd.DataFrame({"a": [1, 2], "b": [3, 4]}))


@pytest.mark.parametrize("box", [pd.Series, pd.Index])
@pytest.mark.parametrize("dtype", ["Int64", "M8[ns]"])
def test_dtype_dict_series_index_input(box, dtype):
    # GH#71142 writing to the result does not modify the input
    obj = box([1, 2])
    result = pd.DataFrame(obj, dtype={0: dtype})
    tm.assert_frame_equal(result, pd.DataFrame(obj, dtype=dtype))

    result.iloc[0, 0] = result.iloc[1, 0]
    tm.assert_equal(obj, box([1, 2]))


@pytest.mark.parametrize(
    "values",
    [
        pd.date_range("2020", periods=3),
        pd.date_range("2020", periods=3, tz="UTC"),
        pd.timedelta_range("1D", periods=3),
        pd.period_range("2020", periods=3),
    ],
)
@pytest.mark.parametrize("dtype", ["int64", object, {0: "int64"}, {0: object}])
def test_unnamed_datetimelike_series_dtype(values, dtype):
    # GH#71692 matches a named Series
    ser = pd.Series(values)
    result = pd.DataFrame(ser, dtype=dtype)
    expected = pd.DataFrame(ser.rename(0), dtype=dtype)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("box", [np.array, pd.DataFrame])
def test_dtype_dict_interleaved_columns(box):
    # GH#71142 columns sharing a dtype need not be adjacent
    values = np.arange(8).reshape(2, 4)
    dtype = {0: "int8", 1: "Int64", 2: "int8"}
    result = pd.DataFrame(box(values), dtype=dtype)
    expected = pd.DataFrame(values).astype(dtype)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("copy", [True, False])
def test_constructor_numpy_bytes_ndarray_to_object(copy):
    # GH#51994 fixed-width bytes arrays become object columns
    arr = np.array([b"123", b"e23423"], dtype="S")
    result = pd.DataFrame(arr, copy=copy)
    tm.assert_frame_equal(result, pd.DataFrame(arr.astype(object)))
    assert result.dtypes.tolist() == [object]
    assert all(type(value) is bytes for value in result[0])

    result.iloc[0, 0] = b"zzz"
    assert arr[0] == b"123"

    arr2d = np.array([[b"a", b"b"], [b"c", b"d"]], dtype="S1")
    result = pd.DataFrame(arr2d, copy=copy)
    tm.assert_frame_equal(result, pd.DataFrame(arr2d.astype(object)))
    assert result.dtypes.tolist() == [object, object]
    assert all(type(value) is bytes for value in result.to_numpy().ravel())

    result.iloc[0, 0] = b"z"
    assert arr2d[0, 0] == b"a"


@pytest.mark.parametrize("copy", [True, False])
def test_constructor_numpy_bytes_dict_nocopy_to_object(copy):
    # GH#51994 fixed-width bytes arrays in a dict become object columns
    arr = np.array([b"123", b"e23423"], dtype="S")
    result = pd.DataFrame({"a": arr, "b": [1, 2]}, copy=copy)
    expected = pd.DataFrame({"a": arr.astype(object), "b": [1, 2]})
    tm.assert_frame_equal(result, expected)
    assert result.dtypes.tolist() == [object, np.dtype("int64")]

    result.loc[0, "a"] = b"zzz"
    assert arr[0] == b"123"

    result = pd.DataFrame(
        {"a": np.array([b"a"], dtype="S1")}, index=[0, 1, 2], copy=copy
    )
    expected = pd.DataFrame(
        {"a": np.array([b"a", b"a", b"a"], dtype=object)}, index=[0, 1, 2]
    )
    tm.assert_frame_equal(result, expected)
    assert result["a"].dtype == object
    assert all(type(value) is bytes for value in result["a"])


@pytest.mark.parametrize("copy", [True, False])
def test_constructor_numpy_bytes_ea_to_object(copy):
    # GH#51994 fixed-width bytes NumpyExtensionArray becomes object columns
    arr = np.array([b"123", b"e23423"], dtype="S")
    expected = arr.astype(object)

    result = pd.DataFrame(NumpyExtensionArray(arr), copy=copy)
    tm.assert_frame_equal(result, pd.DataFrame(expected))
    assert result.dtypes.tolist() == [object]
    assert all(type(value) is bytes for value in result[0])
    result.iloc[0, 0] = b"zzz"
    assert arr[0] == b"123"

    result = pd.DataFrame({"a": NumpyExtensionArray(arr)}, copy=copy)
    tm.assert_frame_equal(result, pd.DataFrame({"a": expected}))
    assert result.dtypes.tolist() == [object]
    assert all(type(value) is bytes for value in result["a"])
    result.loc[0, "a"] = b"zzz"
    assert arr[0] == b"123"


@pytest.mark.parametrize("copy", [True, False])
@pytest.mark.filterwarnings("ignore:.*chararray.*:DeprecationWarning")
def test_constructor_numpy_bytes_chararray_to_object(copy):
    # GH#51994 fixed-width bytes chararrays become object columns
    arr = np.array([b"123", b"e23423"], dtype="S")
    ca = arr.view(np.char.chararray)
    expected = arr.astype(object)

    result = pd.DataFrame(ca, copy=copy)
    tm.assert_frame_equal(result, pd.DataFrame(expected))
    assert result.dtypes.tolist() == [object]
    assert all(type(value) is bytes for value in result[0])

    result = pd.DataFrame({"a": ca}, copy=copy)
    tm.assert_frame_equal(result, pd.DataFrame({"a": expected}))
    assert result.dtypes.tolist() == [object]
    assert all(type(value) is bytes for value in result["a"])


def test_constructor_numpy_bytes_empty_and_masked():
    # GH#51994 empty and masked fixed-width bytes arrays become object columns
    result = pd.DataFrame(np.array([], dtype="S3"))
    assert result.shape == (0, 1)
    assert result.dtypes.to_dict() == {0: np.dtype(object)}

    result = pd.DataFrame(np.empty((0, 2), dtype="S3"))
    assert result.shape == (0, 2)
    assert result.dtypes.tolist() == [np.dtype(object), np.dtype(object)]

    result = pd.DataFrame(np.empty((2, 0), dtype="S3"))
    assert result.shape == (2, 0)
    assert len(result.columns) == 0

    masked = ma.masked_array(
        np.array([b"123", b"e23423"], dtype="S"), mask=[False, False]
    )
    result = pd.DataFrame(masked)
    assert result.shape == (2, 1)
    assert result.dtypes.tolist() == [object]
    tm.assert_frame_equal(
        result, pd.DataFrame(np.array([b"123", b"e23423"], dtype=object))
    )
    assert all(type(value) is bytes for value in result[0])


def test_constructor_numpy_bytes_explicit_dtype_preserved():
    # GH#51994 an explicit fixed-width bytes dtype is not converted
    arr = np.array([b"123", b"e23423"], dtype="S")
    arr2d = np.array([[b"a", b"b"], [b"c", b"d"]], dtype="S1")

    result = pd.DataFrame(arr, dtype="S6")
    assert result.dtypes.tolist() == [np.dtype("S6")]

    result = pd.DataFrame({"a": arr}, dtype="S6", copy=False)
    assert result.dtypes.tolist() == [np.dtype("S6")]

    result = pd.DataFrame(arr2d, dtype={0: "S6"})
    assert result.dtypes.tolist() == [np.dtype("S6"), np.dtype(object)]
    assert result[0].tolist() == [b"a", b"c"]
    assert result[1].tolist() == [b"b", b"d"]
    assert all(type(value) is bytes for value in result[1])


def test_constructor_numpy_bytes_series_preserved():
    # GH#51994 already-constructed Series keep their fixed-width bytes dtype
    arr = np.array([b"123", b"e23423"], dtype="S")

    result = pd.DataFrame(pd.Series(arr))
    assert result.dtypes.tolist() == [np.dtype("S6")]

    result = pd.DataFrame(pd.Series(arr, name="a"))
    assert result.dtypes.tolist() == [np.dtype("S6")]
