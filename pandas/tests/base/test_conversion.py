import warnings

import numpy as np
import pytest

from pandas.compat import HAS_PYARROW
from pandas.errors import Pandas4Warning
import pandas.util._test_decorators as td

from pandas.core.dtypes.dtypes import DatetimeTZDtype

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays import (
    DatetimeArray,
    IntervalArray,
    NumpyExtensionArray,
    PeriodArray,
    SparseArray,
    StringArray,
    TimedeltaArray,
)
from pandas.core.arrays.string_arrow import ArrowStringArray


class TestToIterable:
    # test that we convert an iterable to python types

    dtypes = [
        ("int8", int),
        ("int16", int),
        ("int32", int),
        ("int64", int),
        ("uint8", int),
        ("uint16", int),
        ("uint32", int),
        ("uint64", int),
        ("float16", float),
        ("float32", float),
        ("float64", float),
        ("datetime64[ns]", pd.Timestamp),
        ("datetime64[ns, America/New_York]", pd.Timestamp),
        ("timedelta64[ns]", pd.Timedelta),
    ]

    @pytest.mark.parametrize("dtype, rdtype", dtypes)
    @pytest.mark.parametrize(
        "method",
        [
            lambda x: x.tolist(),
            lambda x: x.to_list(),
            lambda x: list(x),
            lambda x: list(x.__iter__()),
        ],
        ids=["tolist", "to_list", "list", "iter"],
    )
    def test_iterable(self, index_or_series, method, dtype, rdtype):
        # gh-10904
        # gh-13258
        # coerce iteration to underlying python / pandas types
        typ = index_or_series
        if dtype == "float16" and issubclass(typ, pd.Index):
            with pytest.raises(NotImplementedError, match="float16 indexes are not "):
                typ([1], dtype=dtype)
            return
        s = typ([1], dtype=dtype)
        result = method(s)[0]
        assert isinstance(result, rdtype)

    @pytest.mark.parametrize(
        "dtype, rdtype, obj",
        [
            ("object", object, "a"),
            ("object", int, 1),
            ("category", object, "a"),
            ("category", int, 1),
        ],
    )
    @pytest.mark.parametrize(
        "method",
        [
            lambda x: x.tolist(),
            lambda x: x.to_list(),
            lambda x: list(x),
            lambda x: list(x.__iter__()),
        ],
        ids=["tolist", "to_list", "list", "iter"],
    )
    def test_iterable_object_and_category(
        self, index_or_series, method, dtype, rdtype, obj
    ):
        # gh-10904
        # gh-13258
        # coerce iteration to underlying python / pandas types
        typ = index_or_series
        s = typ([obj], dtype=dtype)
        result = method(s)[0]
        assert isinstance(result, rdtype)

    @pytest.mark.parametrize("dtype, rdtype", dtypes)
    def test_iterable_items(self, dtype, rdtype):
        # gh-13258
        # test if items yields the correct boxed scalars
        # this only applies to series
        s = pd.Series([1], dtype=dtype)
        _, result = next(iter(s.items()))
        assert isinstance(result, rdtype)

        _, result = next(iter(s.items()))
        assert isinstance(result, rdtype)

    @pytest.mark.parametrize(
        "dtype, rdtype", [*dtypes, ("object", int), ("category", int)]
    )
    def test_iterable_map(self, index_or_series, dtype, rdtype):
        # gh-13236
        # coerce iteration to underlying python / pandas types
        typ = index_or_series
        if dtype == "float16" and issubclass(typ, pd.Index):
            with pytest.raises(NotImplementedError, match="float16 indexes are not "):
                typ([1], dtype=dtype)
            return
        s = typ([1], dtype=dtype)
        result = s.map(type)[0]
        if not isinstance(rdtype, tuple):
            rdtype = (rdtype,)
        assert result in rdtype

    @pytest.mark.parametrize(
        "dtype, value, python_type, numpy_type",
        [
            ("Int64", 1, int, np.int64),
            ("UInt8", 1, int, np.uint8),
            ("Float64", 1.5, float, np.float64),
            ("Float32", 1.5, float, np.float32),
            ("boolean", True, bool, np.bool_),
            ("Sparse[int64]", 1, int, np.int64),
            ("Sparse[float64]", 1.5, float, np.float64),
            ("Sparse[bool]", True, bool, np.bool_),
        ],
    )
    @pytest.mark.parametrize(
        "method",
        [
            lambda x: list(x),
            lambda x: [x.item()],
            lambda x: [value for _, value in x.items()],
            lambda x: [row[0] for row in x.to_frame().itertuples(index=False)],
        ],
        ids=["iter", "item", "items", "itertuples"],
    )
    def test_iterable_ea(
        self, method, dtype, value, python_type, numpy_type, using_python_scalars
    ):
        # GH#64266
        ser = pd.Series([value], dtype=dtype)
        result = method(ser)[0]
        assert result == value
        expected_type = python_type if using_python_scalars else numpy_type
        assert type(result) is expected_type

    @pytest.mark.parametrize(
        "dtype, value, python_type, numpy_type",
        [
            ("Int64", 1, int, np.int64),
            ("Float64", 1.5, float, np.float64),
            ("boolean", True, bool, np.bool_),
            ("Sparse[int64]", 1, int, np.int64),
        ],
    )
    @pytest.mark.parametrize(
        "method",
        [
            lambda x: list(x),
            lambda x: [x.item()],
            lambda x: list(x.to_series(index=x).to_dict()),
            lambda x: [key for key, _ in pd.DataFrame(columns=x).items()],
            pytest.param(
                lambda x: [key for key, _ in pd.DataFrame(index=x).iterrows()],
                marks=pytest.mark.filterwarnings(
                    "ignore:DataFrame.iterrows:pandas.errors.Pandas4Warning"
                ),
            ),
            lambda x: [key for key, _ in pd.Series(0, index=x).groupby(level=0)],
        ],
        ids=["iter", "item", "to_dict", "frame_items", "iterrows", "groupby"],
    )
    def test_iterable_ea_index(
        self, method, dtype, value, python_type, numpy_type, using_python_scalars
    ):
        # GH#64266
        idx = pd.Index([value], dtype=dtype)
        result = method(idx)[0]
        assert result == value
        expected_type = python_type if using_python_scalars else numpy_type
        assert type(result) is expected_type

    @pytest.mark.parametrize(
        "dtype, data, python_type",
        [
            ("Sparse[int64]", [0, 1], int),
            ("Sparse[float64]", [0.0, 1.5], float),
            ("Sparse[bool]", [False, True], bool),
            ("longdouble", [1.5, 2.5], float),
            ("clongdouble", [1.5 + 1j, 2.5], complex),
        ],
    )
    @pytest.mark.parametrize(
        "method", [list, lambda x: x.tolist()], ids=["iter", "tolist"]
    )
    def test_iterable_python_scalars(
        self, index_or_series, method, dtype, data, python_type, using_python_scalars
    ):
        # GH#64266
        obj = index_or_series(data, dtype=dtype)
        result = method(obj)
        assert result == data
        if using_python_scalars:
            assert [type(x) for x in result] == [python_type] * len(data)

    @pytest.mark.parametrize(
        "values",
        [
            pd.to_datetime(["2020-01-01", None]),
            pd.to_timedelta(["1D", None]),
        ],
    )
    @pytest.mark.parametrize(
        "method", [list, lambda x: x.tolist()], ids=["iter", "tolist"]
    )
    def test_iterable_sparse_datetimelike_nat(
        self, index_or_series, method, values, using_python_scalars
    ):
        # GH#64266
        obj = index_or_series(pd.arrays.SparseArray(values))
        result = method(obj)
        assert result[0] == values[0]
        if using_python_scalars:
            assert result[1] is pd.NaT
        else:
            assert isinstance(result[1], (np.datetime64, np.timedelta64))

    @pytest.mark.parametrize(
        "method",
        [
            lambda x: x.tolist(),
            lambda x: x.to_list(),
            lambda x: list(x),
            lambda x: list(x.__iter__()),
        ],
        ids=["tolist", "to_list", "list", "iter"],
    )
    def test_categorical_datetimelike(self, method):
        i = pd.CategoricalIndex(
            [pd.Timestamp("1999-12-31"), pd.Timestamp("2000-12-31")]
        )

        result = method(i)[0]
        assert isinstance(result, pd.Timestamp)

    def test_iter_box_dt64(self, unit):
        vals = [pd.Timestamp("2011-01-01"), pd.Timestamp("2011-01-02")]
        ser = pd.Series(vals).dt.as_unit(unit)
        assert ser.dtype == f"datetime64[{unit}]"
        for res, exp in zip(ser, vals, strict=True):
            assert isinstance(res, pd.Timestamp)
            assert res.tz is None
            assert res == exp
            assert res.unit == unit

    def test_iter_box_dt64tz(self, unit):
        vals = [
            pd.Timestamp("2011-01-01", tz="America/New_York"),
            pd.Timestamp("2011-01-02", tz="America/New_York"),
        ]
        ser = pd.Series(vals).dt.as_unit(unit)

        assert ser.dtype == f"datetime64[{unit}, America/New_York]"
        for res, exp in zip(ser, vals, strict=True):
            assert isinstance(res, pd.Timestamp)
            assert res.tz == exp.tz
            assert res == exp
            assert res.unit == unit

    def test_iter_box_timedelta64(self, unit):
        # timedelta
        vals = [pd.Timedelta("1 days"), pd.Timedelta("2 days")]
        ser = pd.Series(vals).dt.as_unit(unit)
        assert ser.dtype == f"timedelta64[{unit}]"
        for res, exp in zip(ser, vals, strict=True):
            assert isinstance(res, pd.Timedelta)
            assert res == exp
            assert res.unit == unit

    def test_iter_box_period(self):
        # period
        vals = [pd.Period("2011-01-01", freq="M"), pd.Period("2011-01-02", freq="M")]
        s = pd.Series(vals)
        assert s.dtype == "Period[M]"
        for res, exp in zip(s, vals, strict=True):
            assert isinstance(res, pd.Period)
            assert res.freq == "ME"
            assert res == exp


@pytest.mark.parametrize(
    "arr, expected_type, dtype",
    [
        (np.array([0, 1], dtype=np.int64), np.ndarray, "int64"),
        (np.array(["a", "b"]), np.ndarray, "object"),
        (pd.Categorical(["a", "b"]), pd.Categorical, "category"),
        (
            pd.DatetimeIndex(["2017", "2018"], tz="America/Chicago"),
            DatetimeArray,
            "datetime64[ns, America/Chicago]",
        ),
        (
            pd.PeriodIndex(["2018", "2019"], freq="Y"),
            PeriodArray,
            pd.core.dtypes.dtypes.PeriodDtype("Y-DEC"),
        ),
        (pd.IntervalIndex.from_breaks([0, 1, 2]), IntervalArray, "interval"),
        (
            pd.DatetimeIndex(["2017", "2018"]),
            DatetimeArray,
            "datetime64[ns]",
        ),
        (
            pd.TimedeltaIndex([10**10]),
            TimedeltaArray,
            "m8[ns]",
        ),
    ],
)
def test_values_consistent(arr, expected_type, dtype, using_infer_string):
    if using_infer_string and dtype == "object":
        expected_type = ArrowStringArray if HAS_PYARROW else StringArray
    l_values = pd.Series(arr)._values
    r_values = pd.Index(arr)._values
    assert type(l_values) is expected_type
    assert type(l_values) is type(r_values)

    tm.assert_equal(l_values, r_values)


@pytest.mark.parametrize("arr", [np.array([1, 2, 3])])
def test_numpy_array(arr):
    ser = pd.Series(arr)
    result = ser.array
    expected = NumpyExtensionArray(arr)
    tm.assert_extension_array_equal(result, expected)


def test_numpy_array_all_dtypes(any_numpy_dtype):
    ser = pd.Series(dtype=any_numpy_dtype)
    result = ser.array
    if np.dtype(any_numpy_dtype).kind == "M":
        assert isinstance(result, DatetimeArray)
    elif np.dtype(any_numpy_dtype).kind == "m":
        assert isinstance(result, TimedeltaArray)
    else:
        assert isinstance(result, NumpyExtensionArray)


@pytest.mark.parametrize(
    "arr, attr",
    [
        (pd.Categorical(["a", "b"]), "_codes"),
        (PeriodArray._from_sequence(["2000", "2001"], dtype="period[D]"), "_ndarray"),
        (pd.array([0, pd.NA], dtype="Int64"), "_data"),
        (IntervalArray.from_breaks([0, 1]), "_left"),
        (SparseArray([0, 1]), "_sparse_values"),
        (
            DatetimeArray._from_sequence(np.array([1, 2], dtype="datetime64[ns]")),
            "_ndarray",
        ),
        # tz-aware Datetime
        (
            DatetimeArray._from_sequence(
                np.array(
                    ["2000-01-01T12:00:00", "2000-01-02T12:00:00"], dtype="M8[ns]"
                ),
                dtype=DatetimeTZDtype(tz="America/Chicago"),
            ),
            "_ndarray",
        ),
    ],
)
def test_array(arr, attr, index_or_series):
    box = index_or_series

    result = box(arr, copy=False).array

    if attr:
        arr = getattr(arr, attr)
        result = getattr(result, attr)

    assert np.shares_memory(result, arr)


def test_array_multiindex_raises():
    idx = pd.MultiIndex.from_product([["A"], ["a", "b"]])
    msg = "MultiIndex has no single backing array"
    with pytest.raises(ValueError, match=msg):
        idx.array


@pytest.mark.parametrize(
    "arr, expected, zero_copy",
    [
        (np.array([1, 2], dtype=np.int64), np.array([1, 2], dtype=np.int64), True),
        (pd.Categorical(["a", "b"]), np.array(["a", "b"], dtype=object), False),
        (
            pd.PeriodIndex(["2000", "2001"], freq="D").array,
            np.array([pd.Period("2000", freq="D"), pd.Period("2001", freq="D")]),
            False,
        ),
        (pd.array([0, pd.NA], dtype="Int64"), np.array([0, np.nan]), False),
        # GH#32989 no NAs -> numpy integer dtype, not object
        (pd.array([0, 1], dtype="Int64"), np.array([0, 1], dtype=np.int64), True),
        (
            IntervalArray.from_breaks([0, 1, 2]),
            np.array([pd.Interval(0, 1), pd.Interval(1, 2)], dtype=object),
            False,
        ),
        (SparseArray([0, 1]), np.array([0, 1], dtype=np.int64), False),
        # tz-naive datetime
        (
            DatetimeArray._from_sequence(np.array(["2000", "2001"], dtype="M8[ns]")),
            np.array(["2000", "2001"], dtype="M8[ns]"),
            True,
        ),
        # tz-aware stays tz`-aware
        (
            DatetimeArray._from_sequence(
                np.array(["2000-01-01T06:00:00", "2000-01-02T06:00:00"], dtype="M8[ns]")
            )
            .tz_localize("UTC")
            .tz_convert("America/Chicago"),
            np.array(
                [
                    pd.Timestamp("2000-01-01", tz="America/Chicago"),
                    pd.Timestamp("2000-01-02", tz="America/Chicago"),
                ]
            ),
            False,
        ),
        # Timedelta
        (
            TimedeltaArray._from_sequence(
                np.array([0, 3600000000000], dtype="i8").view("m8[ns]"),
                dtype=np.dtype("m8[ns]"),
            ),
            np.array([0, 3600000000000], dtype="m8[ns]"),
            True,
        ),
        # GH#26406 tz is preserved in Categorical[dt64tz]
        (
            pd.Categorical(
                pd.date_range("2016-01-01", periods=2, tz="America/Los_Angeles")
            ),
            np.array(
                [
                    pd.Timestamp("2016-01-01", tz="America/Los_Angeles"),
                    pd.Timestamp("2016-01-02", tz="America/Los_Angeles"),
                ]
            ),
            False,
        ),
    ],
)
def test_to_numpy(arr, expected, zero_copy, index_or_series_or_array, using_nan_is_na):
    if not using_nan_is_na and arr[-1] is pd.NA:
        expected = np.array([0, pd.NA], dtype=object)

    box = index_or_series_or_array

    with tm.assert_produces_warning(None):
        thing = box(arr)

    result = thing.to_numpy()
    tm.assert_numpy_array_equal(result, expected)

    result = np.asarray(thing)
    tm.assert_numpy_array_equal(result, expected)

    # Additionally, we check the `copy=` semantics for array/asarray
    # (these are implemented by us via `__array__`).
    result_cp1 = np.array(thing, copy=True)
    result_cp2 = np.array(thing, copy=True)
    # When called with `copy=True` NumPy/we should ensure a copy was made
    assert not np.may_share_memory(result_cp1, result_cp2)

    if not zero_copy:
        with pytest.raises(ValueError, match="Unable to avoid copy while creating"):
            # An error is always acceptable for `copy=False`
            np.array(thing, copy=False)

    else:
        result_nocopy1 = np.array(thing, copy=False)
        result_nocopy2 = np.array(thing, copy=False)
        # If copy=False was given, these must share the same data
        assert np.may_share_memory(result_nocopy1, result_nocopy2)


@pytest.mark.parametrize("as_series", [True, False])
@pytest.mark.parametrize(
    "arr", [np.array([1, 2, 3], dtype="int64"), np.array(["a", "b", "c"], dtype=object)]
)
def test_to_numpy_copy(arr, as_series, using_infer_string):
    obj = pd.Index(arr, copy=False)
    if as_series:
        obj = pd.Series(obj.values, copy=False)

    # no copy by default
    result = obj.to_numpy()
    if using_infer_string and arr.dtype == object and obj.dtype.storage == "pyarrow":
        assert np.shares_memory(arr, result) is False
    else:
        assert np.shares_memory(arr, result) is True

    result = obj.to_numpy(copy=False)
    if using_infer_string and arr.dtype == object and obj.dtype.storage == "pyarrow":
        assert np.shares_memory(arr, result) is False
    else:
        assert np.shares_memory(arr, result) is True

    # copy=True
    result = obj.to_numpy(copy=True)
    assert np.shares_memory(arr, result) is False


@pytest.mark.parametrize("as_series", [True, False])
def test_to_numpy_dtype(as_series):
    tz = "America/New_York"
    obj = pd.DatetimeIndex(["2000", "2001"], tz=tz)
    if as_series:
        obj = pd.Series(obj)

    # preserve tz by default
    result = obj.to_numpy()
    expected = np.array(
        [pd.Timestamp("2000", tz=tz), pd.Timestamp("2001", tz=tz)], dtype=object
    )
    tm.assert_numpy_array_equal(result, expected)

    result = obj.to_numpy(dtype="object")
    tm.assert_numpy_array_equal(result, expected)

    result = obj.to_numpy(dtype="M8[ns]")
    expected = np.array(["2000-01-01T05", "2001-01-01T05"], dtype="M8[ns]")
    tm.assert_numpy_array_equal(result, expected)


@pytest.mark.parametrize(
    "values, dtype, na_value, expected",
    [
        ([1, 2, None], "float64", 0, [1.0, 2.0, 0.0]),
        (
            [
                pd.Timestamp("2000").as_unit("s"),
                pd.Timestamp("2000").as_unit("s"),
                pd.NaT,
            ],
            None,
            pd.Timestamp("2000").as_unit("s"),
            [np.datetime64("2000-01-01T00:00:00", "s")] * 3,
        ),
    ],
)
def test_to_numpy_na_value_numpy_dtype(
    index_or_series, values, dtype, na_value, expected
):
    obj = index_or_series(values)
    result = obj.to_numpy(dtype=dtype, na_value=na_value)
    expected = np.array(expected)
    tm.assert_numpy_array_equal(result, expected)


@pytest.mark.parametrize(
    "data, multiindex, dtype, na_value, expected",
    [
        (
            [1, 2, None, 4],
            [(0, "a"), (0, "b"), (1, "b"), (1, "c")],
            float,
            None,
            [1.0, 2.0, np.nan, 4.0],
        ),
        (
            [1, 2, None, 4],
            [(0, "a"), (0, "b"), (1, "b"), (1, "c")],
            float,
            np.nan,
            [1.0, 2.0, np.nan, 4.0],
        ),
        (
            [1.0, 2.0, np.nan, 4.0],
            [("a", 0), ("a", 1), ("a", 2), ("b", 0)],
            int,
            0,
            [1, 2, 0, 4],
        ),
        (
            [
                pd.Timestamp("2000").as_unit("s"),
                pd.Timestamp("2000").as_unit("s"),
                pd.NaT,
            ],
            [
                (0, pd.Timestamp("2021").as_unit("s")),
                (0, pd.Timestamp("2022").as_unit("s")),
                (1, pd.Timestamp("2000").as_unit("s")),
            ],
            None,
            pd.Timestamp("2000").as_unit("s"),
            [np.datetime64("2000-01-01T00:00:00", "s")] * 3,
        ),
    ],
)
def test_to_numpy_multiindex_series_na_value(
    data, multiindex, dtype, na_value, expected
):
    index = pd.MultiIndex.from_tuples(multiindex)
    series = pd.Series(data, index=index)
    result = series.to_numpy(dtype=dtype, na_value=na_value)
    expected = np.array(expected)
    tm.assert_numpy_array_equal(result, expected)


def test_to_numpy_kwargs_raises():
    # numpy
    s = pd.Series([1, 2, 3])
    msg = r"to_numpy\(\) got an unexpected keyword argument 'foo'"
    with pytest.raises(TypeError, match=msg):
        s.to_numpy(foo=True)

    # extension
    s = pd.Series([1, 2, 3], dtype="Int64")
    with pytest.raises(TypeError, match=msg):
        s.to_numpy(foo=True)


@pytest.mark.parametrize(
    "data",
    [
        {"a": [1, 2, 3], "b": [1, 2, None]},
        {"a": np.array([1, 2, 3]), "b": np.array([1, 2, np.nan])},
        {"a": pd.array([1, 2, 3]), "b": pd.array([1, 2, None])},
    ],
)
@pytest.mark.parametrize("dtype, na_value", [(float, np.nan), (object, None)])
def test_to_numpy_dataframe_na_value(data, dtype, na_value):
    # https://github.com/pandas-dev/pandas/issues/33820
    df = pd.DataFrame(data)
    result = df.to_numpy(dtype=dtype, na_value=na_value)
    expected = np.array([[1, 1], [2, 2], [3, na_value]], dtype=dtype)
    tm.assert_numpy_array_equal(result, expected)


@pytest.mark.parametrize(
    "data, expected_data",
    [
        (
            {"a": pd.array([1, 2, None])},
            [[1.0], [2.0], [np.nan]],
        ),
        (
            {"a": [1, 2, 3], "b": [1, 2, 3]},
            [[1, 1], [2, 2], [3, 3]],
        ),
    ],
)
def test_to_numpy_dataframe_single_block(data, expected_data):
    # https://github.com/pandas-dev/pandas/issues/33820
    df = pd.DataFrame(data)
    result = df.to_numpy(dtype=float, na_value=np.nan)
    expected = np.array(expected_data, dtype=float)
    tm.assert_numpy_array_equal(result, expected)


def test_to_numpy_dataframe_single_block_no_mutate():
    # https://github.com/pandas-dev/pandas/issues/33820
    result = pd.DataFrame(np.array([1.0, 2.0, np.nan]))
    expected = pd.DataFrame(np.array([1.0, 2.0, np.nan]))
    result.to_numpy(na_value=0.0)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "values, kind",
    [
        (pd.to_datetime(["2000-01-01 00:00:00.123456789", None]), "datetime64"),
        (
            pd.to_datetime(["2000-01-01 00:00:00.123456789", None]).tz_localize(
                "America/New_York"
            ),
            "datetime64",
        ),
        (pd.to_timedelta(["1 days 00:00:00.123456789", None]), "timedelta64"),
    ],
)
@pytest.mark.parametrize("box", [pd.Series, pd.Index, pd.DataFrame, pd.array])
def test_to_numpy_unitless_dtype_datetimelike(box, values, kind, unit):
    # GH#59772 tz-aware data raised with NaT and truncated to microseconds otherwise
    obj = box(values.as_unit(unit))
    expected = obj.to_numpy(f"{kind}[{unit}]")

    msg = f"Passing a unit-less dtype '{kind}' to to_numpy is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = obj.to_numpy(kind)
    tm.assert_numpy_array_equal(result, expected)


@pytest.mark.parametrize("dtype", ["datetime64", np.datetime64, "m8"])
@pytest.mark.parametrize(
    "values_dtype",
    [
        "int64",
        "Int64",
        pytest.param("int64[pyarrow]", marks=td.skip_if_no("pyarrow")),
        pytest.param("timestamp[ns][pyarrow]", marks=td.skip_if_no("pyarrow")),
        "datetime64[ns]",
        "timedelta64[ns]",
        "category",
    ],
)
@pytest.mark.parametrize("box", [pd.Series, pd.Index, pd.DataFrame, pd.array])
def test_to_numpy_unitless_dtype_deprecated(values_dtype, box, dtype):
    # GH#59772 warns exactly once on each to_numpy path
    ser = pd.Series([1, 2], dtype=values_dtype)
    obj = box(ser)
    msg = "Passing a unit-less dtype '(datetime|timedelta)64' to to_numpy"
    if ser.dtype.kind in "mM" and ser.dtype.kind != np.dtype(dtype).kind:
        # cross-kind casts raise without warning, GH#44484
        with warnings.catch_warnings():
            warnings.simplefilter("error", Pandas4Warning)
            with pytest.raises(TypeError, match="Cannot cast"):
                obj.to_numpy(dtype)
        return
    with tm.assert_produces_warning(Pandas4Warning, match=msg) as w:
        obj.to_numpy(dtype)
    assert len(w) == 1


def test_to_numpy_unitless_dtype_deprecated_multiple_blocks():
    # GH#59772 warns once, not once per extension block
    df = pd.DataFrame({"a": [1, 2], "b": [3, 4]}, dtype="Int64")
    msg = "Passing a unit-less dtype 'datetime64' to to_numpy"
    with tm.assert_produces_warning(Pandas4Warning, match=msg) as w:
        df.to_numpy("datetime64")
    assert len(w) == 1


def test_masked_astype_unitless_dtype_no_warning():
    # GH#59772 the deprecation covers to_numpy, not astype
    arr = pd.array([1, 2], dtype="Int64")
    with tm.assert_produces_warning(None):
        result = arr.astype("timedelta64")
    assert result.dtype == np.dtype("m8")
    tm.assert_numpy_array_equal(result.view("i8"), np.array([1, 2], dtype=np.int64))


class TestAsArray:
    @pytest.mark.parametrize("tz", [None, "America/Chicago"])
    def test_asarray_object_dt64(self, tz):
        ser = pd.Series(pd.date_range("2000", periods=2, tz=tz))

        with tm.assert_produces_warning(None):
            # Future behavior (for tzaware case) with no warning
            result = np.asarray(ser, dtype=object)

        expected = np.array(
            [pd.Timestamp("2000-01-01", tz=tz), pd.Timestamp("2000-01-02", tz=tz)]
        )
        tm.assert_numpy_array_equal(result, expected)

    def test_asarray_tz_naive(self):
        # This shouldn't produce a warning.
        ser = pd.Series(pd.date_range("2000", periods=2, unit="ns"))
        expected = np.array(["2000-01-01", "2000-01-02"], dtype="M8[ns]")
        result = np.asarray(ser)

        tm.assert_numpy_array_equal(result, expected)

    def test_asarray_tz_aware(self):
        tz = "America/Chicago"
        ser = pd.Series(pd.date_range("2000", periods=2, tz=tz))
        expected = np.array(["2000-01-01T06", "2000-01-02T06"], dtype="M8[ns]")
        result = np.asarray(ser, dtype="datetime64[ns]")

        tm.assert_numpy_array_equal(result, expected)

        # Old behavior with no warning
        result = np.asarray(ser, dtype="M8[ns]")

        tm.assert_numpy_array_equal(result, expected)


def test_to_numpy_non_keyword_deprecated(index_or_series):
    obj = index_or_series([1, 2])
    msg = (
        rf"all arguments of {index_or_series.__name__}\.to_numpy except for the "
        "argument 'dtype' will be keyword-only"
    )
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = obj.to_numpy("float64", True)
    tm.assert_numpy_array_equal(result, np.array([1.0, 2.0]))
