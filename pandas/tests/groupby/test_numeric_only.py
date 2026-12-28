import re

import numpy as np
import pytest

from pandas._libs import lib
from pandas.errors import (
    DataError,
    Pandas4Warning,
)

import pandas as pd
import pandas._testing as tm
from pandas.tests.groupby import get_groupby_method_args


class TestNumericOnly:
    # make sure that we are passing thru kwargs to our agg functions

    @pytest.fixture
    def df(self):
        # GH3668
        # GH5724
        df = pd.DataFrame(
            {
                "group": [1, 1, 2],
                "int": [1, 2, 3],
                "float": [4.0, 5.0, 6.0],
                "string": pd.Series(["a", "b", "c"], dtype="str"),
                "object": pd.Series(["a", "b", "c"], dtype=object),
                "category_string": pd.Series(list("abc")).astype("category"),
                "category_int": [7, 8, 9],
                "datetime": pd.date_range("20130101", periods=3),
                "datetimetz": pd.date_range("20130101", periods=3, tz="US/Eastern"),
                "timedelta": pd.timedelta_range("1 s", periods=3, freq="s"),
            },
            columns=[
                "group",
                "int",
                "float",
                "string",
                "object",
                "category_string",
                "category_int",
                "datetime",
                "datetimetz",
                "timedelta",
            ],
        )
        return df

    @pytest.mark.parametrize("method", ["mean", "median"])
    def test_averages(self, df, method):
        # mean / median
        expected_columns_numeric = pd.Index(["int", "float", "category_int"])

        gb = df.groupby("group")
        expected = pd.DataFrame(
            {
                "category_int": [7.5, 9],
                "float": [4.5, 6.0],
                "timedelta": [pd.Timedelta("1.5s"), pd.Timedelta("3s")],
                "int": [1.5, 3],
                "datetime": [
                    pd.Timestamp("2013-01-01 12:00:00"),
                    pd.Timestamp("2013-01-03 00:00:00"),
                ],
                "datetimetz": [
                    pd.Timestamp("2013-01-01 12:00:00", tz="US/Eastern"),
                    pd.Timestamp("2013-01-03 00:00:00", tz="US/Eastern"),
                ],
            },
            index=pd.Index([1, 2], name="group"),
            columns=[
                "int",
                "float",
                "category_int",
            ],
        )

        result = getattr(gb, method)(numeric_only=True)
        tm.assert_frame_equal(result.reindex_like(expected), expected)

        expected_columns = expected.columns

        self._check(df, method, expected_columns, expected_columns_numeric)

    @pytest.mark.parametrize("method", ["min", "max"])
    def test_extrema(self, df, method):
        # TODO: min, max *should* handle
        # categorical (ordered) dtype

        expected_columns = pd.Index(
            [
                "int",
                "float",
                "string",
                "category_int",
                "datetime",
                "datetimetz",
                "timedelta",
            ]
        )
        expected_columns_numeric = expected_columns

        self._check(df, method, expected_columns, expected_columns_numeric)

    @pytest.mark.parametrize("method", ["first", "last"])
    def test_first_last(self, df, method):
        expected_columns = pd.Index(
            [
                "int",
                "float",
                "string",
                "object",
                "category_string",
                "category_int",
                "datetime",
                "datetimetz",
                "timedelta",
            ]
        )
        expected_columns_numeric = expected_columns

        self._check(df, method, expected_columns, expected_columns_numeric)

    @pytest.mark.parametrize("method", ["sum", "cumsum"])
    def test_sum_cumsum(self, df, method):
        expected_columns_numeric = pd.Index(["int", "float", "category_int"])
        expected_columns = pd.Index(
            ["int", "float", "string", "category_int", "timedelta"]
        )

        self._check(df, method, expected_columns, expected_columns_numeric)

    @pytest.mark.parametrize("method", ["prod", "cumprod"])
    def test_prod_cumprod(self, df, method):
        expected_columns = pd.Index(["int", "float", "category_int"])
        expected_columns_numeric = expected_columns

        self._check(df, method, expected_columns, expected_columns_numeric)

    @pytest.mark.parametrize("method", ["cummin", "cummax"])
    def test_cummin_cummax(self, df, method):
        # like min, max
        expected_columns = pd.Index(
            ["int", "float", "category_int", "datetime", "datetimetz", "timedelta"]
        )

        # GH#15561: numeric_only=False set by default like min/max
        expected_columns_numeric = expected_columns

        self._check(df, method, expected_columns, expected_columns_numeric)

    def _check(self, df, method, expected_columns, expected_columns_numeric):
        gb = df.groupby("group")

        if method in ("min", "max", "cummin", "cummax", "cumsum", "cumprod"):
            # The methods default to numeric_only=False and raise TypeError
            msg = "|".join(
                [
                    "Categorical is not ordered",
                    f"Cannot perform {method} with non-ordered Categorical",
                    f"category type does not support {method} operations",
                    re.escape(f"agg function failed [how->{method},dtype->object]"),
                    # cumprod
                    f"{method} is not supported for (str|object) dtype",
                    f"dtype 'str' does not support operation '{method}'",
                ]
            )
            with pytest.raises(TypeError, match=msg):
                getattr(gb, method)()
        elif method in ("sum", "mean", "median", "prod"):
            msg = "|".join(
                [
                    "category type does not support sum operations",
                    re.escape(f"agg function failed [how->{method},dtype->object]"),
                    re.escape(f"agg function failed [how->{method},dtype->string]"),
                    f"dtype 'str' does not support operation '{method}'",
                ]
            )
            with pytest.raises(TypeError, match=msg):
                getattr(gb, method)()
        else:
            result = getattr(gb, method)()
            tm.assert_index_equal(result.columns, expected_columns_numeric)

        if method not in ("first", "last"):
            msg = "|".join(
                [
                    "Categorical is not ordered",
                    "category type does not support",
                    f"{method} is not supported for (str|object) dtype",
                    f"Cannot perform {method} with non-ordered Categorical",
                    re.escape(f"agg function failed [how->{method},dtype->object]"),
                    re.escape(f"agg function failed [how->{method},dtype->string]"),
                    f"dtype 'str' does not support operation '{method}'",
                ]
            )
            with pytest.raises(TypeError, match=msg):
                getattr(gb, method)(numeric_only=False)
        else:
            result = getattr(gb, method)(numeric_only=False)
            tm.assert_index_equal(result.columns, expected_columns)


@pytest.mark.parametrize(
    "kernel, has_arg",
    [
        ("all", False),
        ("any", False),
        ("bfill", False),
        ("corr", True),
        ("corrwith", True),
        ("cov", True),
        ("cummax", True),
        ("cummin", True),
        ("cumprod", True),
        ("cumsum", True),
        ("diff", True),
        ("ffill", False),
        ("first", True),
        ("idxmax", True),
        ("idxmin", True),
        ("last", True),
        ("max", True),
        ("mean", True),
        ("median", True),
        ("min", True),
        ("nth", False),
        ("nunique", False),
        ("pct_change", True),
        ("prod", True),
        ("quantile", True),
        ("rank", True),
        ("sem", True),
        ("skew", True),
        ("kurt", True),
        ("std", True),
        ("sum", True),
        ("var", True),
    ],
)
@pytest.mark.parametrize("numeric_only", [True, False, lib.no_default])
@pytest.mark.parametrize("keys", [["a1"], ["a1", "a2"]])
def test_numeric_only(kernel, has_arg, numeric_only, keys):
    # GH#46072
    # drops_nuisance: Whether the op drops nuisance columns even when numeric_only=False
    # has_arg: Whether the op has a numeric_only arg
    df = pd.DataFrame({"a1": [1, 1], "a2": [2, 2], "a3": [5, 6], "b": 2 * [object]})

    args = get_groupby_method_args(kernel, df)
    kwargs = {} if numeric_only is lib.no_default else {"numeric_only": numeric_only}

    gb = df.groupby(keys)
    method = getattr(gb, kernel)
    if has_arg and numeric_only is True:
        # Cases where b does not appear in the result
        if kernel == "corrwith":
            warn = Pandas4Warning
            msg = "DataFrameGroupBy.corrwith is deprecated"
        else:
            warn = None
            msg = ""
        with tm.assert_produces_warning(warn, match=msg):
            result = method(*args, **kwargs)
        assert "b" not in result.columns
    elif (
        # kernels that work on any dtype and have numeric_only arg
        kernel in ("first", "last")
        or (
            # kernels that work on any dtype and don't have numeric_only arg
            kernel in ("any", "all", "bfill", "ffill", "nth", "nunique")
            and numeric_only is lib.no_default
        )
    ):
        result = method(*args, **kwargs)
        assert "b" in result.columns
    elif has_arg:
        assert numeric_only is not True
        # kernels that are successful on any dtype were above; this will fail

        msg = "|".join(
            [
                "not allowed for this dtype",
                "cannot be performed against 'object' dtypes",
                "must be a string or a real number",
                "unsupported operand type",
                f"{kernel} is not supported for object dtype",
                re.escape(f"agg function failed [how->{kernel},dtype->object]"),
            ]
        )
        if kernel == "quantile":
            msg = "dtype 'object' does not support operation 'quantile'"
        elif kernel == "idxmin":
            msg = "'<' not supported between instances of 'type' and 'type'"
        elif kernel == "idxmax":
            msg = "'>' not supported between instances of 'type' and 'type'"
        elif kernel == "rank":
            msg = "'<' not supported between instances of 'type' and 'type'"
        with pytest.raises(TypeError, match=msg):
            if kernel == "corrwith":
                warn = Pandas4Warning
                msg = "DataFrameGroupBy.corrwith is deprecated"
            else:
                warn = None
                msg = ""
            with tm.assert_produces_warning(warn, match=msg):
                method(*args, **kwargs)
    elif not has_arg and numeric_only is not lib.no_default:
        with pytest.raises(
            TypeError, match="got an unexpected keyword argument 'numeric_only'"
        ):
            method(*args, **kwargs)


@pytest.mark.parametrize("dtype", [bool, int, float, object])
def test_deprecate_numeric_only_series(dtype, groupby_func, request):
    # GH#46560
    grouper = [0, 0, 1]

    ser = pd.Series([1, 0, 0], dtype=dtype)
    gb = ser.groupby(grouper)

    if groupby_func == "corrwith":
        # corrwith is not implemented on SeriesGroupBy
        assert not hasattr(gb, groupby_func)
        return

    method = getattr(gb, groupby_func)

    expected_ser = pd.Series([1, 0, 0])
    expected_gb = expected_ser.groupby(grouper)
    expected_method = getattr(expected_gb, groupby_func)

    args = get_groupby_method_args(groupby_func, ser)

    fails_on_numeric_object = (
        "corr",
        "cov",
        "quantile",
    )
    # ops that give an object result on object input
    obj_result = (
        "cummax",
        "cummin",
        "cumprod",
        "cumsum",
        "first",
        "last",
        "nth",
        "bfill",
        "ffill",
        "shift",
        "sum",
        "diff",
        "pct_change",
        "var",
        "mean",
        "median",
        "min",
        "max",
        "prod",
        "skew",
        "kurt",
    )

    # Test default behavior; kernels that fail may be enabled in the future but kernels
    # that succeed should not be allowed to fail (without deprecation, at least)
    if groupby_func in fails_on_numeric_object and dtype is object:
        if groupby_func == "quantile":
            msg = "dtype 'object' does not support operation 'quantile'"
        else:
            msg = "is not supported for object dtype"
        with pytest.raises(TypeError, match=msg):
            method(*args)
    elif dtype is object:
        result = method(*args)
        expected = expected_method(*args)
        if groupby_func in obj_result:
            expected = expected.astype(object)
        tm.assert_series_equal(result, expected)

    has_numeric_only = (
        "first",
        "last",
        "max",
        "mean",
        "median",
        "min",
        "prod",
        "quantile",
        "rank",
        "sem",
        "skew",
        "kurt",
        "std",
        "sum",
        "var",
        "cummax",
        "cummin",
        "cumprod",
        "cumsum",
        "diff",
        "pct_change",
    )
    if groupby_func not in has_numeric_only:
        msg = "got an unexpected keyword argument 'numeric_only'"
        with pytest.raises(TypeError, match=msg):
            method(*args, numeric_only=True)
    elif dtype is object:
        msg = "|".join(
            [
                "SeriesGroupBy.sem called with numeric_only=True and dtype object",
                r"Cannot use numeric_only=True with SeriesGroupBy\..* and non-numeric",
            ]
        )
        with pytest.raises(TypeError, match=msg):
            method(*args, numeric_only=True)
    elif dtype == bool and groupby_func == "quantile":
        msg = "Cannot use quantile with bool dtype"
        with pytest.raises(TypeError, match=msg):
            # GH#51424
            method(*args, numeric_only=False)
    else:
        result = method(*args, numeric_only=True)
        expected = method(*args, numeric_only=False)
        tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("as_index", [True, False])
def test_ohlc_numeric_only(as_index):
    # GH#56946
    df = pd.DataFrame(
        {
            "key": [1, 1, 2, 2],
            "str": list("abcd"),
            "num": [1.0, 3.0, 2.0, 5.0],
            "dt": pd.date_range("2020", periods=4),
            "flag": [True, False, True, False],
        }
    )
    gb = df.groupby("key", as_index=as_index)

    with pytest.raises(DataError, match="No numeric types to aggregate"):
        gb.ohlc()

    result = gb.ohlc(numeric_only=True)
    expected = gb[["num", "flag"]].ohlc()
    tm.assert_frame_equal(result, expected)


def test_ohlc_numeric_only_series_raises():
    # GH#56946
    ser = pd.Series(list("abcd"))
    gb = ser.groupby([1, 1, 2, 2])
    msg = "Cannot use numeric_only=True with SeriesGroupBy.ohlc and non-numeric dtypes"
    with pytest.raises(TypeError, match=msg):
        gb.ohlc(numeric_only=True)


@pytest.mark.parametrize(
    "kernel, kwargs",
    [("diff", {}), ("pct_change", {}), ("pct_change", {"freq": "D"})],
)
def test_diff_pct_change_numeric_only(kernel, kwargs):
    # GH#56946
    df = pd.DataFrame(
        {
            "str": list("abcd"),
            "num": [1.0, 3.0, 2.0, 5.0],
            "dt": pd.date_range("2020", periods=4),
            "small": np.array([1, 2, 4, 8], dtype="int8"),
        },
        index=pd.date_range("2021", periods=4),
    )
    # a label shared by a numeric and a non-numeric column
    df.columns = ["x", "x", "dt", "small"]
    key = [1, 1, 2, 2]
    gb = df.groupby(key)

    msg = "|".join(["unsupported operand type", "not supported for dtype"])
    with pytest.raises(TypeError, match=msg):
        getattr(gb, kernel)(**kwargs)

    result = getattr(gb, kernel)(numeric_only=True, **kwargs)
    expected = getattr(df.iloc[:, [1, 3]].groupby(key), kernel)(**kwargs)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("kernel", ["diff", "pct_change"])
@pytest.mark.parametrize("selection", ["num", ["num", "str"]])
def test_diff_pct_change_numeric_only_preserves_attrs(kernel, selection):
    # GH#56946
    df = pd.DataFrame({"num": [1.0, 3.0, 2.0, 5.0], "str": list("abcd")})
    obj = df[selection]
    obj.attrs = {"a": 1}
    result = getattr(obj.groupby([1, 1, 2, 2]), kernel)(numeric_only=True)
    assert result.attrs == {"a": 1}
