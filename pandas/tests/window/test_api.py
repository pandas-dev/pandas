import numpy as np
import pytest

from pandas.errors import (
    DataError,
    Pandas4Warning,
    SpecificationError,
)

import pandas as pd
import pandas._testing as tm


def test_getitem(step):
    frame = pd.DataFrame(np.random.default_rng(2).standard_normal((5, 5)))
    r = frame.rolling(window=5, step=step)
    tm.assert_index_equal(r._selected_obj.columns, frame[::step].columns)

    r = frame.rolling(window=5, step=step)[1]
    assert r._selected_obj.name == frame[::step].columns[1]

    # tuple keys are deprecated but should preserve the current behavior
    with tm.assert_produces_warning(
        Pandas4Warning,
        match="Passing a tuple to __getitem__ is deprecated",
    ):
        r = frame.rolling(window=5, step=step)[1, 3]

    tm.assert_index_equal(
        r._selected_obj.columns,
        frame[::step].columns[[1, 3]],
    )

    r = frame.rolling(window=5, step=step)[[1, 3]]
    tm.assert_index_equal(r._selected_obj.columns, frame[::step].columns[[1, 3]])


@pytest.mark.parametrize(
    "method, kwargs",
    [("rolling", {"window": 2}), ("expanding", {}), ("ewm", {"com": 1})],
)
def test_getitem_multiindex_tuple_key(method, kwargs):
    # GH#13914
    df = pd.DataFrame(
        [[1, 4], [2, 5], [3, 6]],
        columns=pd.MultiIndex.from_tuples([("A", 1), ("A", 2)]),
    )
    with tm.assert_produces_warning(None):
        result = getattr(df, method)(**kwargs)[("A", 1)].mean()
    expected = getattr(df[("A", 1)], method)(**kwargs).mean()
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "method, kwargs",
    [("rolling", {"window": 2}), ("expanding", {}), ("ewm", {"com": 1})],
)
def test_groupby_getitem_multiindex_tuple_key(method, kwargs):
    # GH#13914
    mi = pd.MultiIndex.from_tuples([("A", 1), ("A", 2), ("k", "")])
    df = pd.DataFrame([[1, 4, 1], [2, 5, 1], [3, 6, 2]], columns=mi)
    gb = df.groupby(("k", ""))
    with tm.assert_produces_warning(None):
        result = getattr(gb, method)(**kwargs)[("A", 1)].mean()
    expected = getattr(gb[[("A", 1)]], method)(**kwargs).mean()[("A", 1)]
    tm.assert_series_equal(result, expected)


def test_select_bad_cols():
    df = pd.DataFrame([[1, 2]], columns=["A", "B"])
    g = df.rolling(window=5)
    with pytest.raises(KeyError, match="Columns not found: 'C'"):
        g[["C"]]
    with pytest.raises(KeyError, match="^[^A]+$"):
        # A should not be referenced as a bad column...
        # will have to rethink regex if you change message!
        g[["A", "C"]]


def test_attribute_access():
    df = pd.DataFrame([[1, 2]], columns=["A", "B"])
    r = df.rolling(window=5)
    tm.assert_series_equal(r.A.sum(), r["A"].sum())
    msg = "'Rolling' object has no attribute 'F'"
    with pytest.raises(AttributeError, match=msg):
        r.F


def tests_skip_nuisance(step):
    df = pd.DataFrame({"A": range(5), "B": range(5, 10), "C": "foo"})
    r = df.rolling(window=3, step=step)
    result = r[["A", "B"]].sum()
    expected = pd.DataFrame(
        {"A": [np.nan, np.nan, 3, 6, 9], "B": [np.nan, np.nan, 18, 21, 24]},
        columns=list("AB"),
    )[::step]
    tm.assert_frame_equal(result, expected)


def test_sum_object_str_raises(step):
    df = pd.DataFrame({"A": range(5), "B": range(5, 10), "C": "foo"})
    r = df.rolling(window=3, step=step)
    with pytest.raises(
        DataError, match="Cannot aggregate non-numeric type: (object|str)"
    ):
        # GH#42738, enforced in 2.0
        r.sum()


def test_agg(step):
    df = pd.DataFrame({"A": range(5), "B": range(0, 10, 2)})

    r = df.rolling(window=3, step=step)
    a_mean = r["A"].mean()
    a_std = r["A"].std()
    a_sum = r["A"].sum()
    b_mean = r["B"].mean()
    b_std = r["B"].std()

    result = r.aggregate([np.mean, lambda x: np.std(x, ddof=1)])
    expected = pd.concat([a_mean, a_std, b_mean, b_std], axis=1)
    expected.columns = pd.MultiIndex.from_product([["A", "B"], ["mean", "<lambda>"]])
    tm.assert_frame_equal(result, expected)

    result = r.aggregate({"A": np.mean, "B": lambda x: np.std(x, ddof=1)})

    expected = pd.concat([a_mean, b_std], axis=1)
    tm.assert_frame_equal(result, expected, check_like=True)

    result = r.aggregate({"A": ["mean", "std"]})
    expected = pd.concat([a_mean, a_std], axis=1)
    expected.columns = pd.MultiIndex.from_tuples([("A", "mean"), ("A", "std")])
    tm.assert_frame_equal(result, expected)

    result = r["A"].aggregate(["mean", "sum"])
    expected = pd.concat([a_mean, a_sum], axis=1)
    expected.columns = ["mean", "sum"]
    tm.assert_frame_equal(result, expected)

    msg = "nested renamer is not supported"
    with pytest.raises(SpecificationError, match=msg):
        # using a dict with renaming
        r.aggregate({"A": {"mean": "mean", "sum": "sum"}})

    with pytest.raises(SpecificationError, match=msg):
        r.aggregate(
            {"A": {"mean": "mean", "sum": "sum"}, "B": {"mean2": "mean", "sum2": "sum"}}
        )

    result = r.aggregate({"A": ["mean", "std"], "B": ["mean", "std"]})
    expected = pd.concat([a_mean, a_std, b_mean, b_std], axis=1)

    exp_cols = [("A", "mean"), ("A", "std"), ("B", "mean"), ("B", "std")]
    expected.columns = pd.MultiIndex.from_tuples(exp_cols)
    tm.assert_frame_equal(result, expected, check_like=True)


def test_agg_apply(raw):
    # passed lambda
    df = pd.DataFrame({"A": range(5), "B": range(0, 10, 2)})

    r = df.rolling(window=3)
    a_sum = r["A"].sum()

    result = r.agg({"A": np.sum, "B": lambda x: np.std(x, ddof=1)})
    rcustom = r["B"].apply(lambda x: np.std(x, ddof=1), raw=raw)
    expected = pd.concat([a_sum, rcustom], axis=1)
    tm.assert_frame_equal(result, expected, check_like=True)


def test_agg_consistency(step):
    df = pd.DataFrame({"A": range(5), "B": range(0, 10, 2)})
    r = df.rolling(window=3, step=step)

    result = r.agg([np.sum, np.mean]).columns
    expected = pd.MultiIndex.from_product([list("AB"), ["sum", "mean"]])
    tm.assert_index_equal(result, expected)

    result = r["A"].agg([np.sum, np.mean]).columns
    expected = pd.Index(["sum", "mean"])
    tm.assert_index_equal(result, expected)

    result = r.agg({"A": [np.sum, np.mean]}).columns
    expected = pd.MultiIndex.from_tuples([("A", "sum"), ("A", "mean")])
    tm.assert_index_equal(result, expected)


def test_agg_dict_forwards_kwargs():
    # GH#23889
    df = pd.DataFrame({"A": [1.0, 2.0, 4.0]})
    result = df.rolling(2).agg({"A": "std"}, ddof=0)
    expected = df.rolling(2).std(ddof=0)
    tm.assert_frame_equal(result, expected)

    pytest.importorskip("scipy")
    result = df.rolling(2, win_type="gaussian").agg({"A": "mean"}, std=1)
    expected = df.rolling(2, win_type="gaussian").mean(std=1)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("window", [2, "2D"])
def test_agg_list_like_with_on(window):
    # GH#43769
    df = pd.DataFrame(
        {
            "A": pd.to_datetime(["2020-01-01", "2020-01-02", "2020-01-04"]),
            "B": [2.0, 4.0, 8.0],
        }
    )
    r = df.rolling(window, on="A", min_periods=1)
    expected = pd.concat([r["B"].min(), r["B"].max()], axis=1, keys=["min", "max"])

    result = r["B"].agg(["min", "max"])
    tm.assert_frame_equal(result, expected)

    result = r.agg({"B": ["min", "max"]})
    expected.columns = pd.MultiIndex.from_product([["B"], ["min", "max"]])
    tm.assert_frame_equal(result, expected)

    result = r[["B"]].agg(["min", "max"])
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize("spelling", ["dict", "list"])
def test_agg_many_columns_result_not_fragmented(spelling):
    # GH#61628 per-column agg results made reset_index warn about fragmentation
    cols = [f"col_{i}" for i in range(101)]
    df = pd.DataFrame(np.ones((4, 101)), columns=cols)
    func = dict.fromkeys(cols, "sum") if spelling == "dict" else ["sum"]
    result = df.rolling(2).agg(func)
    with tm.assert_produces_warning(None):
        result.reset_index()


def test_agg_nested_dicts():
    # API change for disallowing these types of nested dicts
    df = pd.DataFrame({"A": range(5), "B": range(0, 10, 2)})
    r = df.rolling(window=3)

    msg = "nested renamer is not supported"
    with pytest.raises(SpecificationError, match=msg):
        r.aggregate({"r1": {"A": ["mean", "sum"]}, "r2": {"B": ["mean", "sum"]}})

    expected = pd.concat(
        [r["A"].mean(), r["A"].std(), r["B"].mean(), r["B"].std()], axis=1
    )
    expected.columns = pd.MultiIndex.from_tuples(
        [("ra", "mean"), ("ra", "std"), ("rb", "mean"), ("rb", "std")]
    )
    with pytest.raises(SpecificationError, match=msg):
        r[["A", "B"]].agg({"A": {"ra": ["mean", "std"]}, "B": {"rb": ["mean", "std"]}})

    with pytest.raises(SpecificationError, match=msg):
        r.agg({"A": {"ra": ["mean", "std"]}, "B": {"rb": ["mean", "std"]}})


@pytest.mark.parametrize(
    "func,window_size",
    [
        (
            "rolling",
            2,
        ),
        (
            "expanding",
            None,
        ),
    ],
)
def test_pipe(func, window_size):
    # Issue #57076
    df = pd.DataFrame(
        {
            "B": np.random.default_rng(2).standard_normal(10),
            "C": np.random.default_rng(2).standard_normal(10),
        }
    )
    r = getattr(df, func)(window_size)

    expected = r.max() - r.mean()
    result = r.pipe(lambda x: x.max() - x.mean())
    tm.assert_frame_equal(result, expected)

    expected = r.max() - 2 * r.min()
    result = r.pipe(lambda x, k: x.max() - k * x.min(), k=2)
    tm.assert_frame_equal(result, expected)


def test_count_nonnumeric_types(step):
    # GH12541
    cols = [
        "int",
        "float",
        "string",
        "datetime",
        "timedelta",
        "periods",
        "fl_inf",
        "fl_nan",
        "str_nan",
        "dt_nat",
        "periods_nat",
    ]
    dt_nat_col = [
        pd.Timestamp("20170101"),
        pd.Timestamp("20170203"),
        pd.Timestamp(None),
    ]

    df = pd.DataFrame(
        {
            "int": [1, 2, 3],
            "float": [4.0, 5.0, 6.0],
            "string": list("abc"),
            "datetime": pd.date_range("20170101", periods=3),
            "timedelta": pd.timedelta_range("1 s", periods=3, freq="s"),
            "periods": [
                pd.Period("2012-01"),
                pd.Period("2012-02"),
                pd.Period("2012-03"),
            ],
            "fl_inf": [1.0, 2.0, np.inf],
            "fl_nan": [1.0, 2.0, np.nan],
            "str_nan": ["aa", "bb", np.nan],
            "dt_nat": dt_nat_col,
            "periods_nat": [
                pd.Period("2012-01"),
                pd.Period("2012-02"),
                pd.Period(None),
            ],
        },
        columns=cols,
    )

    expected = pd.DataFrame(
        {
            "int": [1.0, 2.0, 2.0],
            "float": [1.0, 2.0, 2.0],
            "string": [1.0, 2.0, 2.0],
            "datetime": [1.0, 2.0, 2.0],
            "timedelta": [1.0, 2.0, 2.0],
            "periods": [1.0, 2.0, 2.0],
            "fl_inf": [1.0, 2.0, 2.0],
            "fl_nan": [1.0, 2.0, 1.0],
            "str_nan": [1.0, 2.0, 1.0],
            "dt_nat": [1.0, 2.0, 1.0],
            "periods_nat": [1.0, 2.0, 1.0],
        },
        columns=cols,
    )[::step]

    result = df.rolling(window=2, min_periods=0, step=step).count()
    tm.assert_frame_equal(result, expected)

    result = df.rolling(1, min_periods=0, step=step).count()
    expected = df.notna().astype(float)[::step]
    tm.assert_frame_equal(result, expected)


def test_preserve_metadata():
    # GH 10565
    s = pd.Series(np.arange(100), name="foo")

    s2 = s.rolling(30).sum()
    s3 = s.rolling(20).sum()
    assert s2.name == "foo"
    assert s3.name == "foo"


@pytest.mark.parametrize(
    "func,window_size,expected_vals",
    [
        (
            "rolling",
            2,
            [
                [np.nan, np.nan, np.nan, np.nan],
                [15.0, 20.0, 25.0, 20.0],
                [25.0, 30.0, 35.0, 30.0],
                [np.nan, np.nan, np.nan, np.nan],
                [20.0, 30.0, 35.0, 30.0],
                [35.0, 40.0, 60.0, 40.0],
                [60.0, 80.0, 85.0, 80],
            ],
        ),
        (
            "expanding",
            None,
            [
                [10.0, 10.0, 20.0, 20.0],
                [15.0, 20.0, 25.0, 20.0],
                [20.0, 30.0, 30.0, 20.0],
                [10.0, 10.0, 30.0, 30.0],
                [20.0, 30.0, 35.0, 30.0],
                [26.666667, 40.0, 50.0, 30.0],
                [40.0, 80.0, 60.0, 30.0],
            ],
        ),
    ],
)
def test_multiple_agg_funcs(func, window_size, expected_vals):
    # GH 15072
    df = pd.DataFrame(
        [
            ["A", 10, 20],
            ["A", 20, 30],
            ["A", 30, 40],
            ["B", 10, 30],
            ["B", 30, 40],
            ["B", 40, 80],
            ["B", 80, 90],
        ],
        columns=["stock", "low", "high"],
    )

    f = getattr(df.groupby("stock"), func)
    if window_size:
        window = f(window_size)
    else:
        window = f()

    index = pd.MultiIndex.from_tuples(
        [("A", 0), ("A", 1), ("A", 2), ("B", 3), ("B", 4), ("B", 5), ("B", 6)],
        names=["stock", None],
    )
    columns = pd.MultiIndex.from_tuples(
        [("low", "mean"), ("low", "max"), ("high", "mean"), ("high", "min")]
    )
    expected = pd.DataFrame(expected_vals, index=index, columns=columns)

    result = window.agg({"low": ["mean", "max"], "high": ["mean", "min"]})

    tm.assert_frame_equal(result, expected)


def test_dont_modify_attributes_after_methods(
    arithmetic_win_operators, closed, center, min_periods, step
):
    # GH 39554
    roll_obj = pd.Series(range(1)).rolling(
        1, center=center, closed=closed, min_periods=min_periods, step=step
    )
    expected = {attr: getattr(roll_obj, attr) for attr in roll_obj._attributes}
    getattr(roll_obj, arithmetic_win_operators)()
    result = {attr: getattr(roll_obj, attr) for attr in roll_obj._attributes}
    assert result == expected


def test_rolling_min_min_periods(step):
    a = pd.Series([1, 2, 3, 4, 5])
    result = a.rolling(window=100, min_periods=1, step=step).min()
    expected = pd.Series(np.ones(len(a)))[::step]
    tm.assert_series_equal(result, expected)
    msg = "min_periods 5 must be <= window 3"
    with pytest.raises(ValueError, match=msg):
        pd.Series([1, 2, 3]).rolling(window=3, min_periods=5, step=step).min()


def test_rolling_max_min_periods(step):
    a = pd.Series([1, 2, 3, 4, 5], dtype=np.float64)
    result = a.rolling(window=100, min_periods=1, step=step).max()
    expected = a[::step]
    tm.assert_almost_equal(result, expected)
    msg = "min_periods 5 must be <= window 3"
    with pytest.raises(ValueError, match=msg):
        pd.Series([1, 2, 3]).rolling(window=3, min_periods=5, step=step).max()


@pytest.mark.parametrize("window", ["rolling", "expanding", "ewm"])
def test_window_agg_self_column(window):
    df = pd.DataFrame({"A": [1, 2, 3]})
    if window == "rolling":
        obj = df.rolling(2)
    elif window == "expanding":
        obj = df.expanding()
    else:
        obj = df.ewm(alpha=0.5)
    result = obj.agg(self=("A", "sum"))
    assert result.columns.tolist() == ["self"]


@pytest.mark.parametrize("method", ["min", "max"])
def test_rolling_min_max_unexpected_keyword_raises(method):
    # GH#47836
    roll_obj = pd.Series([1, 2, 3]).rolling(2)
    with pytest.raises(TypeError, match="unexpected keyword argument 'foo'"):
        getattr(roll_obj, method)(foo=1)


@pytest.mark.parametrize("kind", ["rolling", "expanding", "groupby_rolling"])
@pytest.mark.parametrize(
    "method, args",
    [
        # GH#72993 min(1, 2) silently bound numeric_only=1, engine=2
        ("min", (1, 2)),
        ("count", (False,)),
        ("sum", (False,)),
        ("max", (False,)),
        ("mean", (False,)),
        ("median", (False,)),
        ("std", (1,)),
        ("var", (1,)),
        ("sem", (1,)),
        ("skew", (False,)),
        ("kurt", (False,)),
        ("first", (False,)),
        ("last", (False,)),
        ("rank", ("average",)),
        ("nunique", (False,)),
        ("apply", (np.sum, True)),
        ("quantile", (0.5, "linear")),
        ("cov", (None, None)),
        ("corr", (None, None)),
    ],
)
def test_positional_args_deprecated(kind, method, args):
    ser = pd.Series([0.0, 1, 2, 3, 4])
    if kind == "rolling":
        obj = ser.rolling(2)
    elif kind == "expanding":
        obj = ser.expanding()
    else:
        obj = ser.groupby([0, 0, 0, 1, 1]).rolling(2)
    msg = f"all arguments of {type(obj).__name__}.{method} "
    with tm.assert_produces_warning(Pandas4Warning, match=msg) as record:
        getattr(obj, method)(*args)
    assert len(record) == 1


@pytest.mark.parametrize(
    "method, args",
    [
        ("mean", (False,)),
        ("sum", (False,)),
        ("std", (False,)),
        ("var", (False,)),
        ("cov", (None, None)),
        ("corr", (None, None)),
    ],
)
def test_positional_args_deprecated_ewm(method, args):
    obj = pd.Series([0.0, 1, 2, 3, 4]).ewm(com=1)
    msg = f"all arguments of ExponentialMovingWindow.{method} "
    with tm.assert_produces_warning(Pandas4Warning, match=msg) as record:
        getattr(obj, method)(*args)
    assert len(record) == 1


@pytest.mark.parametrize(
    "method, args",
    [("sum", (False,)), ("mean", (False,)), ("var", (1,)), ("std", (1,))],
)
def test_positional_args_deprecated_win_type(method, args):
    pytest.importorskip("scipy")
    obj = pd.Series([0.0, 1, 2, 3, 4]).rolling(2, win_type="boxcar")
    msg = f"all arguments of Window.{method} "
    with tm.assert_produces_warning(Pandas4Warning, match=msg) as record:
        getattr(obj, method)(*args)
    assert len(record) == 1
