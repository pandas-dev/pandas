from collections import (
    Counter,
    defaultdict,
)
from decimal import Decimal
import math

import numpy as np
import pytest

from pandas.errors import Pandas4Warning
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm

# The fixture it's mostly used in pandas/tests/apply, so it's defined in that
# conftest, which is out of scope here. So we need to manually import
from pandas.tests.apply.conftest import engine  # noqa: F401


def test_series_map_box_timedelta():
    # GH#11349
    ser = pd.Series(pd.timedelta_range("1 day 1 s", periods=5, freq="h"))

    def f(x):
        return x.total_seconds()

    ser.map(f)


def test_map_callable(datetime_series, engine):  # noqa: F811
    with np.errstate(all="ignore"):
        tm.assert_series_equal(
            datetime_series.map(np.sqrt, engine=engine), np.sqrt(datetime_series)
        )

    # map function element-wise
    tm.assert_series_equal(
        datetime_series.map(math.exp, engine=engine), np.exp(datetime_series)
    )

    # empty series
    s = pd.Series(dtype=object, name="foo", index=pd.Index([], name="bar"))
    rs = s.map(lambda x: x, engine=engine)
    tm.assert_series_equal(s, rs)

    # check all metadata (GH 9322)
    assert s is not rs
    assert s.index is rs.index
    assert s.dtype == rs.dtype
    assert s.name == rs.name

    # index but no data
    s = pd.Series(index=[1, 2, 3], dtype=np.float64)
    rs = s.map(lambda x: x, engine=engine)
    tm.assert_series_equal(s, rs)


def test_map_same_length_inference_bug():
    s = pd.Series([1, 2])

    def f(x):
        return (x, x + 1)

    s = pd.Series([1, 2, 3])
    result = s.map(f)
    expected = pd.Series([(1, 2), (2, 3), (3, 4)])
    tm.assert_series_equal(result, expected)

    s = pd.Series(["foo,bar"])
    result = s.map(lambda x: x.split(","))
    expected = pd.Series([("foo", "bar")])
    tm.assert_series_equal(result, expected)


def test_series_map_box_timestamps():
    # GH#2689, GH#2627
    ser = pd.Series(pd.date_range("1/1/2000", periods=3))

    def func(x):
        return (x.hour, x.day, x.month)

    result = ser.map(func)
    expected = pd.Series([(0, 1, 1), (0, 2, 1), (0, 3, 1)])
    tm.assert_series_equal(result, expected)


def test_map_series_stringdtype(any_string_dtype, using_infer_string):
    # map test on StringDType, GH#40823
    ser1 = pd.Series(
        data=["cat", "dog", "rabbit"],
        index=["id1", "id2", "id3"],
        dtype=any_string_dtype,
    )
    ser2 = pd.Series(["id3", "id2", "id1", "id7000"], dtype=any_string_dtype)
    result = ser2.map(ser1)

    item = pd.NA
    if ser2.dtype == object:
        item = np.nan

    expected = pd.Series(data=["rabbit", "dog", "cat", item], dtype=any_string_dtype)
    if using_infer_string and any_string_dtype == "object":
        expected = expected.astype("str")

    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "data, expected_dtype",
    [(["1-1", "1-1", np.nan], "category"), (["1-1", "1-2", np.nan], "str")],
)
def test_map_categorical_with_nan_values(data, expected_dtype):
    # GH 20714 bug fixed in: GH 24275
    def func(val):
        return val.split("-")[0]

    s = pd.Series(data, dtype="category")

    result = s.map(func, na_action="ignore")
    expected = pd.Series(["1", "1", np.nan], dtype=expected_dtype)
    tm.assert_series_equal(result, expected)


def test_map_empty_integer_series():
    # GH52384
    s = pd.Series([], dtype=int)
    result = s.map(lambda x: x)
    tm.assert_series_equal(result, s)


def test_map_empty_integer_series_with_datetime_index():
    # GH 21245
    s = pd.Series([], index=pd.date_range(start="2018-01-01", periods=0), dtype=int)
    result = s.map(lambda x: x)
    tm.assert_series_equal(result, s)


@pytest.mark.parametrize("func", [str, lambda x: str(x)])
def test_map_simple_str_callables_same_as_astype(
    string_series, func, using_infer_string
):
    # test that we are evaluating row-by-row first
    # before vectorized evaluation
    result = string_series.map(func)
    expected = string_series.astype(str if not using_infer_string else "str")
    tm.assert_series_equal(result, expected)


def test_list_raises(string_series):
    with pytest.raises(TypeError, match="'list' object is not callable"):
        string_series.map([lambda x: x])


def test_map():
    data = {
        "A": [0.0, 1.0, 2.0, 3.0, 4.0],
        "B": [0.0, 1.0, 0.0, 1.0, 0.0],
        "C": ["foo1", "foo2", "foo3", "foo4", "foo5"],
        "D": pd.bdate_range("1/1/2009", periods=5),
    }

    source = pd.Series(data["B"], index=data["C"])
    target = pd.Series(data["C"][:4], index=data["D"][:4])

    merged = target.map(source)

    for k, v in merged.items():
        assert v == source[target[k]]

    # input could be a dict
    merged = target.map(source.to_dict())

    for k, v in merged.items():
        assert v == source[target[k]]


def test_map_datetime(datetime_series):
    # function
    result = datetime_series.map(lambda x: x * 2)
    tm.assert_series_equal(result, datetime_series * 2)


def test_map_category():
    # GH 10324
    a = pd.Series([1, 2, 3, 4])
    b = pd.Series(["even", "odd", "even", "odd"], dtype="category")
    c = pd.Series(["even", "odd", "even", "odd"])

    exp = pd.Series(["odd", "even", "odd", np.nan], dtype="category")
    tm.assert_series_equal(a.map(b), exp)
    exp = pd.Series(["odd", "even", "odd", np.nan])
    tm.assert_series_equal(a.map(c), exp)


def test_map_category_numeric():
    a = pd.Series(["a", "b", "c", "d"])
    b = pd.Series([1, 2, 3, 4], index=pd.CategoricalIndex(["b", "c", "d", "e"]))
    c = pd.Series([1, 2, 3, 4], index=pd.Index(["b", "c", "d", "e"]))

    exp = pd.Series([np.nan, 1, 2, 3])
    tm.assert_series_equal(a.map(b), exp)
    exp = pd.Series([np.nan, 1, 2, 3])
    tm.assert_series_equal(a.map(c), exp)


def test_map_category_string():
    a = pd.Series(["a", "b", "c", "d"])
    b = pd.Series(
        ["B", "C", "D", "E"],
        dtype="category",
        index=pd.CategoricalIndex(["b", "c", "d", "e"]),
    )
    c = pd.Series(["B", "C", "D", "E"], index=pd.Index(["b", "c", "d", "e"]))

    exp = pd.Series(
        pd.Categorical([np.nan, "B", "C", "D"], categories=["B", "C", "D", "E"])
    )
    tm.assert_series_equal(a.map(b), exp)
    exp = pd.Series([np.nan, "B", "C", "D"])
    tm.assert_series_equal(a.map(c), exp)


def test_map_empty(request, index):
    if isinstance(index, pd.MultiIndex):
        request.applymarker(
            pytest.mark.xfail(
                reason="Initializing a Series from a MultiIndex is not supported"
            )
        )

    s = pd.Series(index)
    result = s.map({})

    # GH#63903, GH#62164 - _cast_pointwise_result retains EA dtype
    assert result.isna().all()
    assert len(result) == len(s)


def test_map_compat():
    # related GH 8024
    s = pd.Series([True, True, False], index=[1, 2, 3])
    result = s.map({True: "foo", False: "bar"})
    expected = pd.Series(["foo", "foo", "bar"], index=[1, 2, 3])
    tm.assert_series_equal(result, expected)


def test_map_int():
    left = pd.Series({"a": 1.0, "b": 2.0, "c": 3.0, "d": 4})
    right = pd.Series({1: 11, 2: 22, 3: 33})

    assert left.dtype == np.float64
    assert issubclass(right.dtype.type, np.integer)

    merged = left.map(right)
    assert merged.dtype == np.float64
    assert pd.isna(merged["d"])
    assert not pd.isna(merged["c"])


def test_map_type_inference():
    s = pd.Series(range(3))
    s2 = s.map(lambda x: np.where(x == 0, 0, 1))
    assert issubclass(s2.dtype.type, np.integer)


def test_map_decimal(string_series):
    result = string_series.map(lambda x: Decimal(str(x)))
    assert result.dtype == np.object_
    assert isinstance(result.iloc[0], Decimal)


def test_map_na_exclusion(engine):  # noqa: F811
    s = pd.Series([1.5, np.nan, 3, np.nan, 5])

    result = s.map(lambda x: x * 2, na_action="ignore", engine=engine)
    exp = s * 2
    tm.assert_series_equal(result, exp)


def test_map_dict_with_tuple_keys():
    """
    Due to new MultiIndex-ing behaviour in v0.14.0,
    dicts with tuple keys passed to map were being
    converted to a multi-index, preventing tuple values
    from being mapped properly.
    """
    # GH 18496
    df = pd.DataFrame({"a": [(1,), (2,), (3, 4), (5, 6)]})
    label_mappings = {(1,): "A", (2,): "B", (3, 4): "A", (5, 6): "B"}

    df["labels"] = df["a"].map(label_mappings)
    df["expected_labels"] = pd.Series(["A", "B", "A", "B"], index=df.index)
    # All labels should be filled now
    tm.assert_series_equal(df["labels"], df["expected_labels"], check_names=False)


@pytest.mark.parametrize("box", [dict, pd.Series])
def test_map_tuples_of_different_lengths(box):
    # GH#50293
    ser = pd.Series([("a", "b"), ("b",), ("a", "b", "c")])
    result = ser.map(box({("a", "b"): "x"}))
    expected = pd.Series(["x", np.nan, np.nan])
    tm.assert_series_equal(result, expected)


def test_map_counter():
    s = pd.Series(["a", "b", "c"], index=[1, 2, 3])
    counter = Counter()
    counter["b"] = 5
    counter["c"] += 1
    result = s.map(counter)
    expected = pd.Series([0, 5, 1], index=[1, 2, 3])
    tm.assert_series_equal(result, expected)


def test_map_defaultdict():
    s = pd.Series([1, 2, 3], index=["a", "b", "c"])
    default_dict = defaultdict(lambda: "blank")
    default_dict[1] = "stuff"
    result = s.map(default_dict)
    expected = pd.Series(["stuff", "blank", "blank"], index=["a", "b", "c"])
    tm.assert_series_equal(result, expected)


def test_map_dict_na_key():
    # https://github.com/pandas-dev/pandas/issues/17648
    # Checks that np.nan key is appropriately mapped
    s = pd.Series([1, 2, np.nan])
    expected = pd.Series(["a", "b", "c"])
    result = s.map({1: "a", 2: "b", np.nan: "c"})
    tm.assert_series_equal(result, expected)


def test_map_defaultdict_na_key(na_action):
    # GH 48813
    s = pd.Series([1, 2, np.nan])
    default_map = defaultdict(lambda: "missing", {1: "a", 2: "b", np.nan: "c"})
    result = s.map(default_map, na_action=na_action)
    expected = pd.Series({0: "a", 1: "b", 2: "c" if na_action is None else np.nan})
    tm.assert_series_equal(result, expected)


def test_map_defaultdict_missing_key(na_action):
    # GH 48813
    s = pd.Series([1, 2, np.nan])
    default_map = defaultdict(lambda: "missing", {1: "a", 2: "b", 3: "c"})
    result = s.map(default_map, na_action=na_action)
    expected = pd.Series(
        {0: "a", 1: "b", 2: "missing" if na_action is None else np.nan}
    )
    tm.assert_series_equal(result, expected)


def test_map_defaultdict_unmutated(na_action):
    # GH 48813
    s = pd.Series([1, 2, np.nan])
    default_map = defaultdict(lambda: "missing", {1: "a", 2: "b", np.nan: "c"})
    expected_default_map = default_map.copy()
    s.map(default_map, na_action=na_action)
    assert default_map == expected_default_map


@pytest.mark.parametrize(
    "dtype, expected_dtype",
    [
        ("Int64", "Int64"),
        ("Float64", "Int64"),
        pytest.param(
            "int64[pyarrow]", "int64[pyarrow]", marks=td.skip_if_no("pyarrow")
        ),
    ],
)
def test_map_defaultdict_na_matches_nan_key(dtype, expected_dtype):
    # GH#72094
    ser = pd.Series([1, None], dtype=dtype)
    result = ser.map(defaultdict(lambda: 0, {1: 10, np.nan: -1}))
    expected = pd.Series([10, -1], dtype=expected_dtype)
    tm.assert_series_equal(result, expected)


def test_map_defaultdict_na_key_takes_precedence_over_nan_key():
    # GH#72094
    ser = pd.Series([1, None], dtype="Int64")
    result = ser.map(defaultdict(lambda: 0, {1: 10, pd.NA: -2, np.nan: -1}))
    expected = pd.Series([10, -2], dtype="Int64")
    tm.assert_series_equal(result, expected)


def test_map_defaultdict_na_does_not_match_nan_key_distinguish_nan_and_na():
    # GH#72094
    ser = pd.Series([1, None], dtype="Int64")
    with pd.option_context("future.distinguish_nan_and_na", True):
        result = ser.map(defaultdict(lambda: 0, {1: 10, np.nan: -1}))
    expected = pd.Series([10, 0], dtype="Int64")
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("values", [[np.nan, None], [None, np.nan]])
def test_map_defaultdict_na_does_not_match_inserted_nan_key(values):
    # GH#72094 looking up NaN inserts a nan key, which a later NA must not match
    pa = pytest.importorskip("pyarrow")
    ser = pd.Series(pd.arrays.ArrowExtensionArray(pa.array(values, type=pa.float64())))
    mapper = defaultdict(lambda: len(mapper))  # each new key gets the next id
    result = ser.map(mapper)
    expected = pd.Series([0, 1], dtype="int64[pyarrow]")
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "data, dtype",
    [
        ([1.0, None], "float64"),
        ([1, None], "Int64"),
        ([1.0, None], "Float64"),
        ([True, None], "boolean"),
        (["a", None], "str"),
        (["a", None], "string"),
        (["a", None], object),
        (["a", None], "category"),
        ([pd.Timestamp("2020-01-01"), None], "datetime64[ns]"),
        ([pd.Timedelta(1, "D"), None], "timedelta64[ns]"),
        pytest.param([1, None], "int64[pyarrow]", marks=td.skip_if_no("pyarrow")),
        pytest.param([1.0, None], "double[pyarrow]", marks=td.skip_if_no("pyarrow")),
        pytest.param(["a", None], "string[pyarrow]", marks=td.skip_if_no("pyarrow")),
        pytest.param(
            [pd.Timestamp("2020-01-01"), None],
            "timestamp[ns][pyarrow]",
            marks=td.skip_if_no("pyarrow"),
        ),
    ],
)
def test_map_defaultdict_matches_missing_keys_like_dict(data, dtype, nulls_fixture):
    # GH#72244 dict and defaultdict should match the same missing-value keys
    ser = pd.Series(data, dtype=dtype)
    mapping = {data[0]: 1, nulls_fixture: 2}
    expected = ser.map(mapping)
    result = ser.map(defaultdict(lambda: np.nan, mapping))
    tm.assert_series_equal(result, expected)


def test_map_defaultdict_finds_exact_key_dict_misses():
    # GH#72244 the keys' Index is inferred as float, so a plain dict misses the
    # None key; the per-element lookup of a defaultdict still finds it
    ser = pd.Series([1, None], dtype=object)
    mapping = {1: 10, None: -1}

    result = ser.map(defaultdict(lambda: 0, mapping))
    expected = pd.Series([10, -1])
    tm.assert_series_equal(result, expected)

    result = ser.map(mapping)
    expected = pd.Series([10.0, np.nan])
    tm.assert_series_equal(result, expected)


def test_map_dict_subclass_with_missing_uses_custom_getitem():
    # GH#72244 keys that match must still go through a custom __getitem__
    class WrappingDict(dict):
        def __getitem__(self, key):
            if key in self:
                return f"hit:{super().__getitem__(key)}"
            return self.__missing__(key)

        def __missing__(self, key):
            return "miss"

    result = pd.Series([1, 2]).map(WrappingDict({1: "one"}))
    expected = pd.Series(["hit:one", "miss"])
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("arg_func", [dict, pd.Series])
def test_map_dict_ignore_na(arg_func):
    # GH#47527
    mapping = arg_func({1: 10, np.nan: 42})
    ser = pd.Series([1, np.nan, 2])
    result = ser.map(mapping, na_action="ignore")
    expected = pd.Series([10, np.nan, np.nan])
    tm.assert_series_equal(result, expected)


def test_map_defaultdict_ignore_na():
    # GH#47527
    mapping = defaultdict(int, {1: 10, np.nan: 42})
    ser = pd.Series([1, np.nan, 2])
    result = ser.map(mapping)
    expected = pd.Series([10, 42, 0])
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "na_action, expected",
    [
        (None, pd.Series([10.0, 42.0, np.nan])),
        ("ignore", pd.Series([10, np.nan, np.nan])),
    ],
)
def test_map_categorical_na_ignore(na_action, expected):
    # GH#47527
    values = pd.Categorical([1, np.nan, 2], categories=[10, 1, 2])
    ser = pd.Series(values)
    result = ser.map({1: 10, np.nan: 42}, na_action=na_action)
    tm.assert_series_equal(result, expected)


def test_map_dict_subclass_with_missing():
    """
    Test Series.map with a dictionary subclass that defines __missing__,
    i.e. sets a default value (GH #15999).
    """

    class DictWithMissing(dict):
        def __missing__(self, key):
            return "missing"

    s = pd.Series([1, 2, 3])
    dictionary = DictWithMissing({3: "three"})
    result = s.map(dictionary)
    expected = pd.Series(["missing", "missing", "three"])
    tm.assert_series_equal(result, expected)


def test_map_dict_subclass_without_missing():
    class DictWithoutMissing(dict):
        pass

    s = pd.Series([1, 2, 3])
    dictionary = DictWithoutMissing({3: "three"})
    result = s.map(dictionary)
    expected = pd.Series([np.nan, np.nan, "three"])
    tm.assert_series_equal(result, expected)


def test_map_abc_mapping(non_dict_mapping_subclass):
    # https://github.com/pandas-dev/pandas/issues/29733
    # Check collections.abc.Mapping support as mapper for Series.map
    s = pd.Series([1, 2, 3])
    not_a_dictionary = non_dict_mapping_subclass({3: "three"})
    result = s.map(not_a_dictionary)
    expected = pd.Series([np.nan, np.nan, "three"])
    tm.assert_series_equal(result, expected)


def test_map_abc_mapping_with_missing(non_dict_mapping_subclass):
    # https://github.com/pandas-dev/pandas/issues/29733
    # Check collections.abc.Mapping support as mapper for Series.map
    class NonDictMappingWithMissing(non_dict_mapping_subclass):
        def __missing__(self, key):
            return "missing"

    s = pd.Series([1, 2, 3])
    not_a_dictionary = NonDictMappingWithMissing({3: "three"})
    result = s.map(not_a_dictionary)
    # __missing__ is a dict concept, not a Mapping concept,
    # so it should not change the result!
    expected = pd.Series([np.nan, np.nan, "three"])
    tm.assert_series_equal(result, expected)


def test_map_box_dt64(unit):
    vals = [pd.Timestamp("2011-01-01"), pd.Timestamp("2011-01-02")]
    ser = pd.Series(vals).dt.as_unit(unit)
    assert ser.dtype == f"datetime64[{unit}]"
    # boxed value must be Timestamp instance
    res = ser.map(lambda x: f"{type(x).__name__}_{x.day}_{x.tz}")
    exp = pd.Series(["Timestamp_1_None", "Timestamp_2_None"])
    tm.assert_series_equal(res, exp)


def test_map_box_dt64tz(unit):
    vals = [
        pd.Timestamp("2011-01-01", tz="America/New_York"),
        pd.Timestamp("2011-01-02", tz="America/New_York"),
    ]
    ser = pd.Series(vals).dt.as_unit(unit)
    assert ser.dtype == f"datetime64[{unit}, America/New_York]"
    res = ser.map(lambda x: f"{type(x).__name__}_{x.day}_{x.tz}")
    exp = pd.Series(["Timestamp_1_America/New_York", "Timestamp_2_America/New_York"])
    tm.assert_series_equal(res, exp)


def test_map_box_td64(unit):
    # timedelta
    vals = [pd.Timedelta("1 days"), pd.Timedelta("2 days")]
    ser = pd.Series(vals).dt.as_unit(unit)
    assert ser.dtype == f"timedelta64[{unit}]"
    res = ser.map(lambda x: f"{type(x).__name__}_{x.days}")
    exp = pd.Series(["Timedelta_1", "Timedelta_2"])
    tm.assert_series_equal(res, exp)


def test_map_box_period():
    # period
    vals = [pd.Period("2011-01-01", freq="M"), pd.Period("2011-01-02", freq="M")]
    ser = pd.Series(vals)
    assert ser.dtype == "Period[M]"
    res = ser.map(lambda x: f"{type(x).__name__}_{x.freqstr}")
    exp = pd.Series(["Period_M", "Period_M"])
    tm.assert_series_equal(res, exp)


@pytest.mark.parametrize(
    "data,mapper",
    [
        (
            pd.date_range("2026-10-24", periods=3, freq="h"),
            lambda ts: ts.replace(year=2067),
        ),
        (
            pd.date_range("2026-10-24", periods=3, freq="h", tz="UTC"),
            lambda ts: ts.replace(year=2067),
        ),
        (
            pd.timedelta_range("1 day", periods=3),
            lambda td: td * 2,
        ),
        (
            pd.period_range("2026-10", periods=3, freq="M"),
            lambda period: period + 1,
        ),
    ],
    ids=["datetime64", "datetime64_tz", "timedelta64", "period"],
)
def test_map_datetimelike_result_writable(data, mapper):
    # https://github.com/pandas-dev/pandas/issues/71567
    ser = pd.Series(data)
    result = ser.map(mapper)
    assert result._values._readonly is False

    expected = pd.Series([mapper(x) for x in data])
    tm.assert_series_equal(result, expected)

    # ensure the result is still writable through assignment
    result.iloc[0] = result.iloc[1]
    assert result.iloc[0] == result.iloc[1]


def test_map_categorical(na_action, using_infer_string):
    values = pd.Categorical(list("ABBABCD"), categories=list("DCBA"), ordered=True)
    s = pd.Series(values, name="XX", index=list("abcdefg"))

    result = s.map(lambda x: x.lower(), na_action=na_action)
    exp_values = pd.Categorical(list("abbabcd"), categories=list("dcba"), ordered=True)
    exp = pd.Series(exp_values, name="XX", index=list("abcdefg"))
    tm.assert_series_equal(result, exp)
    tm.assert_categorical_equal(result.values, exp_values)

    result = s.map(lambda x: "A", na_action=na_action)
    exp = pd.Series(["A"] * 7, name="XX", index=list("abcdefg"))
    tm.assert_series_equal(result, exp)
    assert result.dtype == object if not using_infer_string else "str"


@pytest.mark.parametrize(
    "na_action, expected",
    (
        [None, pd.Series(["A", "B", "nan"], name="XX")],
        [
            "ignore",
            pd.Series(
                ["A", "B", np.nan],
                name="XX",
                dtype=pd.CategoricalDtype(list("DCBA"), True),
            ),
        ],
    ),
)
def test_map_categorical_na_action(na_action, expected):
    dtype = pd.CategoricalDtype(list("DCBA"), ordered=True)
    values = pd.Categorical([*list("AB"), np.nan], dtype=dtype)
    s = pd.Series(values, name="XX")
    result = s.map(str, na_action=na_action)
    tm.assert_series_equal(result, expected)


def test_map_categorical_to_tuples(na_action):
    # GH#51488 mapping a categorical Series to tuples used to raise
    # NotImplementedError because the mapped categories formed a MultiIndex.
    s = pd.Series(pd.Categorical(["a", "a", "b", "c"]))
    mapper = {"a": ("x",), "b": ("y",), "c": ("z",)}
    result = s.map(mapper, na_action=na_action)
    expected = pd.Series([("x",), ("x",), ("y",), ("z",)])
    tm.assert_series_equal(result, expected)


def test_map_datetimetz():
    values = pd.date_range("2011-01-01", "2011-01-02", freq="h").tz_localize(
        "Asia/Tokyo"
    )
    s = pd.Series(values, name="XX")

    # keep tz
    result = s.map(lambda x: x + pd.offsets.Day())
    exp_values = pd.date_range("2011-01-02", "2011-01-03", freq="h").tz_localize(
        "Asia/Tokyo"
    )
    exp = pd.Series(exp_values, name="XX")
    tm.assert_series_equal(result, exp)

    result = s.map(lambda x: x.hour)
    exp = pd.Series([*list(range(24)), 0], name="XX", dtype=np.int64)
    tm.assert_series_equal(result, exp)

    # not vectorized
    def f(x):
        if not isinstance(x, pd.Timestamp):
            raise ValueError
        return str(x.tz)

    result = s.map(f)
    exp = pd.Series(["Asia/Tokyo"] * 25, name="XX")
    tm.assert_series_equal(result, exp)


@pytest.mark.parametrize(
    "vals,mapping,exp",
    [
        (list("abc"), {np.nan: "not NaN"}, [np.nan] * 3 + ["not NaN"]),
        (list("abc"), {"a": "a letter"}, ["a letter"] + [np.nan] * 3),
        (list(range(3)), {0: 42}, [42] + [np.nan] * 3),
    ],
)
def test_map_missing_mixed(vals, mapping, exp):
    # GH20495
    s = pd.Series([*vals, np.nan])
    result = s.map(mapping)
    exp = pd.Series(exp)
    tm.assert_series_equal(result, exp)


def test_map_scalar_on_date_time_index_aware_series():
    # GH 25959
    # Calling map on a localized time series should not cause an error
    series = pd.Series(
        np.arange(10, dtype=np.float64),
        index=pd.date_range("2020-01-01", periods=10, tz="UTC"),
        name="ts",
    )
    result = pd.Series(series.index).map(lambda x: 1)
    tm.assert_series_equal(result, pd.Series(np.ones(len(series)), dtype="int64"))


def test_map_float_to_string_precision():
    # GH 13228
    ser = pd.Series(1 / 3)
    result = ser.map(lambda val: str(val)).to_dict()
    expected = {0: "0.3333333333333333"}
    assert result == expected


def test_map_to_timedelta():
    list_of_valid_strings = ["00:00:01", "00:00:02"]
    a = pd.to_timedelta(list_of_valid_strings)
    b = pd.Series(list_of_valid_strings).map(pd.to_timedelta)
    tm.assert_series_equal(pd.Series(a), b)

    list_of_strings = ["00:00:01", np.nan, pd.NaT, pd.NaT]

    a = pd.to_timedelta(list_of_strings)
    ser = pd.Series(list_of_strings)
    b = ser.map(pd.to_timedelta)
    tm.assert_series_equal(pd.Series(a), b)


def test_map_type():
    # GH 46719
    s = pd.Series([3, "string", float], index=["a", "b", "c"])
    result = s.map(type)
    expected = pd.Series([int, str, type], index=["a", "b", "c"])
    tm.assert_series_equal(result, expected)


def test_map_kwargs():
    # GH 59814
    result = pd.Series([2, 4, 5]).map(lambda x, y: x + y, y=2)
    expected = pd.Series([4, 6, 7])
    tm.assert_series_equal(result, expected)


def test_map_arg_as_kwarg():
    with tm.assert_produces_warning(
        Pandas4Warning, match="`arg` has been renamed to `func`"
    ):
        pd.Series([1, 2]).map(arg={})


def test_map_func_and_arg():
    # `arg`is considered a normal kwarg that should be passed to the function
    result = pd.Series([1, 2]).map(lambda _, arg: arg, arg=3)
    expected = pd.Series([3, 3])
    tm.assert_series_equal(result, expected)


def test_map_no_func_or_arg():
    with pytest.raises(ValueError, match="The `func` parameter is required"):
        pd.Series([1, 2]).map()


def test_map_func_is_none():
    with pytest.raises(ValueError, match="The `func` parameter is required"):
        pd.Series([1, 2]).map(func=None)


@pytest.mark.parametrize("func", [{}, {1: 2}, pd.Series([3, 4])])
def test_map_engine_no_function(func):
    s = pd.Series([1, 2])

    with pytest.raises(ValueError, match="engine argument can only be specified"):
        s.map(func, engine="something")


def test_map_engine_not_executor():
    s = pd.Series([1, 2])

    with pytest.raises(ValueError, match="Not a valid engine: 'something'"):
        s.map(lambda x: x, engine="something")


@td.skip_if_no("pyarrow")
@pytest.mark.parametrize("as_td", [True, False])
def test_map_pyarrow_timestamp(as_td):
    # GH#61231
    dti = pd.date_range("2018-01-01 00:00:00", "2018-01-07 00:00:00")
    ser = pd.Series(dti, dtype="timestamp[ns][pyarrow]", name="a")
    if as_td:
        # duration dtype
        ser = ser - ser[0]

    mapper = {date: i for i, date in enumerate(ser)}

    res_series = ser.map(mapper)
    # GH#62164 - _cast_pointwise_result retains Arrow dtype backend
    expected = pd.Series(range(len(ser)), name="a", dtype="int64[pyarrow]")
    tm.assert_series_equal(res_series, expected)

    res_index = pd.Index(ser).map(mapper)
    expected_index = pd.Index(range(len(ser)), dtype="int64[pyarrow]", name="a")
    tm.assert_index_equal(res_index, expected_index)


@pytest.mark.parametrize("dtype", ["Int64", "UInt64"])
def test_map_nullable_integer_precision(dtype):
    # GH#63903
    large_int = 10000000000000001  # above float64 integer precision limit
    ser = pd.Series([large_int, None], dtype=dtype)

    result = ser.map(lambda x: x + 2 if pd.notna(x) else x)
    expected = pd.Series([large_int + 2, pd.NA], dtype=dtype)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "mapper",
    [
        pd.Series(["a", "b", "c"], index=np.array([1, 2, 3], dtype="uint32")),
        {1: "a", 2: "b", 3: "c", 2**63: "z"},  # keys infer to uint64
    ],
)
@pytest.mark.parametrize("na_action", [None, "ignore"])
def test_map_nullable_int_with_na_uint_index_mapper(mapper, na_action):
    # GH#72633
    ser = pd.Series([1, None, 3], dtype="Int64")
    result = ser.map(mapper, na_action=na_action)
    expected = pd.Series(["a", np.nan, "c"])
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "dtype",
    [
        "Int64",
        pytest.param("int64[pyarrow]", marks=td.skip_if_no("pyarrow")),
    ],
)
def test_map_retains_dtype_with_na(dtype):
    # GH#57189 - map should not coerce Int64/Arrow int to float64
    ser = pd.Series([1, 2, 3, pd.NA, 10], dtype=dtype)
    result = ser.map(lambda x: x)
    tm.assert_series_equal(result, ser)


@pytest.mark.parametrize(
    "dtype, non_na",
    [
        ("Int64", 1),
        ("Float64", 1.5),
        ("boolean", True),
        pytest.param("int64[pyarrow]", 1, marks=td.skip_if_no("pyarrow")),
        pytest.param("double[pyarrow]", 1.5, marks=td.skip_if_no("pyarrow")),
        pytest.param("string[pyarrow]", "a", marks=td.skip_if_no("pyarrow")),
    ],
)
def test_map_na_identity(dtype, non_na):
    # GH#57390 - pd.NA is passed to the mapper as pd.NA, not coerced to NaN,
    # so an identity check (x is pd.NA) inside the mapper works
    ser = pd.Series([pd.NA, non_na], dtype=dtype)
    result = ser.map(lambda x: x is pd.NA)
    assert result.tolist() == [True, False]


@pytest.mark.parametrize(
    "dtype, non_na",
    [
        ("Int64", 1),
        ("Float64", 1.5),
        ("boolean", True),
        pytest.param("int64[pyarrow]", 1, marks=td.skip_if_no("pyarrow")),
        pytest.param("double[pyarrow]", 1.5, marks=td.skip_if_no("pyarrow")),
        pytest.param("string[pyarrow]", "a", marks=td.skip_if_no("pyarrow")),
    ],
)
def test_map_na_action_ignore_not_called_on_na(dtype, non_na):
    # GH#57390 - na_action="ignore" propagates NA without passing it to the mapper
    ser = pd.Series([pd.NA, non_na], dtype=dtype)
    seen = []
    result = ser.map(lambda x: seen.append(x) or x, na_action="ignore")
    assert not any(x is pd.NA for x in seen)
    tm.assert_series_equal(result, ser)


def test_map_datetime_series_passes_scalar_timestamps():
    # GH#44392 Series.map/apply on a *tz-aware* datetime Series must pass scalar
    # Timestamps to the callable, not the whole DatetimeIndex (the tz-naive case
    # already worked, so tz-awareness is the trigger)
    ser = pd.Series(pd.date_range("2021-01-01", periods=3, tz="UTC"))
    for method in ("map", "apply"):
        seen = []
        getattr(ser, method)(lambda ts: seen.append(type(ts).__name__))
        assert set(seen) == {"Timestamp"}


@pytest.mark.parametrize(
    "dtype",
    [
        pd.StringDtype(na_value=np.nan),
        pytest.param("string[pyarrow]", marks=td.skip_if_no("pyarrow")),
        pytest.param("int64[pyarrow]", marks=td.skip_if_no("pyarrow")),
    ],
)
def test_map_result_overflows_int64(dtype):
    # GH#70233 used to raise OverflowError instead of inferring object
    ser = pd.Series([1, 0], dtype=dtype)
    result = ser.map(lambda x: 2**70)
    expected = pd.Series([2**70, 2**70], dtype=object)
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("dtype", ["Int64", "Float64", "boolean"])
def test_map_masked_result_all_nat(dtype):
    # GH#70233 used to raise TypeError trying to cast NaT to the masked dtype
    ser = pd.Series([1, 0], dtype=dtype)
    result = ser.map(lambda x: pd.NaT)
    expected = pd.Series([pd.NaT, pd.NaT], dtype="M8[s]")
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize("dtype", ["Int64", "Float64", "boolean"])
def test_map_masked_result_nan_distinguish_nan_and_na(dtype):
    # GH#71870 NaN results became NA, and Int64 raised for all-NaN results
    with pd.option_context("future.distinguish_nan_and_na", True):
        ser = pd.Series([1, 0], dtype=dtype)
        result = ser.map(lambda x: np.nan)
        expected = pd.Series(pd.array([np.nan, np.nan], dtype="Float64"))
        tm.assert_series_equal(result, expected)

        result = ser.map(lambda x: np.nan if x else 2.5)
        expected = pd.Series(pd.array([np.nan, 2.5], dtype="Float64"))
    tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "dtype",
    ["Int64", pytest.param("int64[pyarrow]", marks=td.skip_if_no("pyarrow"))],
)
@pytest.mark.parametrize(
    "mapper, na_action",
    [
        ({1: 10}.get, None),
        ({1: 10}.get, "ignore"),
        ({1: 10}, None),
        ({1: 10}, "ignore"),
        ({1: 10, 0: None}, None),
    ],
)
def test_map_masked_result_none_distinguish_nan_and_na(dtype, mapper, na_action):
    # None and missing keys became an unmasked NaN, follow-up to GH#71870
    with pd.option_context("future.distinguish_nan_and_na", True):
        ser = pd.Series([1, 0, None], dtype=dtype)
        result = ser.map(mapper, na_action=na_action)
        expected = pd.Series([10, None, None], dtype=dtype)
        tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "dtype",
    ["Int64", pytest.param("int64[pyarrow]", marks=td.skip_if_no("pyarrow"))],
)
def test_map_masked_result_nan_and_none_distinguish_nan_and_na(dtype):
    # GH#71949 NaN results stay NaN while None becomes NA
    with pd.option_context("future.distinguish_nan_and_na", True):
        ser = pd.Series([1, 0, None], dtype=dtype)
        result = ser.map({1: 2.5, 0: np.nan}.get)
        expected = pd.Series(pd.array([2.5, np.nan, None], dtype="Float64"))
        if dtype == "int64[pyarrow]":
            expected = expected.astype("float64[pyarrow]")
        tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "dtype, expected_dtype",
    [
        ("Int64", "Int64"),
        pytest.param("int64[pyarrow]", "null[pyarrow]", marks=td.skip_if_no("pyarrow")),
    ],
)
@pytest.mark.parametrize("mapper", [{}, pd.Series([], dtype=object)])
def test_map_masked_empty_mapper_distinguish_nan_and_na(dtype, expected_dtype, mapper):
    # GH#71949
    with pd.option_context("future.distinguish_nan_and_na", True):
        ser = pd.Series([1, 0, None], dtype=dtype)
        result = ser.map(mapper)
        expected = pd.Series([None, None, None], dtype=expected_dtype)
        tm.assert_series_equal(result, expected)


@pytest.mark.parametrize(
    "dtype",
    ["Int64", pytest.param("int64[pyarrow]", marks=td.skip_if_no("pyarrow"))],
)
def test_map_masked_extension_series_mapper_distinguish_nan_and_na(dtype):
    # GH#71949 the mapper's dtype is kept
    mapper = pd.Series(pd.Categorical(["a", "b"]), index=[1, 0])
    with pd.option_context("future.distinguish_nan_and_na", True):
        ser = pd.Series([1, 0, None], dtype=dtype)
        result = ser.map(mapper)
    expected = pd.Series(pd.Categorical(["a", "b", None]))
    tm.assert_series_equal(result, expected)
