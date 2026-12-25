import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm


@pytest.mark.parametrize(
    "dtype, base", [("int64[pyarrow]", 2**53), ("uint64[pyarrow]", 2**63)]
)
@pytest.mark.parametrize(
    "keep, indices",
    [("first", [0, 1, 2, 3]), ("last", [1, 3, 4, 5]), (False, [1, 3])],
)
def test_drop_duplicates_arrow_large_integers(dtype, base, keep, indices):
    # GH 73188
    pytest.importorskip("pyarrow")
    ser = pd.Series([base, base + 1, None, 0, base, None], dtype=dtype)
    result = ser.drop_duplicates(keep=keep)
    expected = ser.iloc[indices]
    tm.assert_series_equal(result, expected)


@pytest.mark.filterwarnings("ignore:The inplace keyword in Series.drop_duplicates")
@pytest.mark.parametrize(
    "keep, expected",
    [
        ("first", pd.Series([False, False, False, False, True, True, False])),
        ("last", pd.Series([False, True, True, False, False, False, False])),
        (False, pd.Series([False, True, True, False, True, True, False])),
    ],
)
def test_drop_duplicates(any_numpy_dtype, keep, expected):
    tc = pd.Series([1, 0, 3, 5, 3, 0, 4], dtype=np.dtype(any_numpy_dtype))

    if tc.dtype == "bool":
        pytest.skip("tested separately in test_drop_duplicates_bool")

    tm.assert_series_equal(tc.duplicated(keep=keep), expected)
    tm.assert_series_equal(tc.drop_duplicates(keep=keep), tc[~expected])
    sc = tc.copy()
    return_value = sc.drop_duplicates(keep=keep, inplace=True)
    assert return_value is None
    tm.assert_series_equal(sc, tc[~expected])


@pytest.mark.filterwarnings("ignore:The inplace keyword in Series.drop_duplicates")
@pytest.mark.parametrize(
    "keep, expected",
    [
        ("first", [False, False, True, True]),
        ("last", [True, True, False, False]),
        (False, [True, True, True, True]),
    ],
)
def test_drop_duplicates_bool(keep, expected):
    tc = pd.Series([True, False, True, False])
    expected = pd.Series(expected)
    tm.assert_series_equal(tc.duplicated(keep=keep), expected)
    tm.assert_series_equal(tc.drop_duplicates(keep=keep), tc[~expected])
    sc = tc.copy()
    return_value = sc.drop_duplicates(keep=keep, inplace=True)
    tm.assert_series_equal(sc, tc[~expected])
    assert return_value is None


@pytest.mark.parametrize("values", [[], list(range(5))])
def test_drop_duplicates_no_duplicates(any_numpy_dtype, keep, values):
    tc = pd.Series(values, dtype=np.dtype(any_numpy_dtype))
    expected = pd.Series([False] * len(tc), dtype="bool")

    if tc.dtype == "bool":
        # 0 -> False and 1-> True
        # any other value would be duplicated
        tc = tc[:2]
        expected = expected[:2]

    tm.assert_series_equal(tc.duplicated(keep=keep), expected)

    result_dropped = tc.drop_duplicates(keep=keep)
    tm.assert_series_equal(result_dropped, tc)

    # validate shallow copy
    assert result_dropped is not tc


class TestSeriesDropDuplicates:
    @pytest.fixture(
        params=["int_", "uint", "float64", "str_", "timedelta64[h]", "datetime64[D]"]
    )
    def dtype(self, request):
        """
        Fixture that provides different data types for testing.
        """
        return request.param

    @pytest.fixture
    def cat_series_unused_category(self, dtype, ordered):
        """
        Fixture that creates a Categorical Series with some unused categories.
        """
        # Test case 1
        cat_array = np.array([1, 2, 3, 4, 5], dtype=np.dtype(dtype))

        input1 = np.array([1, 2, 3, 3], dtype=np.dtype(dtype))
        cat = pd.Categorical(input1, categories=cat_array, ordered=ordered)
        tc1 = pd.Series(cat)
        return tc1

    @pytest.mark.filterwarnings("ignore:The inplace keyword in Series.drop_duplicates")
    def test_drop_duplicates_categorical_non_bool(self, cat_series_unused_category):
        tc1 = cat_series_unused_category

        expected = pd.Series([False, False, False, True])

        result = tc1.duplicated()
        tm.assert_series_equal(result, expected)

        result = tc1.drop_duplicates()
        tm.assert_series_equal(result, tc1[~expected])

        sc = tc1.copy()
        return_value = sc.drop_duplicates(inplace=True)
        assert return_value is None
        tm.assert_series_equal(sc, tc1[~expected])

    @pytest.mark.filterwarnings("ignore:The inplace keyword in Series.drop_duplicates")
    def test_drop_duplicates_categorical_non_bool_keeplast(
        self, cat_series_unused_category
    ):
        tc1 = cat_series_unused_category

        expected = pd.Series([False, False, True, False])

        result = tc1.duplicated(keep="last")
        tm.assert_series_equal(result, expected)

        result = tc1.drop_duplicates(keep="last")
        tm.assert_series_equal(result, tc1[~expected])

        sc = tc1.copy()
        return_value = sc.drop_duplicates(keep="last", inplace=True)
        assert return_value is None
        tm.assert_series_equal(sc, tc1[~expected])

    @pytest.mark.filterwarnings("ignore:The inplace keyword in Series.drop_duplicates")
    def test_drop_duplicates_categorical_non_bool_keepfalse(
        self, cat_series_unused_category
    ):
        tc1 = cat_series_unused_category

        expected = pd.Series([False, False, True, True])

        result = tc1.duplicated(keep=False)
        tm.assert_series_equal(result, expected)

        result = tc1.drop_duplicates(keep=False)
        tm.assert_series_equal(result, tc1[~expected])

        sc = tc1.copy()
        return_value = sc.drop_duplicates(keep=False, inplace=True)
        assert return_value is None
        tm.assert_series_equal(sc, tc1[~expected])

    @pytest.fixture
    def cat_series(self, dtype, ordered):
        """
        Fixture that creates a Categorical Series with no unused categories.
        """
        cat_array = np.array([1, 2, 3, 4, 5], dtype=np.dtype(dtype))

        input2 = np.array([1, 2, 3, 5, 3, 2, 4], dtype=np.dtype(dtype))
        cat = pd.Categorical(input2, categories=cat_array, ordered=ordered)
        tc2 = pd.Series(cat)
        return tc2

    @pytest.mark.filterwarnings("ignore:The inplace keyword in Series.drop_duplicates")
    def test_drop_duplicates_categorical_non_bool2(self, cat_series):
        tc2 = cat_series

        expected = pd.Series([False, False, False, False, True, True, False])

        result = tc2.duplicated()
        tm.assert_series_equal(result, expected)

        result = tc2.drop_duplicates()
        tm.assert_series_equal(result, tc2[~expected])

        sc = tc2.copy()
        return_value = sc.drop_duplicates(inplace=True)
        assert return_value is None
        tm.assert_series_equal(sc, tc2[~expected])

    @pytest.mark.filterwarnings("ignore:The inplace keyword in Series.drop_duplicates")
    def test_drop_duplicates_categorical_non_bool2_keeplast(self, cat_series):
        tc2 = cat_series

        expected = pd.Series([False, True, True, False, False, False, False])

        result = tc2.duplicated(keep="last")
        tm.assert_series_equal(result, expected)

        result = tc2.drop_duplicates(keep="last")
        tm.assert_series_equal(result, tc2[~expected])

        sc = tc2.copy()
        return_value = sc.drop_duplicates(keep="last", inplace=True)
        assert return_value is None
        tm.assert_series_equal(sc, tc2[~expected])

    @pytest.mark.filterwarnings("ignore:The inplace keyword in Series.drop_duplicates")
    def test_drop_duplicates_categorical_non_bool2_keepfalse(self, cat_series):
        tc2 = cat_series

        expected = pd.Series([False, True, True, False, True, True, False])

        result = tc2.duplicated(keep=False)
        tm.assert_series_equal(result, expected)

        result = tc2.drop_duplicates(keep=False)
        tm.assert_series_equal(result, tc2[~expected])

        sc = tc2.copy()
        return_value = sc.drop_duplicates(keep=False, inplace=True)
        assert return_value is None
        tm.assert_series_equal(sc, tc2[~expected])

    @pytest.mark.filterwarnings("ignore:The inplace keyword in Series.drop_duplicates")
    def test_drop_duplicates_categorical_bool(self, ordered):
        tc = pd.Series(
            pd.Categorical(
                [True, False, True, False], categories=[True, False], ordered=ordered
            )
        )

        expected = pd.Series([False, False, True, True])
        tm.assert_series_equal(tc.duplicated(), expected)
        tm.assert_series_equal(tc.drop_duplicates(), tc[~expected])
        sc = tc.copy()
        return_value = sc.drop_duplicates(inplace=True)
        assert return_value is None
        tm.assert_series_equal(sc, tc[~expected])

        expected = pd.Series([True, True, False, False])
        tm.assert_series_equal(tc.duplicated(keep="last"), expected)
        tm.assert_series_equal(tc.drop_duplicates(keep="last"), tc[~expected])
        sc = tc.copy()
        return_value = sc.drop_duplicates(keep="last", inplace=True)
        assert return_value is None
        tm.assert_series_equal(sc, tc[~expected])

        expected = pd.Series([True, True, True, True])
        tm.assert_series_equal(tc.duplicated(keep=False), expected)
        tm.assert_series_equal(tc.drop_duplicates(keep=False), tc[~expected])
        sc = tc.copy()
        return_value = sc.drop_duplicates(keep=False, inplace=True)
        assert return_value is None
        tm.assert_series_equal(sc, tc[~expected])

    def test_drop_duplicates_categorical_bool_na(self, nulls_fixture):
        # GH#44351
        ser = pd.Series(
            pd.Categorical(
                [True, False, True, False, nulls_fixture],
                categories=[True, False],
                ordered=True,
            )
        )
        result = ser.drop_duplicates()
        expected = pd.Series(
            pd.Categorical(
                [True, False, np.nan], categories=[True, False], ordered=True
            ),
            index=[0, 1, 4],
        )
        tm.assert_series_equal(result, expected)

    def test_drop_duplicates_ignore_index(self):
        # GH#48304
        ser = pd.Series([1, 2, 2, 3])
        result = ser.drop_duplicates(ignore_index=True)
        expected = pd.Series([1, 2, 3])
        tm.assert_series_equal(result, expected)

    def test_duplicated_arrow_dtype(self):
        pytest.importorskip("pyarrow")
        ser = pd.Series([True, False, None, False], dtype="bool[pyarrow]")
        result = ser.drop_duplicates()
        expected = pd.Series([True, False, None], dtype="bool[pyarrow]")
        tm.assert_series_equal(result, expected)

    def test_drop_duplicates_arrow_strings(self):
        # GH#54904
        pa = pytest.importorskip("pyarrow")
        ser = pd.Series(["a", "a"], dtype=pd.ArrowDtype(pa.string()))
        result = ser.drop_duplicates()
        expected = pd.Series(["a"], dtype=pd.ArrowDtype(pa.string()))
        tm.assert_series_equal(result, expected)


def test_drop_duplicates_inplace_depr():
    msg = "The inplace keyword in Series.drop_duplicates is deprecated"

    ser = pd.Series([1, 2, 2, 3])
    ser_orig = ser.copy()
    expected = pd.Series([1, 2, 3], index=[0, 1, 3])

    # does not use keyword, no warning
    with tm.assert_produces_warning(False):
        result = ser.drop_duplicates()
    tm.assert_series_equal(result, expected)
    tm.assert_series_equal(ser, ser_orig)

    # uses keyword, set to false, warning
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = ser.drop_duplicates(inplace=False)
    tm.assert_series_equal(result, expected)
    tm.assert_series_equal(ser, ser_orig)

    # uses keyword, set to true, warning
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        ser.drop_duplicates(inplace=True)
    tm.assert_series_equal(ser, expected)


@pytest.mark.parametrize(
    "nan, builtin",
    [
        (np.float64("nan"), float("nan")),
        (np.float32("nan"), float("nan")),
        (np.complex128(complex("nan")), complex("nan")),
    ],
)
def test_drop_duplicates_object_numpy_nan_scalars(nan, builtin):
    # GH#16632 distinct numpy NaN scalars, and builtin NaNs, are duplicates
    ser = pd.Series([nan, nan.copy(), builtin, "text"], dtype=object)
    result = ser.drop_duplicates()
    expected = ser.iloc[[0, 3]]
    tm.assert_series_equal(result, expected)
