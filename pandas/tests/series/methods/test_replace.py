from datetime import datetime
import re
import time

import numpy as np
import pytest

from pandas.errors import OutOfBoundsDatetime
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm
from pandas.core.arrays import IntervalArray


class TestSeriesReplace:
    def test_replace_explicit_none(self):
        # GH#36984 if the user explicitly passes value=None, give it to them
        ser = pd.Series([0, 0, ""], dtype=object)
        result = ser.replace("", None)
        expected = pd.Series([0, 0, None], dtype=object)
        tm.assert_series_equal(result, expected)

        # Cast column 2 to object to avoid implicit cast when setting entry to ""
        df = pd.DataFrame(np.zeros((3, 3))).astype({2: object})
        df.iloc[2, 2] = ""
        result = df.replace("", None)
        expected = pd.DataFrame(
            {
                0: np.zeros(3),
                1: np.zeros(3),
                2: np.array([0.0, 0.0, None], dtype=object),
            }
        )
        assert expected.iloc[2, 2] is None
        tm.assert_frame_equal(result, expected)

        # GH#19998 same thing with object dtype
        ser = pd.Series([10, 20, 30, "a", "a", "b", "a"])
        result = ser.replace("a", None)
        expected = pd.Series([10, 20, 30, None, None, "b", None])
        assert expected.iloc[-1] is None
        tm.assert_series_equal(result, expected)

    def test_replace_noop_doesnt_downcast(self):
        # GH#44498
        ser = pd.Series([None, None, pd.Timestamp("2021-12-16 17:31")], dtype=object)
        res = ser.replace({np.nan: None})  # should be a no-op
        tm.assert_series_equal(res, ser)
        assert res.dtype == object

        # same thing but different calling convention
        res = ser.replace(np.nan, None)
        tm.assert_series_equal(res, ser)
        assert res.dtype == object

    def test_replace(self):
        N = 50
        ser = pd.Series(np.random.default_rng(2).standard_normal(N))
        ser[0:4] = np.nan
        ser[6:10] = 0

        # replace list with a single value
        result = ser.replace([np.nan], -1, inplace=True)
        assert result is ser

        exp = ser.fillna(-1)
        tm.assert_series_equal(ser, exp)

        rs = ser.replace(0.0, np.nan)
        ser[ser == 0.0] = np.nan
        tm.assert_series_equal(rs, ser)

        ser = pd.Series(
            np.fabs(np.random.default_rng(2).standard_normal(N)),
            pd.date_range("2020-01-01", periods=N),
            dtype=object,
        )
        ser[:5] = np.nan
        ser[6:10] = "foo"
        ser[20:30] = "bar"

        # replace list with a single value

        rs = ser.replace([np.nan, "foo", "bar"], -1)

        assert (rs[:5] == -1).all()
        assert (rs[6:10] == -1).all()
        assert (rs[20:30] == -1).all()
        assert (pd.isna(ser[:5])).all()

        # replace with different values
        rs = ser.replace({np.nan: -1, "foo": -2, "bar": -3})

        assert (rs[:5] == -1).all()
        assert (rs[6:10] == -2).all()
        assert (rs[20:30] == -3).all()
        assert (pd.isna(ser[:5])).all()

        # replace with different values with 2 lists
        rs2 = ser.replace([np.nan, "foo", "bar"], [-1, -2, -3])
        tm.assert_series_equal(rs, rs2)

        # replace inplace
        result = ser.replace([np.nan, "foo", "bar"], -1, inplace=True)
        assert result is ser

        assert (ser[:5] == -1).all()
        assert (ser[6:10] == -1).all()
        assert (ser[20:30] == -1).all()

    def test_replace_nan_with_inf(self):
        ser = pd.Series([np.nan, 0, np.inf])
        tm.assert_series_equal(ser.replace(np.nan, 0), ser.fillna(0))

        ser = pd.Series([np.nan, 0, "foo", "bar", np.inf, None, pd.NaT])
        tm.assert_series_equal(ser.replace(np.nan, 0), ser.fillna(0))
        filled = ser.copy()
        filled[4] = 0
        tm.assert_series_equal(ser.replace(np.inf, 0), filled)

    def test_replace_listlike_value_listlike_target(self, datetime_series):
        ser = pd.Series(datetime_series.index)
        tm.assert_series_equal(ser.replace(np.nan, 0), ser.fillna(0))

        # malformed
        msg = r"Replacement lists must match in length\. Expecting 3 got 2"
        with pytest.raises(ValueError, match=msg):
            ser.replace([1, 2, 3], [np.nan, 0])

        # ser is dt64 so can't hold 1 or 2, so this replace is a no-op
        result = ser.replace([1, 2], [np.nan, 0])
        tm.assert_series_equal(result, ser)

        ser = pd.Series([0, 1, 2, 3, 4])
        result = ser.replace([0, 1, 2, 3, 4], [4, 3, 2, 1, 0])
        tm.assert_series_equal(result, pd.Series([4, 3, 2, 1, 0]))

    def test_replace_gh5319(self):
        # API change from 0.12?
        # GH 5319
        ser = pd.Series([0, np.nan, 2, 3, 4])
        msg = (
            "Series.replace must specify either 'value', "
            "a dict-like 'to_replace', or dict-like 'regex'"
        )
        with pytest.raises(ValueError, match=msg):
            ser.replace([np.nan])

        with pytest.raises(ValueError, match=msg):
            ser.replace(np.nan)

    def test_replace_datetime64(self):
        # GH 5797
        ser = pd.Series(pd.date_range("20130101", periods=5))
        expected = ser.copy()
        expected.loc[2] = pd.Timestamp("20120101")
        result = ser.replace({pd.Timestamp("20130103"): pd.Timestamp("20120101")})
        tm.assert_series_equal(result, expected)
        result = ser.replace(pd.Timestamp("20130103"), pd.Timestamp("20120101"))
        tm.assert_series_equal(result, expected)

    def test_replace_nat_with_tz(self):
        # GH 11792: Test with replacing NaT in a list with tz data
        ts = pd.Timestamp("2015/01/01", tz="UTC")
        s = pd.Series([pd.NaT, pd.Timestamp("2015/01/01", tz="UTC")])
        result = s.replace([np.nan, pd.NaT], pd.Timestamp.min)
        expected = pd.Series([pd.Timestamp.min, ts], dtype=object)
        tm.assert_series_equal(expected, result)

    def test_replace_timedelta_td64(self):
        tdi = pd.timedelta_range(0, periods=5)
        ser = pd.Series(tdi)

        # Using a single dict argument means we go through replace_list
        result = ser.replace({ser[1]: ser[3]})

        expected = pd.Series([ser[0], ser[3], ser[2], ser[3], ser[4]])
        tm.assert_series_equal(result, expected)

    def test_replace_with_single_list(self):
        ser = pd.Series([0, 1, 2, 3, 4])
        msg = (
            "Series.replace must specify either 'value', "
            "a dict-like 'to_replace', or dict-like 'regex'"
        )
        with pytest.raises(ValueError, match=msg):
            ser.replace([1, 2, 3])

        s = ser.copy()
        with pytest.raises(ValueError, match=msg):
            s.replace([1, 2, 3], inplace=True)

    def test_replace_mixed_types(self):
        ser = pd.Series(np.arange(5), dtype="int64")

        def check_replace(to_rep, val, expected):
            sc = ser.copy()
            result = ser.replace(to_rep, val)
            result = sc.replace(to_rep, val, inplace=True)
            assert result is sc
            tm.assert_series_equal(expected, result)
            tm.assert_series_equal(expected, sc)

        # 3.0 can still be held in our int64 series, so we do not upcast GH#44940
        tr, v = [3], [3.0]
        check_replace(tr, v, ser)
        # Note this matches what we get with the scalars 3 and 3.0
        check_replace(tr[0], v[0], ser)

        # MUST upcast to float
        e = pd.Series([0, 1, 2, 3.5, 4])
        tr, v = [3], [3.5]
        check_replace(tr, v, e)

        # casts to object
        e = pd.Series([0, 1, 2, 3.5, "a"])
        tr, v = [3, 4], [3.5, "a"]
        check_replace(tr, v, e)

        # again casts to object
        e = pd.Series([0, 1, 2, 3.5, pd.Timestamp("20130101")])
        tr, v = [3, 4], [3.5, pd.Timestamp("20130101")]
        check_replace(tr, v, e)

        # casts to object
        e = pd.Series([0, 1, 2, 3.5, True], dtype="object")
        tr, v = [3, 4], [3.5, True]
        check_replace(tr, v, e)

        # test an object with dates + floats + integers + strings
        dr = pd.Series(pd.date_range("1/1/2001", "1/10/2001", freq="D"))
        result = dr.astype(object).replace([dr[0], dr[1], dr[2]], [1.0, 2, "a"])
        expected = pd.Series([1.0, 2, "a", *dr[3:].tolist()], dtype=object)
        tm.assert_series_equal(result, expected)

    def test_replace_bool_with_string_no_op(self):
        s = pd.Series([True, False, True])
        result = s.replace("fun", "in-the-sun")
        tm.assert_series_equal(s, result)

    def test_replace_bool_with_string(self):
        # nonexistent elements
        s = pd.Series([True, False, True])
        result = s.replace(True, "2u")
        expected = pd.Series(["2u", False, "2u"])
        tm.assert_series_equal(expected, result)

    def test_replace_bool_with_bool(self):
        s = pd.Series([True, False, True])
        result = s.replace(True, False)
        expected = pd.Series([False] * len(s))
        tm.assert_series_equal(expected, result)

    def test_replace_with_dict_with_bool_keys(self):
        s = pd.Series([True, False, True])
        result = s.replace({"asdf": "asdb", True: "yes"})
        expected = pd.Series(["yes", False, "yes"])
        tm.assert_series_equal(result, expected)

    def test_replace_Int_with_na(self, any_int_ea_dtype):
        # GH 38267
        result = pd.Series([0, None], dtype=any_int_ea_dtype).replace(0, pd.NA)
        expected = pd.Series([pd.NA, pd.NA], dtype=any_int_ea_dtype)
        tm.assert_series_equal(result, expected)
        result = pd.Series([0, 1], dtype=any_int_ea_dtype).replace(0, pd.NA)
        result2 = result.replace(1, pd.NA, inplace=True)
        assert result2 is result
        tm.assert_series_equal(result, expected)

    def test_replace2(self):
        N = 50
        ser = pd.Series(
            np.fabs(np.random.default_rng(2).standard_normal(N)),
            pd.date_range("2020-01-01", periods=N),
            dtype=object,
        )
        ser[:5] = np.nan
        ser[6:10] = "foo"
        ser[20:30] = "bar"

        # replace list with a single value
        rs = ser.replace([np.nan, "foo", "bar"], -1)

        assert (rs[:5] == -1).all()
        assert (rs[6:10] == -1).all()
        assert (rs[20:30] == -1).all()
        assert (pd.isna(ser[:5])).all()

        # replace with different values
        rs = ser.replace({np.nan: -1, "foo": -2, "bar": -3})

        assert (rs[:5] == -1).all()
        assert (rs[6:10] == -2).all()
        assert (rs[20:30] == -3).all()
        assert (pd.isna(ser[:5])).all()

        # replace with different values with 2 lists
        rs2 = ser.replace([np.nan, "foo", "bar"], [-1, -2, -3])
        tm.assert_series_equal(rs, rs2)

        # replace inplace
        result = ser.replace([np.nan, "foo", "bar"], -1, inplace=True)
        assert result is ser
        assert (ser[:5] == -1).all()
        assert (ser[6:10] == -1).all()
        assert (ser[20:30] == -1).all()

    @pytest.mark.parametrize("inplace", [True, False])
    def test_replace_cascade(self, inplace):
        # Test that replaced values are not replaced again
        # GH #50778
        ser = pd.Series([1, 2, 3])
        expected = pd.Series([2, 3, 4])

        res = ser.replace([1, 2, 3], [2, 3, 4], inplace=inplace)
        if inplace:
            tm.assert_series_equal(ser, expected)
        else:
            tm.assert_series_equal(res, expected)

    def test_replace_with_dictlike_and_string_dtype(self, nullable_string_dtype):
        # GH 32621, GH#44940
        ser = pd.Series(["one", "two", np.nan], dtype=nullable_string_dtype)
        expected = pd.Series(["1", "2", np.nan], dtype=nullable_string_dtype)
        result = ser.replace({"one": "1", "two": "2"})
        tm.assert_series_equal(expected, result)

    def test_replace_with_empty_dictlike(self):
        # GH 15289
        s = pd.Series(list("abcd"))
        tm.assert_series_equal(s, s.replace({}))

        empty_series = pd.Series([])
        tm.assert_series_equal(s, s.replace(empty_series))

    def test_replace_string_with_number(self):
        # GH 15743
        s = pd.Series([1, 2, 3])
        result = s.replace("2", np.nan)
        expected = pd.Series([1, 2, 3])
        tm.assert_series_equal(expected, result)

    def test_replace_replacer_equals_replacement(self):
        # GH 20656
        # make sure all replacers are matching against original values
        s = pd.Series(["a", "b"])
        expected = pd.Series(["b", "a"])
        result = s.replace({"a": "b", "b": "a"})
        tm.assert_series_equal(expected, result)

    def test_replace_unicode_with_number(self):
        # GH 15743
        s = pd.Series([1, 2, 3])
        result = s.replace("2", np.nan)
        expected = pd.Series([1, 2, 3])
        tm.assert_series_equal(expected, result)

    def test_replace_mixed_types_with_string(self):
        # Testing mixed
        s = pd.Series([1, 2, 3, "4", 4, 5])
        result = s.replace([2, "4"], np.nan)
        expected = pd.Series([1, np.nan, 3, np.nan, 4, 5], dtype=object)
        tm.assert_series_equal(expected, result)

    @pytest.mark.parametrize(
        "categorical, numeric",
        [
            (["A"], [1]),
            (["A", "B"], [1, 2]),
        ],
    )
    def test_replace_categorical(self, categorical, numeric):
        # GH 24971, GH#23305
        ser = pd.Series(pd.Categorical(categorical, categories=["A", "B"]))
        result = ser.cat.rename_categories({"A": 1, "B": 2})
        expected = pd.Series(numeric).astype("category")
        if 2 not in expected.cat.categories:
            # i.e. categories should be [1, 2] even if there are no "B"s present
            # GH#44940
            expected = expected.cat.add_categories(2)
        tm.assert_series_equal(expected, result, check_categorical=False)

    def test_replace_categorical_inplace(self):
        # GH 53358
        data = ["a", "b", "c"]
        data_exp = ["b", "b", "c"]
        ser = pd.Series(data, dtype="category")
        result = ser.replace(to_replace="a", value="b", inplace=True)
        assert result is ser
        expected = pd.Series(pd.Categorical(data_exp, categories=data))
        tm.assert_series_equal(ser, expected)

    def test_replace_categorical_single(self):
        # GH 26988
        dti = pd.date_range("2016-01-01", periods=3, tz="America/Los_Angeles")
        s = pd.Series(dti)
        c = s.astype("category")

        expected = c.copy()
        expected = expected.cat.add_categories("foo")
        expected[2] = "foo"
        expected = expected.cat.remove_unused_categories()
        assert c[2] != "foo"

        result = c.cat.rename_categories({c.values[2]: "foo"})
        tm.assert_series_equal(expected, result)
        assert c[2] != "foo"  # ensure non-inplace call does not alter original

    def test_replace_with_no_overflowerror(self):
        # GH 25616
        # casts to object without Exception from OverflowError
        s = pd.Series([0, 1, 2, 3, 4])
        result = s.replace([3], ["100000000000000000000"])
        expected = pd.Series([0, 1, 2, "100000000000000000000", 4])
        tm.assert_series_equal(result, expected)

        s = pd.Series([0, "100000000000000000000", "100000000000000000001"])
        result = s.replace(["100000000000000000000"], [1])
        expected = pd.Series([0, 1, "100000000000000000001"])
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "ser, to_replace, exp",
        [
            ([1, 2, 3], {1: 2, 2: 3, 3: 4}, [2, 3, 4]),
            (["1", "2", "3"], {"1": "2", "2": "3", "3": "4"}, ["2", "3", "4"]),
        ],
    )
    def test_replace_commutative(self, ser, to_replace, exp):
        # GH 16051
        # DataFrame.replace() overwrites when values are non-numeric

        series = pd.Series(ser)

        expected = pd.Series(exp)
        result = series.replace(to_replace)

        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "ser, exp", [([1, 2, 3], [1, True, 3]), (["x", 2, 3], ["x", True, 3])]
    )
    def test_replace_no_cast(self, ser, exp):
        # GH 9113
        # BUG: replace int64 dtype with bool coerces to int64

        series = pd.Series(ser)
        result = series.replace(2, True)
        expected = pd.Series(exp)

        tm.assert_series_equal(result, expected)

    def test_replace_invalid_to_replace(self):
        # GH 18634
        # API: replace() should raise an exception if invalid argument is given
        series = pd.Series(["a", "b", "c "])
        msg = (
            r"Expecting 'to_replace' to be either a scalar, array-like, "
            r"dict or None, got invalid type.*"
        )
        with pytest.raises(TypeError, match=msg):
            series.replace(lambda x: x.strip())

    def test_replace_ellipsis(self):
        # GH#50373 Ellipsis should be accepted as a scalar to_replace
        series = pd.Series([..., 2, 3])
        result = series.replace(..., 1)
        expected = pd.Series([1, 2, 3], dtype=object)
        tm.assert_series_equal(result, expected)

        # Ellipsis is equivalent to the spelled-out singleton
        tm.assert_series_equal(series.replace(Ellipsis, 1), expected)

    def test_replace_arbitrary_object(self):
        # GH#36522 non-scalar, non-list-like objects are valid to_replace values
        o1, o2, o3 = object(), object(), object()
        ser = pd.Series([o1, o2, o1])
        result = ser.replace(o1, o3)
        expected = pd.Series([o3, o2, o3])
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("frame", [False, True])
    def test_replace_nonbool_regex(self, frame):
        obj = pd.Series(["a", "b", "c "])
        if frame:
            obj = obj.to_frame()

        msg = "'to_replace' must be 'None' if 'regex' is not a bool"
        with pytest.raises(ValueError, match=msg):
            obj.replace(to_replace=["a"], regex="foo")

    @pytest.mark.parametrize("frame", [False, True])
    def test_replace_empty_copy(self, frame):
        obj = pd.Series([], dtype=np.float64)
        if frame:
            obj = obj.to_frame()

        res = obj.replace(4, 5, inplace=True)
        assert res is obj

        res = obj.replace(4, 5, inplace=False)
        tm.assert_equal(res, obj)
        assert res is not obj

    def test_replace_only_one_dictlike_arg(self, fixed_now_ts):
        # GH#33340

        ser = pd.Series([1, 2, "A", fixed_now_ts, True])
        to_replace = {0: 1, 2: "A"}
        value = "foo"
        msg = (
            "Series.replace cannot specify both a dict-like 'to_replace' and a 'value'"
        )
        with pytest.raises(ValueError, match=msg):
            ser.replace(to_replace, value)

        to_replace = 1
        value = {0: "foo", 2: "bar"}
        msg = "Series.replace cannot use dict-value and non-None to_replace"
        with pytest.raises(ValueError, match=msg):
            ser.replace(to_replace, value)

    def test_replace_dict_like_with_dict_like(self):
        # GH 59452
        s = pd.Series([1, 2, 3, 4, 5])
        to_replace = pd.Series([1])
        value = pd.Series([75])
        msg = "to_replace and value cannot be dict-like for Series.replace"
        with pytest.raises(ValueError, match=msg):
            s.replace(to_replace, value)

    def test_replace_extension_other(self, frame_or_series):
        # https://github.com/pandas-dev/pandas/issues/34530
        obj = frame_or_series(pd.array([1, 2, 3], dtype="Int64"))
        result = obj.replace("", "")  # no exception
        # should not have changed dtype
        tm.assert_equal(obj, result)

    def test_replace_with_compiled_regex(self):
        # https://github.com/pandas-dev/pandas/issues/35680
        s = pd.Series(["a", "b", "c"])
        regex = re.compile("^a$")
        result = s.replace({regex: "z"}, regex=True)
        expected = pd.Series(["z", "b", "c"])
        tm.assert_series_equal(result, expected)

    def test_pandas_replace_na(self):
        # GH#43344
        # GH#56599
        ser = pd.Series(["AA", "BB", "CC", "DD", "EE", "", pd.NA, "AA"], dtype="string")
        regex_mapping = {
            "AA": "CC",
            "BB": "CC",
            "EE": "CC",
            "CC": "CC-REPL",
        }
        result = ser.replace(regex_mapping, regex=True)
        exp = pd.Series(
            ["CC", "CC", "CC-REPL", "DD", "CC", "", pd.NA, "CC"], dtype="string"
        )
        tm.assert_series_equal(result, exp)

    @pytest.mark.parametrize(
        "dtype, input_data, to_replace, expected_data",
        [
            ("bool", [True, False], {True: False}, [False, False]),
            ("int64", [1, 2], {1: 10, 2: 20}, [10, 20]),
            ("Int64", [1, 2], {1: 10, 2: 20}, [10, 20]),
            ("float64", [1.1, 2.2], {1.1: 10.1, 2.2: 20.5}, [10.1, 20.5]),
            ("Float64", [1.1, 2.2], {1.1: 10.1, 2.2: 20.5}, [10.1, 20.5]),
            ("string", ["one", "two"], {"one": "1", "two": "2"}, ["1", "2"]),
            (
                pd.IntervalDtype("int64"),
                IntervalArray([pd.Interval(1, 2), pd.Interval(2, 3)]),
                {pd.Interval(1, 2): pd.Interval(10, 20)},
                IntervalArray([pd.Interval(10, 20), pd.Interval(2, 3)]),
            ),
            (
                pd.IntervalDtype("float64"),
                IntervalArray([pd.Interval(1.0, 2.7), pd.Interval(2.8, 3.1)]),
                {pd.Interval(1.0, 2.7): pd.Interval(10.6, 20.8)},
                IntervalArray([pd.Interval(10.6, 20.8), pd.Interval(2.8, 3.1)]),
            ),
            (
                pd.PeriodDtype("M"),
                [pd.Period("2020-05", freq="M")],
                {pd.Period("2020-05", freq="M"): pd.Period("2020-06", freq="M")},
                [pd.Period("2020-06", freq="M")],
            ),
        ],
    )
    def test_replace_dtype(self, dtype, input_data, to_replace, expected_data):
        # GH#33484
        ser = pd.Series(input_data, dtype=dtype)
        result = ser.replace(to_replace)
        expected = pd.Series(expected_data, dtype=dtype)
        tm.assert_series_equal(result, expected)

    def test_replace_string_dtype(self):
        # GH#40732, GH#44940
        ser = pd.Series(["one", "two", np.nan], dtype="string")
        res = ser.replace({"one": "1", "two": "2"})
        expected = pd.Series(["1", "2", np.nan], dtype="string")
        tm.assert_series_equal(res, expected)

        # GH#31644
        ser2 = pd.Series(["A", np.nan], dtype="string")
        res2 = ser2.replace("A", "B")
        expected2 = pd.Series(["B", np.nan], dtype="string")
        tm.assert_series_equal(res2, expected2)

        ser3 = pd.Series(["A", "B"], dtype="string")
        res3 = ser3.replace("A", pd.NA)
        expected3 = pd.Series([pd.NA, "B"], dtype="string")
        tm.assert_series_equal(res3, expected3)

    def test_replace_string_dtype_list_to_replace(self):
        # GH#41215, GH#44940
        ser = pd.Series(["abc", "def"], dtype="string")
        res = ser.replace(["abc", "any other string"], "xyz")
        expected = pd.Series(["xyz", "def"], dtype="string")
        tm.assert_series_equal(res, expected)

    def test_replace_string_dtype_regex(self):
        # GH#31644
        ser = pd.Series(["A", "B"], dtype="string")
        res = ser.replace(r".", "C", regex=True)
        expected = pd.Series(["C", "C"], dtype="string")
        tm.assert_series_equal(res, expected)

    def test_replace_nullable_numeric(self):
        # GH#40732, GH#44940

        floats = pd.Series([1.0, 2.0, 3.999, 4.4], dtype=pd.Float64Dtype())
        assert floats.replace({1.0: 9}).dtype == floats.dtype
        assert floats.replace(1.0, 9).dtype == floats.dtype
        assert floats.replace({1.0: 9.0}).dtype == floats.dtype
        assert floats.replace(1.0, 9.0).dtype == floats.dtype

        res = floats.replace(to_replace=[1.0, 2.0], value=[9.0, 10.0])
        assert res.dtype == floats.dtype

        ints = pd.Series([1, 2, 3, 4], dtype=pd.Int64Dtype())
        assert ints.replace({1: 9}).dtype == ints.dtype
        assert ints.replace(1, 9).dtype == ints.dtype
        assert ints.replace({1: 9.0}).dtype == ints.dtype
        assert ints.replace(1, 9.0).dtype == ints.dtype

        # nullable (for now) raises instead of casting
        with pytest.raises(TypeError, match="Invalid value"):
            ints.replace({1: 9.5})
        with pytest.raises(TypeError, match="Invalid value"):
            ints.replace(1, 9.5)

    @pytest.mark.parametrize("regex", [False, True])
    def test_replace_regex_dtype_series(self, regex):
        # GH-48644
        series = pd.Series(["0"], dtype=object)
        expected = pd.Series([1], dtype=object)
        result = series.replace(to_replace="0", value=1, regex=regex)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("regex", [False, True])
    def test_replace_regex_dtype_series_string(self, regex):
        series = pd.Series(["0"], dtype="str")
        expected = pd.Series([1], dtype=object)
        result = series.replace(to_replace="0", value=1, regex=regex)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("regex", [False, True])
    def test_replace_no_replacement_keeps_nan(self, regex):
        # GH#48034 a non-matching replace on an object Series of Timestamp + NaN
        #  should be a no-op and must not coerce np.nan to NaT
        ser = pd.Series([pd.Timestamp(1000223), np.nan], dtype=object)
        result = ser.replace("abcdef", pd.NaT, regex=regex)
        tm.assert_series_equal(result, ser)
        assert result.dtype == object
        assert result[1] is np.nan

    def test_replace_keeps_nan_no_downcast(self):
        # GH#48034 replacing a value should not downcast object dtype and
        #  thereby convert np.nan to NaT
        ser = pd.Series([pd.Timedelta("PT1H"), np.nan, 1], dtype=object)
        result = ser.replace(1, pd.Timedelta("PT1H"), regex=False)
        expected = pd.Series(
            [pd.Timedelta("PT1H"), np.nan, pd.Timedelta("PT1H")], dtype=object
        )
        tm.assert_series_equal(result, expected)
        assert result[1] is np.nan

    def test_replace_different_int_types(self, any_int_numpy_dtype):
        # GH#45311
        labs = pd.Series([1, 1, 1, 0, 0, 2, 2, 2], dtype=any_int_numpy_dtype)

        maps = pd.Series([0, 2, 1], dtype=any_int_numpy_dtype)
        map_dict = dict(zip(maps.values, maps.index, strict=True))

        result = labs.replace(map_dict)
        expected = labs.replace({0: 0, 2: 1, 1: 2})
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("val", [2, np.nan, 2.0])
    def test_replace_value_none_dtype_numeric(self, val):
        # GH#48231
        ser = pd.Series([1, val])
        result = ser.replace(val, None)
        expected = pd.Series([1, None], dtype=object)
        tm.assert_series_equal(result, expected)

    def test_replace_change_dtype_series(self):
        # GH#25797
        df = pd.DataFrame({"Test": ["0.5", True, "0.6"]}, dtype=object)
        df["Test"] = df["Test"].replace([True], [np.nan])
        expected = pd.DataFrame({"Test": ["0.5", np.nan, "0.6"]}, dtype=object)
        tm.assert_frame_equal(df, expected)

        df = pd.DataFrame({"Test": ["0.5", None, "0.6"]}, dtype=object)
        df["Test"] = df["Test"].replace([None], [np.nan])
        tm.assert_frame_equal(df, expected)

        df = pd.DataFrame({"Test": ["0.5", None, "0.6"]}, dtype=object)
        df["Test"] = df["Test"].fillna(np.nan)
        tm.assert_frame_equal(df, expected)

    @pytest.mark.parametrize("dtype", ["object", "Int64"])
    def test_replace_na_in_obj_column(self, dtype):
        # GH#47480
        ser = pd.Series([0, 1, pd.NA], dtype=dtype)
        expected = pd.Series([0, 2, pd.NA], dtype=dtype)
        result = ser.replace(to_replace=1, value=2)
        tm.assert_series_equal(result, expected)

        result = ser.replace(to_replace=1, value=2, inplace=True)
        assert result is ser
        tm.assert_series_equal(ser, expected)

    @pytest.mark.parametrize("val", [0, 0.5])
    def test_replace_numeric_column_with_na(self, val):
        # GH#50758
        ser = pd.Series([val, 1])
        expected = pd.Series([val, pd.NA])
        result = ser.replace(to_replace=1, value=pd.NA)
        tm.assert_series_equal(result, expected)

        result = ser.replace(to_replace=1, value=pd.NA, inplace=True)
        assert result is ser
        tm.assert_series_equal(ser, expected)

    def test_replace_ea_float_with_bool(self):
        # GH#55398
        ser = pd.Series([0.0], dtype="Float64")
        expected = ser.copy()
        result = ser.replace(False, 1.0)
        tm.assert_series_equal(result, expected)

        ser = pd.Series([False], dtype="boolean")
        expected = ser.copy()
        result = ser.replace(0.0, True)
        tm.assert_series_equal(result, expected)

    def test_replace_all_NA(self):
        # GH#60688
        df = pd.Series([pd.NA, pd.NA])
        result = df.replace({r"^#": "$"}, regex=True)
        expected = pd.Series([pd.NA, pd.NA])
        tm.assert_series_equal(result, expected)

    def test_replace_mixed_types_with_none(self):
        # GH#29813
        df = pd.Series([np.nan, 1, "foo"])
        result = df.replace({np.nan: None})
        expected = pd.Series([None, 1, "foo"])
        tm.assert_series_equal(result, expected)


@td.skip_if_no("pyarrow")
def test_replace_from_index():
    # https://github.com/pandas-dev/pandas/issues/61622
    idx = pd.Index(["a", "b", "c"], dtype="string[pyarrow]")
    expected = pd.Series(["d", "b", "c"], dtype="string[pyarrow]")
    result = pd.Series(idx).replace({"z": "b", "a": "d"})
    tm.assert_series_equal(result, expected)


def test_replace_datetime_out_of_bounds_for_ns():
    # GH#61671
    ser = pd.Series([np.nan], dtype="datetime64[ns]")
    with pytest.raises(OutOfBoundsDatetime, match="Explicitly cast"):
        ser.replace(np.nan, datetime(3000, 1, 1))


@pytest.mark.parametrize("pa_type", ["string", "large_string"])
def test_replace_compiled_regex_arrow_dtype(pa_type):
    # GH#69026 a compiled pattern was discarded on ArrowDtype strings
    pa = pytest.importorskip("pyarrow")
    dtype = pd.ArrowDtype(getattr(pa, pa_type)())
    ser = pd.Series(["ab", "b", None], dtype=dtype)
    expected = pd.Series(["zb", "b", None], dtype=dtype)

    original = ser.copy()

    tm.assert_series_equal(ser.replace(re.compile("^a"), "z"), expected)
    # the same guard is reached through replace_list
    tm.assert_series_equal(ser.replace(regex={re.compile("^a"): "z"}), expected)
    tm.assert_series_equal(ser.replace([re.compile("^a")], ["z"], regex=True), expected)
    # the three asserts above would pass even if ser were mutated: "^a" no
    #  longer matches a substituted value
    tm.assert_series_equal(ser, original)

    # inplace now reaches ArrowExtensionArray.__setitem__
    view = ser[:]
    ser.replace(re.compile("^a"), "z", inplace=True)
    tm.assert_series_equal(ser, expected)
    tm.assert_series_equal(view, original)


def test_replace_compiled_regex_bytes_dtype():
    # GH#69026 a regex never matches bytes, so this must stay a dtype-preserving no-op
    ser = pd.Series(np.array([b"ab", b"b"], dtype="S2"))
    tm.assert_series_equal(ser.replace(re.compile("^a"), "z"), ser)


@pytest.mark.parametrize("pa_type", ["string", "large_string"])
@pytest.mark.parametrize(
    "kwargs",
    [
        {"to_replace": "^a", "value": 1, "regex": True},
        {"regex": {"^a": 1}},
    ],
)
def test_replace_regex_arrow_dtype_non_string_value(pa_type, kwargs):
    # GH#70458 a replacement the arrow column cannot hold upcasts to object, as it
    #  does for the other string dtypes, instead of raising or storing "1"
    pa = pytest.importorskip("pyarrow")
    ser = pd.Series(["ab", "b", None], dtype=pd.ArrowDtype(getattr(pa, pa_type)()))
    expected = pd.Series([1, "b", pd.NA], dtype=object)

    tm.assert_series_equal(ser.replace(**kwargs), expected)


@pytest.mark.parametrize("pa_type", ["string", "large_string"])
def test_replace_regex_arrow_dtype_na_value(pa_type):
    # GH#70458 an NA replacement is holdable, so the arrow dtype survives
    pa = pytest.importorskip("pyarrow")
    dtype = pd.ArrowDtype(getattr(pa, pa_type)())
    ser = pd.Series(["ab", "b"], dtype=dtype)

    tm.assert_series_equal(
        ser.replace("^a", None, regex=True), pd.Series([None, "b"], dtype=dtype)
    )


@pytest.mark.parametrize("pa_type", ["string", "large_string"])
def test_replace_regex_arrow_dtype_regex_value_raises(pa_type):
    # GH#70458 a regex replacement raises on write instead of upcasting, as with
    #  StringDtype, though with pyarrow's own error
    pa = pytest.importorskip("pyarrow")
    ser = pd.Series(["ab", "b"], dtype=pd.ArrowDtype(getattr(pa, pa_type)()))

    with tm.external_error_raised(pa.ArrowInvalid):
        ser.replace("^a", re.compile("z"), regex=True)
    with pytest.raises(TypeError, match="Invalid value"):
        pd.Series(["ab", "b"], dtype=pd.StringDtype("python")).replace(
            re.compile("^a"), re.compile("z")
        )


@td.skip_if_no("pyarrow")
def test_replace_compiled_regex_string_dtype_non_string_value():
    # GH#70458 the behavior ArrowDtype is matched against
    ser = pd.Series(["ab", "b"], dtype=pd.StringDtype("pyarrow"))
    expected = pd.Series([1, "b"], dtype=object)

    tm.assert_series_equal(ser.replace(re.compile("^a"), 1), expected)
    tm.assert_series_equal(ser.replace(regex={re.compile("^a"): 1}), expected)


@pytest.mark.parametrize("pa_type", ["string", "large_string"])
def test_replace_regex_arrow_dtype_bytes_value(pa_type):
    # GH#70458 pyarrow silently decodes bytes, so b"z" used to land as the string
    #  "z" rather than forcing the object upcast the other string dtypes take
    pa = pytest.importorskip("pyarrow")
    ser = pd.Series(["ab", "b"], dtype=pd.ArrowDtype(getattr(pa, pa_type)()))
    expected = pd.Series([b"z", "b"], dtype=object)

    tm.assert_series_equal(ser.replace("^a", b"z", regex=True), expected)
    tm.assert_series_equal(
        pd.Series(["ab", "b"], dtype=pd.StringDtype("python")).replace(
            re.compile("^a"), b"z"
        ),
        expected,
    )


@pytest.mark.parametrize("compile_pattern", [False, True])
def test_replace_regex_non_string_arrow_dtype(compile_pattern):
    # GH#70458, GH#69026 a regex cannot match a non-string arrow column, so this
    #  stays a dtype-preserving no-op instead of upcasting to object
    pa = pytest.importorskip("pyarrow")
    ser = pd.Series([1, 2], dtype=pd.ArrowDtype(pa.int64()))
    maybe_compile = re.compile if compile_pattern else str

    tm.assert_series_equal(ser.replace(maybe_compile(r"^1$"), 0, regex=True), ser)

    # only the string column of a frame-wide sweep upcasts
    strings = pd.Series(["x", ""], dtype=pd.ArrowDtype(pa.string()))
    result = pd.DataFrame({"a": ser, "b": strings}).replace(
        maybe_compile(r"^\s*$"), 0, regex=True
    )
    expected = pd.DataFrame({"a": ser, "b": pd.Series(["x", 0], dtype=object)})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "dtype", ["int64", "int32", "uint64", "float64", "float32", "bool", object]
)
def test_replace_many_keys_bulk_matches_per_pair(dtype, monkeypatch):
    # GH#6697 a large mapping used one full-length mask per key, so the cost
    #  grew with n_keys * len(ser).  The bulk path must agree with that loop.
    from pandas.core.internals import blocks as blocks_module

    values = np.arange(400)
    ser = pd.Series(values.astype(dtype))
    mapping = {i: i + 1000 for i in range(0, 400, 2)}

    monkeypatch.setattr(blocks_module, "_BULK_REPLACE_MIN_PAIRS", 10**9)
    expected = ser.replace(mapping)

    monkeypatch.setattr(blocks_module, "_BULK_REPLACE_MIN_PAIRS", 1)
    result = ser.replace(mapping)

    tm.assert_series_equal(result, expected)


def test_replace_many_keys_bulk_object_dtype_not_accelerated():
    # GH#6697 an object block compares with ==, which neither a dict lookup
    #  nor a binary search reproduces for keys and values of differing numpy
    #  widths, so object blocks keep the per-pair loop
    ser = pd.Series([1, 2, 3], dtype=object)
    assert ser._mgr.blocks[0]._replace_list_bulk([(1, 2)] * 8, inplace=False) is None

    # a bool key does match an object block, because 1 == True
    mapping = {True: 99, 2: 77, 3: 66, 4: 55, 5: 44, 6: 33, 7: 22, 8: 11}
    tm.assert_series_equal(ser.replace(mapping), pd.Series([99, 77, 66], dtype=object))

    # a numpy float32 in an object block equals the python float 0.1, even
    #  though the two do not hash alike
    ser = pd.Series([np.float32(0.1), np.float32(0.2)] * 50, dtype=object)
    mapping = {0.1 + i * 0.1: i for i in range(8)}
    tm.assert_series_equal(ser.replace(mapping), pd.Series([0, 1] * 50, dtype=object))


def test_replace_many_keys_bulk_falls_back_for_no_match():
    # GH#6697 every key being skipped means nothing can match, so the fast path
    #  is skipped and the per-pair loop runs unchanged
    ser = pd.Series([True, False, True])
    pairs = [(0, 1)] * 8  # GH#62048: an int key never matches a bool block
    assert ser._mgr.blocks[0]._replace_list_bulk(pairs, inplace=False) is None


def test_replace_many_keys_bulk_is_taken():
    # GH#6697 a result equal to the per-pair loop says nothing on its own: the
    #  whole point of the change is that the fast path keeps working, so assert
    #  the mechanism.  Disabling it here must turn this test red.
    ser = pd.Series(np.arange(400, dtype=np.int64))
    pairs = [(i, i + 1) for i in range(0, 400, 2)]
    assert ser._mgr.blocks[0]._replace_list_bulk(pairs, inplace=False) is not None
    # 2D values go through the same single pass
    df = pd.DataFrame({"a": np.arange(400), "b": np.arange(400) * 2})
    assert df._mgr.blocks[0]._replace_list_bulk(pairs, inplace=False) is not None


def test_replace_many_keys_bulk_scales_with_values_not_keys(monkeypatch):
    # GH#6697 the per-pair loop builds one full-length boolean mask per key, so
    #  its work grows with n_keys * n_values.  The single pass builds one
    #  sorted array of keys and one output array, so it does not.  This is the
    #  complexity claim the issue is about, so assert it directly rather than
    #  only checking the result.
    #
    #  The count is taken by wrapping ``mask_missing``, which is the per-key
    #  mask builder the fast path avoids calling.  Counting keeps this
    #  deterministic: a wall-clock ratio between two timings is not enough,
    #  because at a few thousand keys the fast path is dominated by fixed
    #  overhead and the ratio straddles any reasonable bound.
    from pandas.core.internals import blocks as blocks_module
    from pandas.core.internals.blocks import missing

    n = 10**4
    rng = np.random.default_rng(0)
    ser = pd.Series(rng.integers(0, 4, size=n, dtype=np.int64))

    def mask_missing_calls(n_keys, min_pairs):
        """How many per-key masks replace(mapping) builds."""
        monkeypatch.setattr(blocks_module, "_BULK_REPLACE_MIN_PAIRS", min_pairs)
        counter = [0]
        real = missing.mask_missing

        def counting(arr, value):
            counter[0] += 1
            return real(arr, value)

        monkeypatch.setattr(missing, "mask_missing", counting)
        try:
            ser.replace({i: i + 1 for i in range(n_keys)})
        finally:
            monkeypatch.setattr(missing, "mask_missing", real)
        return counter[0]

    n_keys = 2000
    per_pair = mask_missing_calls(n_keys, 10**9)
    bulk = mask_missing_calls(n_keys, 1)

    # the per-pair loop builds one full-length mask per key
    assert per_pair == n_keys
    # the single pass builds none
    assert bulk == 0


@pytest.mark.slow
def test_replace_many_keys_bulk_issue_shape():
    # GH#6697 the shape the issue reports: 974757 rows and 70k keys.  This is
    #  the test that fails on the per-pair loop and passes here, so it is what
    #  proves the optimisation is real rather than the result merely being
    #  right.
    n = 974_757
    n_keys = 70_000
    rng = np.random.default_rng(0)
    ser = pd.Series(rng.integers(0, n_keys * 4, size=n, dtype=np.int64))
    mapping = {i: i + 1 for i in range(n_keys)}

    tic = time.perf_counter()
    result = ser.replace(mapping)
    elapsed = time.perf_counter() - tic

    # a value the mapping does not cover is left alone
    assert result.iloc[0] == mapping.get(int(ser.iloc[0]), int(ser.iloc[0]))
    assert result.dtype == np.dtype("int64")
    assert (result.to_numpy() != ser.to_numpy()).sum() > 0

    # The per-pair loop needs one full-length mask per key, so at this shape it
    # takes minutes; the single pass does not.  The bound is the issue's own
    # scale rather than a microbenchmark, and it is what turns this test red if
    # the fast path ever stops being taken.
    assert elapsed < 10


def test_replace_many_keys_bulk_inplace(monkeypatch):
    # GH#6697 inplace must keep the same result and the same array identity
    from pandas.core.internals import blocks as blocks_module

    ser = pd.Series(np.arange(400, dtype=np.int64))
    mapping = {i: i + 1000 for i in range(0, 400, 2)}

    monkeypatch.setattr(blocks_module, "_BULK_REPLACE_MIN_PAIRS", 10**9)
    expected = ser.copy()
    expected.replace(mapping, inplace=True)

    monkeypatch.setattr(blocks_module, "_BULK_REPLACE_MIN_PAIRS", 1)
    result = ser.copy()
    values = result._mgr.blocks[0].values
    result.replace(mapping, inplace=True)

    tm.assert_series_equal(result, expected)
    # inplace replaces the values in place rather than swapping the array
    assert result._mgr.blocks[0].values is values
