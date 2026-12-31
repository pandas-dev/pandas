from datetime import datetime

import numpy as np
import pytest

from pandas.core.dtypes.cast import find_common_type
from pandas.core.dtypes.common import is_dtype_equal

import pandas as pd
import pandas._testing as tm


class TestDataFrameCombineFirst:
    def test_combine_first_mixed(self):
        a = pd.Series(["a", "b"], index=range(2))
        b = pd.Series(range(2), index=range(2))
        f = pd.DataFrame({"A": a, "B": b})

        a = pd.Series(["a", "b"], index=range(5, 7))
        b = pd.Series(range(2), index=range(5, 7))
        g = pd.DataFrame({"A": a, "B": b})

        exp = pd.DataFrame({"A": list("abab"), "B": [0, 1, 0, 1]}, index=[0, 1, 5, 6])
        combined = f.combine_first(g)
        tm.assert_frame_equal(combined, exp)

    def test_combine_first_disjoint(self, float_frame):
        head, tail = float_frame[:5], float_frame[5:]
        combined = head.combine_first(tail)
        reordered_frame = float_frame.reindex(combined.index)

        tm.assert_frame_equal(combined, reordered_frame)
        tm.assert_index_equal(combined.columns, float_frame.columns)
        tm.assert_series_equal(combined["A"], reordered_frame["A"])

        tm.assert_series_equal(combined["A"].reindex(head.index), head["A"])
        tm.assert_series_equal(combined["A"].reindex(tail.index), tail["A"])

    def test_combine_first_same_index(self, float_frame):
        fcopy = float_frame.copy()
        fcopy["A"] = 1
        del fcopy["C"]

        fcopy2 = float_frame.copy()
        fcopy2["B"] = 0
        del fcopy2["D"]

        combined = fcopy.combine_first(fcopy2)

        assert (combined["A"] == 1).all()
        tm.assert_series_equal(combined["B"], fcopy["B"])
        tm.assert_series_equal(combined["C"], fcopy2["C"])
        tm.assert_series_equal(combined["D"], fcopy["D"])

    def test_combine_first_overlap(self, float_frame):
        combined = float_frame[:5].combine_first(float_frame[5:])
        reordered_frame = float_frame.reindex(combined.index)
        head, tail = reordered_frame[:10].copy(), reordered_frame.copy()
        head["A"] = 1
        combined = head.combine_first(tail)
        assert (combined["A"][:10] == 1).all()

    def test_combine_first_reverse_overlap(self, float_frame):
        combined = float_frame[:5].combine_first(float_frame[5:])
        reordered_frame = float_frame.reindex(combined.index)
        head, tail = reordered_frame[:10].copy(), reordered_frame

        tail.iloc[:10, tail.columns.get_loc("A")] = 0
        combined = tail.combine_first(head)
        assert (combined["A"][:10] == 0).all()

    def test_combine_first_with_empty(self, float_frame):
        comb = float_frame.combine_first(pd.DataFrame())
        tm.assert_frame_equal(comb, float_frame)

        comb = pd.DataFrame().combine_first(float_frame)
        tm.assert_frame_equal(comb, float_frame.sort_index())

    def test_combine_first_with_new_index(self, float_frame):
        comb = float_frame.combine_first(pd.DataFrame(index=["faz", "boo"]))
        assert "faz" in comb.index

    def test_combine_first_column_union(self):
        # GH#2525
        df = pd.DataFrame({"a": [1]}, index=[datetime(2012, 1, 1)])
        df2 = pd.DataFrame(columns=["b"])
        result = df.combine_first(df2)
        assert "b" in result

    def test_combine_first_mixed_bug(self):
        idx = pd.Index(["a", "b", "c", "e"])
        ser1 = pd.Series([5.0, -9.0, 4.0, 100.0], index=idx)
        ser2 = pd.Series(["a", "b", "c", "e"], index=idx)
        ser3 = pd.Series([12, 4, 5, 97], index=idx)

        frame1 = pd.DataFrame({"col0": ser1, "col2": ser2, "col3": ser3})

        idx = pd.Index(["a", "b", "c", "f"])
        ser1 = pd.Series([5.0, -9.0, 4.0, 100.0], index=idx)
        ser2 = pd.Series(["a", "b", "c", "f"], index=idx)
        ser3 = pd.Series([12, 4, 5, 97], index=idx)

        frame2 = pd.DataFrame({"col1": ser1, "col2": ser2, "col5": ser3})

        combined = frame1.combine_first(frame2)
        expected = pd.DataFrame(
            {
                "col0": [5.0, -9.0, 4.0, 100.0, np.nan],
                "col2": ["a", "b", "c", "e", "f"],
                "col3": [12.0, 4.0, 5.0, 97.0, np.nan],
                "col1": [5.0, -9.0, 4.0, np.nan, 100.0],
                "col5": [12.0, 4.0, 5.0, np.nan, 97.0],
            },
            index=["a", "b", "c", "e", "f"],
        )
        tm.assert_frame_equal(combined, expected, check_exact=True)

    def test_combine_first_same_as_in_update(self):
        # gh 3016 (same as in update)
        df = pd.DataFrame(
            [[1.0, 2.0, False, True], [4.0, 5.0, True, False]],
            columns=["A", "B", "bool1", "bool2"],
        )

        other = pd.DataFrame([[45, 45]], index=[0], columns=["A", "B"])
        result = df.combine_first(other)
        tm.assert_frame_equal(result, df)

        df.loc[0, "A"] = np.nan
        result = df.combine_first(other)
        df.loc[0, "A"] = 45
        tm.assert_frame_equal(result, df)

    def test_combine_first_doc_example(self):
        # doc example
        df1 = pd.DataFrame(
            {"A": [1.0, np.nan, 3.0, 5.0, np.nan], "B": [np.nan, 2.0, 3.0, np.nan, 6.0]}
        )

        df2 = pd.DataFrame(
            {
                "A": [5.0, 2.0, 4.0, np.nan, 3.0, 7.0],
                "B": [np.nan, np.nan, 3.0, 4.0, 6.0, 8.0],
            }
        )

        result = df1.combine_first(df2)
        expected = pd.DataFrame(
            {"A": [1, 2, 3, 5, 3, 7.0], "B": [np.nan, 2, 3, 4, 6, 8]}
        )
        tm.assert_frame_equal(result, expected)

    def test_combine_first_return_obj_type_with_bools(self):
        # GH3552

        df1 = pd.DataFrame(
            [[np.nan, 3.0, True], [-4.6, np.nan, True], [np.nan, 7.0, False]]
        )
        df2 = pd.DataFrame([[-42.6, np.nan, True], [-5.0, 1.6, False]], index=[1, 2])

        expected = pd.Series([True, True, False], name=2, dtype=bool)

        result_12 = df1.combine_first(df2)[2]
        tm.assert_series_equal(result_12, expected)

        result_21 = df2.combine_first(df1)[2]
        tm.assert_series_equal(result_21, expected)

    @pytest.mark.parametrize(
        "data1, data2, data_expected",
        (
            (
                [datetime(2000, 1, 1), datetime(2000, 1, 2), datetime(2000, 1, 3)],
                [pd.NaT, pd.NaT, pd.NaT],
                [datetime(2000, 1, 1), datetime(2000, 1, 2), datetime(2000, 1, 3)],
            ),
            (
                [pd.NaT, pd.NaT, pd.NaT],
                [datetime(2000, 1, 1), datetime(2000, 1, 2), datetime(2000, 1, 3)],
                [datetime(2000, 1, 1), datetime(2000, 1, 2), datetime(2000, 1, 3)],
            ),
            (
                [datetime(2000, 1, 2), pd.NaT, pd.NaT],
                [datetime(2000, 1, 1), datetime(2000, 1, 2), datetime(2000, 1, 3)],
                [datetime(2000, 1, 2), datetime(2000, 1, 2), datetime(2000, 1, 3)],
            ),
            (
                [datetime(2000, 1, 1), datetime(2000, 1, 2), datetime(2000, 1, 3)],
                [datetime(2000, 1, 2), pd.NaT, pd.NaT],
                [datetime(2000, 1, 1), datetime(2000, 1, 2), datetime(2000, 1, 3)],
            ),
        ),
    )
    def test_combine_first_convert_datatime_correctly(
        self, data1, data2, data_expected
    ):
        # GH 3593

        df1, df2 = pd.DataFrame({"a": data1}), pd.DataFrame({"a": data2})
        result = df1.combine_first(df2)
        expected = pd.DataFrame({"a": data_expected})
        tm.assert_frame_equal(result, expected)

    def test_combine_first_align_nan(self):
        # GH 7509 (not fixed)
        ts = pd.Timestamp("2011-01-01").as_unit("s")
        dfa = pd.DataFrame([[ts, 2]], columns=["a", "b"])
        dfb = pd.DataFrame([[4], [5]], columns=["b"])
        assert dfa["a"].dtype == "datetime64[s]"
        assert dfa["b"].dtype == "int64"

        res = dfa.combine_first(dfb)
        exp = pd.DataFrame(
            {"a": [ts, pd.NaT], "b": [2, 5]},
            columns=["a", "b"],
        )
        tm.assert_frame_equal(res, exp)
        assert res["a"].dtype == "datetime64[s]"
        # TODO: this must be int64
        assert res["b"].dtype == "int64"

        res = dfa.iloc[:0].combine_first(dfb)
        exp = pd.DataFrame({"a": [np.nan, np.nan], "b": [4, 5]}, columns=["a", "b"])
        tm.assert_frame_equal(res, exp)
        # TODO: this must be datetime64
        assert res["a"].dtype == "float64"
        # TODO: this must be int64
        assert res["b"].dtype == "int64"

    def test_combine_first_timezone(self, unit):
        # see gh-7630
        data1 = pd.to_datetime("20100101 01:01").tz_localize("UTC").as_unit(unit)
        df1 = pd.DataFrame(
            columns=["UTCdatetime", "abc"],
            data=data1,
            index=pd.date_range("20140627", periods=1, unit=unit),
        )
        data2 = pd.to_datetime("20121212 12:12").tz_localize("UTC").as_unit(unit)
        df2 = pd.DataFrame(
            columns=["UTCdatetime", "xyz"],
            data=data2,
            index=pd.date_range("20140628", periods=1, unit=unit),
        )
        res = df2[["UTCdatetime"]].combine_first(df1)
        exp = pd.DataFrame(
            {
                "UTCdatetime": [
                    pd.Timestamp("2010-01-01 01:01", tz="UTC"),
                    pd.Timestamp("2012-12-12 12:12", tz="UTC"),
                ],
                "abc": [pd.Timestamp("2010-01-01 01:01:00", tz="UTC"), pd.NaT],
            },
            columns=["UTCdatetime", "abc"],
            index=pd.date_range("20140627", periods=2, freq="D", unit=unit),
            dtype=f"datetime64[{unit}, UTC]",
        )
        assert res["UTCdatetime"].dtype == f"datetime64[{unit}, UTC]"
        assert res["abc"].dtype == f"datetime64[{unit}, UTC]"

        tm.assert_frame_equal(res, exp)

    def test_combine_first_timezone2(self, unit):
        # see gh-10567
        dts1 = pd.date_range("2015-01-01", "2015-01-05", tz="UTC", unit=unit)
        df1 = pd.DataFrame({"DATE": dts1})
        dts2 = pd.date_range("2015-01-03", "2015-01-05", tz="UTC", unit=unit)
        df2 = pd.DataFrame({"DATE": dts2})

        res = df1.combine_first(df2)
        tm.assert_frame_equal(res, df1)
        assert res["DATE"].dtype == f"datetime64[{unit}, UTC]"

    def test_combine_first_timezone3(self, unit):
        dts1 = pd.DatetimeIndex(
            ["2011-01-01", "NaT", "2011-01-03", "2011-01-04"], tz="America/New_York"
        ).as_unit(unit)
        df1 = pd.DataFrame({"DATE": dts1}, index=[1, 3, 5, 7])
        dts2 = pd.DatetimeIndex(
            ["2012-01-01", "2012-01-02", "2012-01-03"], tz="America/New_York"
        ).as_unit(unit)
        df2 = pd.DataFrame({"DATE": dts2}, index=[2, 4, 5])

        res = df1.combine_first(df2)
        exp_dts = pd.DatetimeIndex(
            [
                "2011-01-01",
                "2012-01-01",
                "NaT",
                "2012-01-02",
                "2011-01-03",
                "2011-01-04",
            ],
            tz="America/New_York",
        ).as_unit(unit)
        exp = pd.DataFrame({"DATE": exp_dts}, index=[1, 2, 3, 4, 5, 7])
        tm.assert_frame_equal(res, exp)

    def test_combine_first_timezone4(self, unit):
        # different tz
        dts1 = pd.date_range(
            "2015-01-01", "2015-01-05", tz="America/New_York", unit=unit
        )
        df1 = pd.DataFrame({"DATE": dts1})
        dts2 = pd.date_range("2015-01-03", "2015-01-05", unit=unit)
        df2 = pd.DataFrame({"DATE": dts2})

        # if df1 doesn't have NaN, keep its dtype
        res = df1.combine_first(df2)
        tm.assert_frame_equal(res, df1)
        assert res["DATE"].dtype == f"datetime64[{unit}, America/New_York]"

    def test_combine_first_timezone5(self, unit):
        dts1 = pd.date_range(
            "2015-01-01", "2015-01-02", tz="America/New_York", unit=unit
        )
        df1 = pd.DataFrame({"DATE": dts1})
        dts2 = pd.date_range("2015-01-01", "2015-01-03", unit=unit)
        df2 = pd.DataFrame({"DATE": dts2})

        res = df1.combine_first(df2)
        exp_dts = [
            pd.Timestamp("2015-01-01", tz="America/New_York"),
            pd.Timestamp("2015-01-02", tz="America/New_York"),
            pd.Timestamp("2015-01-03"),
        ]
        exp = pd.DataFrame({"DATE": exp_dts})
        tm.assert_frame_equal(res, exp)
        assert res["DATE"].dtype == "object"

    def test_combine_first_timedelta(self):
        data1 = pd.TimedeltaIndex(["1 day", "NaT", "3 day", "4day"])
        df1 = pd.DataFrame({"TD": data1}, index=[1, 3, 5, 7])
        data2 = pd.TimedeltaIndex(["10 day", "11 day", "12 day"])
        df2 = pd.DataFrame({"TD": data2}, index=[2, 4, 5])

        res = df1.combine_first(df2)
        exp_dts = pd.TimedeltaIndex(
            ["1 day", "10 day", "NaT", "11 day", "3 day", "4 day"]
        )
        exp = pd.DataFrame({"TD": exp_dts}, index=[1, 2, 3, 4, 5, 7])
        tm.assert_frame_equal(res, exp)
        assert res["TD"].dtype == "timedelta64[us]"

    def test_combine_first_period(self):
        data1 = pd.PeriodIndex(["2011-01", "NaT", "2011-03", "2011-04"], freq="M")
        df1 = pd.DataFrame({"P": data1}, index=[1, 3, 5, 7])
        data2 = pd.PeriodIndex(["2012-01-01", "2012-02", "2012-03"], freq="M")
        df2 = pd.DataFrame({"P": data2}, index=[2, 4, 5])

        res = df1.combine_first(df2)
        exp_dts = pd.PeriodIndex(
            ["2011-01", "2012-01", "NaT", "2012-02", "2011-03", "2011-04"], freq="M"
        )
        exp = pd.DataFrame({"P": exp_dts}, index=[1, 2, 3, 4, 5, 7])
        tm.assert_frame_equal(res, exp)
        assert res["P"].dtype == data1.dtype

        # different freq
        dts2 = pd.PeriodIndex(["2012-01-01", "2012-01-02", "2012-01-03"], freq="D")
        df2 = pd.DataFrame({"P": dts2}, index=[2, 4, 5])

        res = df1.combine_first(df2)
        exp_dts = [
            pd.Period("2011-01", freq="M"),
            pd.Period("2012-01-01", freq="D"),
            pd.NaT,
            pd.Period("2012-01-02", freq="D"),
            pd.Period("2011-03", freq="M"),
            pd.Period("2011-04", freq="M"),
        ]
        exp = pd.DataFrame({"P": exp_dts}, index=[1, 2, 3, 4, 5, 7])
        tm.assert_frame_equal(res, exp)
        assert res["P"].dtype == "object"

    def test_combine_first_int(self):
        # GH14687 - integer series that do no align exactly

        df1 = pd.DataFrame({"a": [0, 1, 3, 5]}, dtype="int64")
        df2 = pd.DataFrame({"a": [1, 4]}, dtype="int64")

        result_12 = df1.combine_first(df2)
        expected_12 = pd.DataFrame({"a": [0, 1, 3, 5]})
        tm.assert_frame_equal(result_12, expected_12)

        result_21 = df2.combine_first(df1)
        expected_21 = pd.DataFrame({"a": [1, 4, 3, 5]})
        tm.assert_frame_equal(result_21, expected_21)

    @pytest.mark.parametrize("val", [1, 1.0])
    def test_combine_first_with_asymmetric_other(self, val):
        # see gh-20699
        df1 = pd.DataFrame({"isNum": [val]})
        df2 = pd.DataFrame({"isBool": [True]})

        res = df1.combine_first(df2)
        exp = pd.DataFrame({"isNum": [val], "isBool": [True]})

        tm.assert_frame_equal(res, exp)

    def test_combine_first_string_dtype_only_na(self, nullable_string_dtype):
        # GH: 37519
        df = pd.DataFrame(
            {"a": ["962", "85"], "b": [pd.NA] * 2}, dtype=nullable_string_dtype
        )
        df2 = pd.DataFrame({"a": ["85"], "b": [pd.NA]}, dtype=nullable_string_dtype)
        df = df.set_index(["a", "b"])
        df2 = df2.set_index(["a", "b"])
        result = df.combine_first(df2)
        expected = pd.DataFrame(
            {"a": ["962", "85"], "b": [pd.NA] * 2}, dtype=nullable_string_dtype
        ).set_index(["a", "b"])
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "wide_val, dtype",
        (
            (1666880195890293744, "int64"),
            (2**64 - 2, "uint64"),
            (1666880195890293744, "UInt64"),
            (-1666880195890293744, "Int64"),
        ),
    )
    def test_combine_first_preserve_precision(self, wide_val, dtype):
        # GH#60128
        df1 = pd.DataFrame({"A": [wide_val, 5]}, dtype=dtype)
        df2 = pd.DataFrame({"A": [6, 7, wide_val]}, dtype=dtype)
        result = df1.combine_first(df2)
        expected = pd.DataFrame({"A": [wide_val, 5, wide_val]}, dtype=dtype)
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("dtype", ["int64", "uint64"])
    def test_combine_first_shorter_other(self, dtype):
        # GH#60128
        df = pd.DataFrame({"A": [2**53, 2**53 + 1]}, dtype=dtype)
        result = df.combine_first(df.iloc[:1])
        tm.assert_frame_equal(result, df, check_exact=True)

    def test_combine_first_wide_integer_on_right(self):
        # GH#60128
        n = 2**53
        left = pd.DataFrame({"A": [20, 10]}, index=[2, 0], dtype="int32")
        right = pd.DataFrame({"A": [n + 3, 99, n + 1]}, index=[3, 2, 1], dtype="int64")

        result = left.combine_first(right)

        expected = pd.DataFrame(
            {"A": [10, n + 1, 20, n + 3]}, index=[0, 1, 2, 3], dtype="int64"
        )
        tm.assert_frame_equal(result, expected, check_exact=True)

    def test_combine_first_integer_duplicate_index(self):
        # GH#60128
        df = pd.DataFrame(
            {"A": [2**53 + 1, -(2**53 + 1)], "B": [1.0, np.nan]}, index=[1, 1]
        )
        other = pd.DataFrame({"A": [0, 2**63 - 1], "B": [2.0, 3.0]}, index=[1, 0])
        result = df.combine_first(other)
        expected = pd.DataFrame(
            {"A": [2**63 - 1, 2**53 + 1, -(2**53 + 1)], "B": [3.0, 1.0, 2.0]},
            index=[0, 1, 1],
        )
        tm.assert_frame_equal(result, expected, check_exact=True)

    def test_combine_first_integer_disallow_duplicate_labels(self):
        # GH#60128
        df = pd.DataFrame({"A": [1, 2]}, index=[1, 1])
        other = pd.DataFrame({"A": [3]}, index=[1]).set_flags(
            allows_duplicate_labels=False
        )
        with pytest.raises(pd.errors.DuplicateLabelError, match="Index has duplicates"):
            df.combine_first(other)

    def test_combine_first_integer_duplicate_columns(self):
        # GH#60128
        df = pd.DataFrame({"A": [2**53 + 1]})
        other = pd.DataFrame([[2**53 + 2, 2**53 + 3]], index=[1], columns=["A", "A"])
        result = df.combine_first(other)
        expected = pd.DataFrame(
            [[2**53 + 1, 2**53 + 1], [2**53 + 2, 2**53 + 3]], columns=["A", "A"]
        )
        tm.assert_frame_equal(result, expected, check_exact=True)

    def test_combine_first_non_unique_columns(self):
        # GH#29135
        df1 = pd.DataFrame([[1, np.nan], [3, 4]], columns=["P", "Q"], index=["A", "B"])
        df2 = pd.DataFrame(
            [[5, 6, 7], [8, 9, np.nan]], columns=["P", "Q", "Q"], index=["A", "B"]
        )
        result = df1.combine_first(df2)
        expected = pd.DataFrame(
            [[1, 6.0, 7.0], [3, 4.0, 4.0]], index=["A", "B"], columns=["P", "Q", "Q"]
        )
        tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "scalar1, scalar2",
    [
        (datetime(2020, 1, 1), datetime(2020, 1, 2)),
        (pd.Period("2020-01-01", "D"), pd.Period("2020-01-02", "D")),
        (pd.Timedelta("89 days"), pd.Timedelta("60 min")),
        (pd.Interval(left=0, right=1), pd.Interval(left=2, right=3, closed="left")),
    ],
)
def test_combine_first_timestamp_bug(scalar1, scalar2, nulls_fixture):
    # GH28481
    na_value = nulls_fixture

    frame = pd.DataFrame([[na_value, na_value]], columns=["a", "b"])
    other = pd.DataFrame([[scalar1, scalar2]], columns=["b", "c"])

    common_dtype = find_common_type([frame.dtypes["b"], other.dtypes["b"]])

    if (
        is_dtype_equal(common_dtype, "object")
        or frame.dtypes["b"] == other.dtypes["b"]
        or frame.dtypes["b"].kind == frame.dtypes["b"].kind == "M"
    ):
        val = scalar1
    else:
        val = na_value

    result = frame.combine_first(other)

    expected = pd.DataFrame([[na_value, val, scalar2]], columns=["a", "b", "c"])

    expected["b"] = expected["b"].astype(common_dtype)

    tm.assert_frame_equal(result, expected)


def test_combine_first_timestamp_bug_NaT():
    # GH28481
    frame = pd.DataFrame([[pd.NaT, pd.NaT]], columns=["a", "b"])
    other = pd.DataFrame(
        [[datetime(2020, 1, 1), datetime(2020, 1, 2)]], columns=["b", "c"]
    )

    result = frame.combine_first(other)
    expected = pd.DataFrame(
        [[pd.NaT, datetime(2020, 1, 1), datetime(2020, 1, 2)]], columns=["a", "b", "c"]
    )

    tm.assert_frame_equal(result, expected)


def test_combine_first_with_nan_multiindex():
    # gh-36562

    mi1 = pd.MultiIndex.from_arrays(
        [["b", "b", "c", "a", "b", np.nan], [1, 2, 3, 4, 5, 6]], names=["a", "b"]
    )
    df = pd.DataFrame({"c": [1, 1, 1, 1, 1, 1]}, index=mi1)
    mi2 = pd.MultiIndex.from_arrays(
        [["a", "b", "c", "a", "b", "d"], [1, 1, 1, 1, 1, 1]], names=["a", "b"]
    )
    s = pd.Series([1, 2, 3, 4, 5, 6], index=mi2)
    res = df.combine_first(pd.DataFrame({"d": s}))
    mi_expected = pd.MultiIndex.from_arrays(
        [
            ["a", "a", "a", "b", "b", "b", "b", "c", "c", "d", np.nan],
            [1, 1, 4, 1, 1, 2, 5, 1, 3, 1, 6],
        ],
        names=["a", "b"],
    )
    expected = pd.DataFrame(
        {
            "c": [np.nan, np.nan, 1, 1, 1, 1, 1, np.nan, 1, np.nan, 1],
            "d": [1.0, 4.0, np.nan, 2.0, 5.0, np.nan, np.nan, 3.0, np.nan, 6.0, np.nan],
        },
        index=mi_expected,
    )
    tm.assert_frame_equal(res, expected)


def test_combine_preserve_dtypes():
    # GH7509
    a_column = pd.Series(["a", "b"], index=range(2))
    b_column = pd.Series(range(2), index=range(2))
    df1 = pd.DataFrame({"A": a_column, "B": b_column})

    c_column = pd.Series(["a", "b"], index=range(5, 7))
    b_column = pd.Series(range(-1, 1), index=range(5, 7))
    df2 = pd.DataFrame({"B": b_column, "C": c_column})

    expected = pd.DataFrame(
        {
            "A": ["a", "b", np.nan, np.nan],
            "B": [0, 1, -1, 0],
            "C": [np.nan, np.nan, "a", "b"],
        },
        index=[0, 1, 5, 6],
    )
    combined = df1.combine_first(df2)
    tm.assert_frame_equal(combined, expected)


def test_combine_first_duplicates_rows_for_nan_index_values():
    # GH39881
    df1 = pd.DataFrame(
        {"x": [9, 10, 11]},
        index=pd.MultiIndex.from_arrays([[1, 2, 3], [np.nan, 5, 6]], names=["a", "b"]),
    )

    df2 = pd.DataFrame(
        {"y": [12, 13, 14]},
        index=pd.MultiIndex.from_arrays([[1, 2, 4], [np.nan, 5, 7]], names=["a", "b"]),
    )

    expected = pd.DataFrame(
        {
            "x": [9.0, 10.0, 11.0, np.nan],
            "y": [12.0, 13.0, np.nan, 14.0],
        },
        index=pd.MultiIndex.from_arrays(
            [[1, 2, 3, 4], [np.nan, 5, 6, 7]], names=["a", "b"]
        ),
    )
    combined = df1.combine_first(df2)
    tm.assert_frame_equal(combined, expected)


def test_combine_first_int64_not_cast_to_float64():
    # GH 28613
    df_1 = pd.DataFrame({"A": [1, 2, 3], "B": [4, 5, 6]})
    df_2 = pd.DataFrame({"A": [1, 20, 30], "B": [40, 50, 60], "C": [12, 34, 65]})
    result = df_1.combine_first(df_2)
    expected = pd.DataFrame({"A": [1, 2, 3], "B": [4, 5, 6], "C": [12, 34, 65]})
    tm.assert_frame_equal(result, expected)


def test_midx_losing_dtype():
    # GH#49830
    midx = pd.MultiIndex.from_arrays([[0, 0], [np.nan, np.nan]])
    midx2 = pd.MultiIndex.from_arrays([[1, 1], [np.nan, np.nan]])
    df1 = pd.DataFrame({"a": [None, 4]}, index=midx)
    df2 = pd.DataFrame({"a": [3, 3]}, index=midx2)
    result = df1.combine_first(df2)
    expected_midx = pd.MultiIndex.from_arrays(
        [[0, 0, 1, 1], [np.nan, np.nan, np.nan, np.nan]]
    )
    expected = pd.DataFrame({"a": [np.nan, 4, 3, 3]}, index=expected_midx)
    tm.assert_frame_equal(result, expected)


def test_combine_first_empty_columns():
    left = pd.DataFrame(columns=["a", "b"])
    right = pd.DataFrame(columns=["a", "c"])
    result = left.combine_first(right)
    expected = pd.DataFrame(columns=["a", "b", "c"])
    tm.assert_frame_equal(result, expected)


def test_combine_first_preserve_column_order():
    # GH#60427
    df1 = pd.DataFrame({"B": [1, 2, 3], "A": [4, None, 6]})
    df2 = pd.DataFrame({"A": [5]}, index=[1])

    result = df1.combine_first(df2)
    expected = pd.DataFrame({"B": [1, 2, 3], "A": [4.0, 5.0, 6.0]})
    tm.assert_frame_equal(result, expected)
