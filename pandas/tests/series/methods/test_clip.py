from datetime import datetime

import numpy as np
import pytest

from pandas.errors import OutOfBoundsDatetime

import pandas as pd
import pandas._testing as tm


class TestSeriesClip:
    def test_clip(self, datetime_series):
        val = datetime_series.median()

        assert datetime_series.clip(lower=val).min() == val
        assert datetime_series.clip(upper=val).max() == val

        result = datetime_series.clip(-0.5, 0.5)
        expected = np.clip(datetime_series, -0.5, 0.5)
        tm.assert_series_equal(result, expected)
        assert isinstance(expected, pd.Series)

    def test_clip_types_and_nulls(self):
        sers = [
            pd.Series([np.nan, 1.0, 2.0, 3.0]),
            pd.Series([None, "a", "b", "c"]),
            pd.Series(pd.to_datetime([np.nan, 1, 2, 3], unit="D")),
        ]

        for s in sers:
            thresh = s[2]
            lower = s.clip(lower=thresh)
            upper = s.clip(upper=thresh)
            assert lower[pd.notna(lower)].min() == thresh
            assert upper[pd.notna(upper)].max() == thresh
            assert list(pd.isna(s)) == list(pd.isna(lower))
            assert list(pd.isna(s)) == list(pd.isna(upper))

    def test_series_clipping_with_na_values(self, any_numeric_ea_dtype):
        # Ensure that clipping method can handle NA values with out failing
        # GH#40581

        ser = pd.Series([pd.NA, 1.0, 3.0], dtype=any_numeric_ea_dtype)
        s_clipped_upper = ser.clip(upper=2.0)
        s_clipped_lower = ser.clip(lower=2.0)

        expected_upper = pd.Series([pd.NA, 1.0, 2.0], dtype=any_numeric_ea_dtype)
        expected_lower = pd.Series([pd.NA, 2.0, 3.0], dtype=any_numeric_ea_dtype)

        tm.assert_series_equal(s_clipped_upper, expected_upper)
        tm.assert_series_equal(s_clipped_lower, expected_lower)

    def test_clip_with_na_args(self):
        """Should process np.nan argument as None"""
        # GH#17276
        s = pd.Series([1, 2, 3])

        tm.assert_series_equal(s.clip(np.nan), pd.Series([1, 2, 3]))
        tm.assert_series_equal(s.clip(upper=np.nan, lower=np.nan), pd.Series([1, 2, 3]))

        # GH#19992

        res = s.clip(lower=[0, 4, np.nan])
        tm.assert_series_equal(res, pd.Series([1, 4, 3.0]))
        res = s.clip(upper=[1, np.nan, 1])
        tm.assert_series_equal(res, pd.Series([1, 2, 1.0]))

        # GH#40420
        s = pd.Series([1, 2, 3])
        result = s.clip(0, [np.nan, np.nan, np.nan])
        tm.assert_series_equal(s, result)

    def test_clip_against_series(self):
        # GH#6966

        s = pd.Series([1.0, 1.0, 4.0])

        lower = pd.Series([1.0, 2.0, 3.0])
        upper = pd.Series([1.5, 2.5, 3.5])

        tm.assert_series_equal(s.clip(lower, upper), pd.Series([1.0, 2.0, 3.5]))
        tm.assert_series_equal(s.clip(1.5, upper), pd.Series([1.5, 1.5, 3.5]))

    @pytest.mark.parametrize("inplace", [True, False])
    @pytest.mark.parametrize("upper", [[1, 2, 3], np.asarray([1, 2, 3])])
    def test_clip_against_list_like(self, inplace, upper):
        # GH#15390
        original = pd.Series([5, 6, 7])
        result = original.clip(upper=upper, inplace=inplace)
        expected = pd.Series([1, 2, 3])

        if inplace:
            assert result is original
        tm.assert_series_equal(result, expected, check_exact=True)

    def test_clip_with_datetimes(self):
        # GH#11838
        # naive and tz-aware datetimes

        t = pd.Timestamp("2015-12-01 09:30:30")
        s = pd.Series(
            [pd.Timestamp("2015-12-01 09:30:00"), pd.Timestamp("2015-12-01 09:31:00")]
        )
        result = s.clip(upper=t)
        expected = pd.Series(
            [pd.Timestamp("2015-12-01 09:30:00"), pd.Timestamp("2015-12-01 09:30:30")]
        )
        tm.assert_series_equal(result, expected)

        t = pd.Timestamp("2015-12-01 09:30:30", tz="America/New_York")
        s = pd.Series(
            [
                pd.Timestamp("2015-12-01 09:30:00", tz="America/New_York"),
                pd.Timestamp("2015-12-01 09:31:00", tz="America/New_York"),
            ]
        )
        result = s.clip(upper=t)
        expected = pd.Series(
            [
                pd.Timestamp("2015-12-01 09:30:00", tz="America/New_York"),
                pd.Timestamp("2015-12-01 09:30:30", tz="America/New_York"),
            ]
        )
        tm.assert_series_equal(result, expected)

    def test_clip_with_timestamps_and_oob_datetimes_object(self):
        # GH-42794
        ser = pd.Series([datetime(1, 1, 1), datetime(9999, 9, 9)], dtype=object)

        result = ser.clip(lower=pd.Timestamp.min, upper=pd.Timestamp.max)
        expected = pd.Series([pd.Timestamp.min, pd.Timestamp.max], dtype=object)

        tm.assert_series_equal(result, expected)

    def test_clip_with_timestamps_and_oob_datetimes_non_nano(self):
        # GH#56410
        dtype = "M8[us]"
        ser = pd.Series([datetime(1, 1, 1), datetime(9999, 9, 9)], dtype=dtype)

        msg = (
            r"Incompatible \(high-resolution\) value for dtype='datetime64\[us\]'. "
            "Explicitly cast before operating"
        )
        with pytest.raises(OutOfBoundsDatetime, match=msg):
            ser.clip(lower=pd.Timestamp.min, upper=pd.Timestamp.max)

        lower = pd.Timestamp.min.as_unit("us")
        upper = pd.Timestamp.max.as_unit("us")
        result = ser.clip(lower=lower, upper=upper)
        expected = pd.Series([lower, upper], dtype=dtype)

        tm.assert_series_equal(result, expected)

    def test_clip_with_scalar_array_lower(self):
        # GH#59053
        ser = pd.Series([-1, 2, 3])
        lower = np.array(0)
        result = ser.clip(lower=lower)
        expected = pd.Series([0, 2, 3])
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("bound", [1e-8, 1e-15])
    def test_clip_int_with_tiny_float_bound(self, bound):
        # GH#25066 clipping an int Series with a tiny float bound (1e-8 lands
        # exactly on the old downcast atol) must keep the float values, not
        # silently round them back to int
        ser = pd.Series([0, 1, 0, 1])
        result = ser.clip(bound, 1)
        expected = pd.Series([bound, 1.0, bound, 1.0])
        tm.assert_series_equal(result, expected)
        # the np.clip ufunc dispatches to Series.clip
        tm.assert_series_equal(np.clip(ser, bound, 1), expected)

    @pytest.mark.parametrize(
        "kwargs",
        [
            {"upper": -np.finfo(np.float64).tiny},
            {"upper": pd.Series([-np.finfo(np.float64).tiny])},
            {"upper": np.array([-1e300])},
            {"lower": pd.Series([0.1])},
        ],
    )
    def test_clip_inplace_bound_not_representable(self, kwargs):
        # GH#21476 in-place clip with a float64 bound that float32 cannot hold
        #  exactly must raise, not store a rounded value
        ser = pd.Series([0.0], dtype=np.float32)
        expected = ser.copy()
        with pytest.raises(TypeError, match="Invalid value"):
            ser.clip(**kwargs, inplace=True)
        tm.assert_series_equal(ser, expected)

        result = ser.clip(**kwargs)
        bound = np.asarray(next(iter(kwargs.values())), dtype=np.float64)
        tm.assert_series_equal(result, pd.Series(bound.reshape(1)))

    @pytest.mark.parametrize(
        "categories, lower, upper, expected",
        [
            (["a", "c", "b"], "c", "b", ["c", "c", "b"]),
            (["a", "c", "b"], "b", "c", ["c", "c", "b"]),
            ([3, 1, 2], 3, 1, [3, 1, 1]),
            ([3, 1, 2], 1, 3, [3, 1, 1]),
            (
                list(pd.to_datetime(["2020-01-03", "2020-01-01", "2020-01-02"])),
                pd.Timestamp("2020-01-03"),
                "2020-01-01",
                list(pd.to_datetime(["2020-01-03", "2020-01-01", "2020-01-01"])),
            ),
        ],
    )
    def test_clip_ordered_categorical(self, categories, lower, upper, expected):
        # GH#49217 the bounds are ordered by category position, not by value
        dtype = pd.CategoricalDtype(categories, ordered=True)
        ser = pd.Series(categories, dtype=dtype)
        result = ser.clip(lower, upper)
        tm.assert_series_equal(result, pd.Series(expected, dtype=dtype))

    def test_clip_ordered_categorical_bound_not_a_category(self):
        # GH#49217
        ser = pd.Series(
            ["a", "c", "b"], dtype=pd.CategoricalDtype(["a", "c", "b"], ordered=True)
        )
        with pytest.raises(TypeError, match="Invalid comparison"):
            ser.clip("c", "zzz")

    def test_clip_with_na_bound_datetimelike(self):
        # GH#44785
        ser = pd.Series([1.0, 1.0], dtype="datetime64[ns]")
        bound = pd.Series([None, 1.0], dtype="datetime64[ns]")
        tm.assert_series_equal(ser.clip(lower=bound), ser)
        tm.assert_series_equal(ser.clip(upper=bound), ser)

        dt = pd.Series(pd.date_range("2020-01-01", periods=3, tz="UTC"))
        dt_lower = pd.Series(
            [
                pd.Timestamp("2020-01-02", tz="UTC"),
                pd.NaT,
                pd.Timestamp("2020-01-05", tz="UTC"),
            ]
        )
        expected = pd.Series(
            [
                pd.Timestamp("2020-01-02", tz="UTC"),
                pd.Timestamp("2020-01-02", tz="UTC"),
                pd.Timestamp("2020-01-05", tz="UTC"),
            ]
        )
        tm.assert_series_equal(dt.clip(lower=dt_lower), expected)

        td = pd.Series(pd.to_timedelta([1, 5, 10], unit="D"))
        td_bound = pd.Series(pd.to_timedelta([3, None, 7], unit="D"))
        tm.assert_series_equal(
            td.clip(lower=td_bound),
            pd.Series(pd.to_timedelta([3, 5, 10], unit="D")),
        )
        tm.assert_series_equal(
            td.clip(upper=td_bound),
            pd.Series(pd.to_timedelta([1, 5, 7], unit="D")),
        )

    def test_clip_with_na_bound_nullable_int(self):
        # GH#44785
        ser = pd.Series([1, 5, pd.NA, 10], dtype="Int64")
        bound = pd.Series([3, pd.NA, 3, 7], dtype="Int64")
        tm.assert_series_equal(
            ser.clip(lower=bound),
            pd.Series([3, 5, pd.NA, 10], dtype="Int64"),
        )
        tm.assert_series_equal(
            ser.clip(upper=bound),
            pd.Series([1, 5, pd.NA, 7], dtype="Int64"),
        )
