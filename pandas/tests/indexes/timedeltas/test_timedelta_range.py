import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm

from pandas.tseries.offsets import (
    Day,
    Second,
)


class TestTimedeltas:
    def test_timedelta_range_unit(self):
        # GH#49824
        tdi = pd.timedelta_range("0 Days", periods=10, freq="100000D", unit="s")
        exp_arr = (np.arange(10, dtype="i8") * 100_000).view("m8[D]").astype("m8[s]")
        tm.assert_numpy_array_equal(tdi.to_numpy(), exp_arr)

    def test_timedelta_range(self):
        expected = (
            pd.to_timedelta(np.arange(5), unit="D").as_unit("us")._with_freq("infer")
        )
        result = pd.timedelta_range("0 days", periods=5, freq="D")
        tm.assert_index_equal(result, expected)

        expected = (
            pd.to_timedelta(np.arange(11), unit="D").as_unit("us")._with_freq("infer")
        )
        result = pd.timedelta_range("0 days", "10 days", freq="D")
        tm.assert_index_equal(result, expected)

        expected = (
            pd.to_timedelta(np.arange(5), unit="D").as_unit("us") + Second(2) + Day()
        )._with_freq("infer")
        result = pd.timedelta_range("1 days, 00:00:02", "5 days, 00:00:02", freq="D")
        tm.assert_index_equal(result, expected)

        expected = (
            pd.to_timedelta([1, 3, 5, 7, 9], unit="D").as_unit("us") + Second(2)
        )._with_freq("infer")
        result = pd.timedelta_range("1 days, 00:00:02", periods=5, freq="2D")
        tm.assert_index_equal(result, expected)

        expected = (
            pd.to_timedelta(np.arange(50), unit="min").as_unit("us") * 30
        )._with_freq("infer")
        result = pd.timedelta_range("0 days", freq="30min", periods=50)
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize("depr_unit, unit", [("H", "hour"), ("S", "second")])
    def test_timedelta_units_H_S_deprecated(self, depr_unit, unit):
        # GH#52536
        depr_msg = (
            f"'{depr_unit}' is deprecated and will be removed in a future version."
        )
        expected = pd.to_timedelta(np.arange(5), unit=unit)
        with tm.assert_produces_warning(Pandas4Warning, match=depr_msg):
            result = pd.to_timedelta(np.arange(5), unit=depr_unit)
            tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize("unit", ["T", "t", "L", "l", "U", "u", "N", "n"])
    def test_timedelta_unit_T_L_U_N_raises(self, unit):
        msg = f"invalid unit abbreviation: {unit}"

        with pytest.raises(ValueError, match=msg):
            pd.to_timedelta(np.arange(5), unit=unit)

    @pytest.mark.parametrize(
        "periods, freq", [(3, "2D"), (5, "D"), (6, "19h12min"), (7, "16h"), (9, "12h")]
    )
    def test_linspace_behavior(self, periods, freq):
        # GH 20976
        result = pd.timedelta_range(start="0 days", end="4 days", periods=periods)
        expected = pd.timedelta_range(start="0 days", end="4 days", freq=freq)
        tm.assert_index_equal(result, expected, check_freq=False)

    def test_timedelta_range_H_raises(self):
        # GH#52536
        msg = "Invalid frequency: H"

        with pytest.raises(ValueError, match=msg):
            pd.timedelta_range(start="0 days", end="4 days", freq="19H12min")

    def test_timedelta_range_T_raises(self):
        msg = "Invalid frequency: T"

        with pytest.raises(ValueError, match=msg):
            pd.timedelta_range(start="0 days", end="4 days", freq="19h12T")

    def test_errors(self):
        # not enough params
        msg = (
            "Of the four parameters: start, end, periods, and freq, "
            "exactly three must be specified"
        )
        with pytest.raises(ValueError, match=msg):
            pd.timedelta_range(start="0 days")

        with pytest.raises(ValueError, match=msg):
            pd.timedelta_range(end="5 days")

        with pytest.raises(ValueError, match=msg):
            pd.timedelta_range(periods=2)

        with pytest.raises(ValueError, match=msg):
            pd.timedelta_range()

        # too many params
        with pytest.raises(ValueError, match=msg):
            pd.timedelta_range(start="0 days", end="5 days", periods=10, freq="h")

    @pytest.mark.parametrize(
        "start, end, freq, expected_periods",
        [
            ("1D", "10D", "2D", (10 - 1) // 2 + 1),
            ("2D", "30D", "3D", (30 - 2) // 3 + 1),
            ("2s", "50s", "5s", (50 - 2) // 5 + 1),
            # tests that worked before GH 33498:
            ("4D", "16D", "3D", (16 - 4) // 3 + 1),
            ("8D", "16D", "40s", (16 * 3600 * 24 - 8 * 3600 * 24) // 40 + 1),
        ],
    )
    def test_timedelta_range_freq_divide_end(self, start, end, freq, expected_periods):
        # GH 33498 only the cases where `(end % freq) == 0` used to fail
        res = pd.timedelta_range(start=start, end=end, freq=freq)
        assert pd.Timedelta(start) == res[0]
        assert pd.Timedelta(end) >= res[-1]
        assert len(res) == expected_periods

    @pytest.mark.parametrize(
        "inclusive, expected",
        [
            ("both", [1, 2, 3, 4]),
            ("neither", [2, 3]),
            ("left", [1, 2, 3]),
            ("right", [2, 3, 4]),
        ],
    )
    def test_timedelta_range_inclusive(self, inclusive, expected):
        # GH#40245
        result = pd.timedelta_range("1D", "4D", freq="D", inclusive=inclusive)
        expected = pd.TimedeltaIndex(
            pd.to_timedelta(expected, unit="D").as_unit("us"), freq="D"
        )
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize("end", ["4D 12h", "1D"])
    @pytest.mark.parametrize("periods", [None, 1, 4])
    def test_timedelta_range_inclusive_matches_date_range(
        self, inclusive_endpoints_fixture, end, periods
    ):
        # GH#40245 "4D 12h" is off the daily grid, so inclusive="left" must
        #  keep "4D"; with periods the values are linearly spaced instead.
        freq = "D" if periods is None else None
        result = pd.timedelta_range(
            "1D", end, periods, freq, inclusive=inclusive_endpoints_fixture
        )
        ts = pd.Timestamp("2000-01-01")
        expected = pd.date_range(
            ts + pd.Timedelta("1D"),
            ts + pd.Timedelta(end),
            periods,
            freq,
            inclusive=inclusive_endpoints_fixture,
        )
        tm.assert_index_equal(result + ts, expected)

    @pytest.mark.parametrize(
        "inclusive, expected",
        [
            ("both", ["1D"] * 3),
            ("left", ["1D"]),
            ("right", ["1D"]),
            ("neither", ["1D"]),
        ],
    )
    def test_timedelta_range_start_equal_end_periods(self, inclusive, expected):
        # GH#40245 with start == end both ends are dropped unless inclusive="both",
        #  as in date_range
        result = pd.timedelta_range("1D", "1D", periods=3, inclusive=inclusive)
        expected = pd.to_timedelta(expected).as_unit("us")
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize(
        "start, end, inclusive, expected_len",
        [
            ("1D", "300D 7ns", "left", 1),
            ("1D", "300D 7ns", "neither", 0),
            ("300D 7ns", "301D", "right", 1),
        ],
    )
    def test_timedelta_range_inclusive_linspace_rounding(
        self, start, end, inclusive, expected_len
    ):
        # GH#40245 an excluded endpoint must be dropped when end - start > 2**53
        result = pd.timedelta_range(
            start, end, periods=2, inclusive=inclusive, unit="ns"
        )
        assert len(result) == expected_len

    def test_timedelta_range_linspace_exact_far_from_zero(self):
        # GH#72490 values beyond 2**53 ns must not lose precision
        start = pd.Timedelta(days=1000) + pd.Timedelta(1, unit="ns")
        result = pd.timedelta_range(
            start, start + pd.Timedelta(14, unit="ns"), periods=3, unit="ns"
        )
        expected = pd.TimedeltaIndex(
            [start + pd.Timedelta(n, unit="ns") for n in [0, 7, 14]]
        ).as_unit("ns")
        tm.assert_index_equal(result, expected)

    def test_timedelta_range_linspace_exact(self):
        # GH#73211
        result = pd.timedelta_range("0D", "366D", periods=15, unit="ns")
        span = pd.Timedelta("366D").as_unit("ns")._value
        expected = pd.to_timedelta([span * i // 14 for i in range(15)], unit="ns")
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize("sign", [1, -1])
    def test_timedelta_range_linspace_span_exceeds_int64(self, sign):
        # end - start does not fit in int64
        start = pd.Timedelta(days=-60000 * sign)
        result = pd.timedelta_range(start, -start, periods=3, unit="ns")
        expected = pd.TimedeltaIndex([start, pd.Timedelta(0), -start]).as_unit("ns")
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize(
        "closed, inclusive", [(None, "both"), ("left", "left"), ("right", "right")]
    )
    def test_timedelta_range_closed_deprecated(self, closed, inclusive):
        # GH#40245
        expected = pd.timedelta_range("1D", "4D", inclusive=inclusive)
        msg = "The 'closed' keyword in timedelta_range is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.timedelta_range("1D", "4D", closed=closed)
        tm.assert_index_equal(result, expected)

        # closed can still be passed positionally
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = pd.timedelta_range("1D", "4D", None, None, None, closed)
        tm.assert_index_equal(result, expected)

    def test_timedelta_range_closed_and_inclusive_raises(self):
        # GH#40245
        msg = "Cannot pass both 'closed' and 'inclusive'"
        with pytest.raises(TypeError, match=msg):
            pd.timedelta_range("1D", "4D", closed="left", inclusive="left")

    def test_timedelta_range_invalid_closed_raises(self):
        msg = "Closed has to be either 'left', 'right' or None"
        with pytest.raises(ValueError, match=msg):
            pd.timedelta_range("1D", "4D", closed="both")

    def test_timedelta_range_infer_freq(self):
        # https://github.com/pandas-dev/pandas/issues/35897
        result = pd.timedelta_range("0s", "1s", periods=31)
        assert result.freq is None

    @pytest.mark.parametrize(
        "freq_depr, start, end",
        [
            (
                "3.5l",
                "05:03:01",
                "05:03:10",
            ),
            (
                "2.5T",
                "5 hours",
                "5 hours 8 minutes",
            ),
            (
                "3.5S",
                "05:03:01",
                "05:03:10",
            ),
        ],
    )
    def test_timedelta_range_removed_freq(self, freq_depr, start, end):
        # GH#59143
        msg = f"Invalid frequency: {freq_depr}"
        with pytest.raises(ValueError, match=msg):
            pd.timedelta_range(start=start, end=end, freq=freq_depr)


class TestTimedeltaRangeUnitInference:
    def test_timedelta_range_unit_inference_matching_unit(self, unit):
        start = pd.Timedelta(0).as_unit(unit)
        end = pd.Timedelta(days=1).as_unit(unit)

        tdi = pd.timedelta_range(start, end, freq="D")
        assert tdi.unit == unit

    def test_timedelta_range_unit_inference_mismatched_unit(self, unit):
        start = pd.Timedelta(0).as_unit(unit)
        end = pd.Timedelta(days=1).as_unit("s")

        tdi = pd.timedelta_range(start, end, freq="D")
        assert tdi.unit == unit

        tdi = pd.timedelta_range(start, end.as_unit("ns"), freq="D")
        assert tdi.unit == "ns"

    def test_timedelta_range_unit_inference_tick(self):
        start = pd.Timedelta(0).as_unit("ms")
        end = pd.Timedelta(days=1).as_unit("s")

        tdi = pd.timedelta_range(start, end, freq="2000000us")
        assert tdi.unit == "us"

        tdi = pd.timedelta_range(start, end.as_unit("ns"), freq="2000000us")
        assert tdi.unit == "ns"
