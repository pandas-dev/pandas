from datetime import (
    UTC,
    timedelta,
)

import pytest

from pandas._libs.tslibs import timezones

import pandas as pd
import pandas._testing as tm


class TestTZLocalize:
    def test_series_tz_localize_ambiguous_bool(self):
        # make sure that we are correctly accepting bool values as ambiguous

        # GH#14402
        ts = pd.Timestamp("2015-11-01 01:00:03")
        expected0 = pd.Timestamp("2015-11-01 01:00:03-0500", tz="America/Chicago")
        expected1 = pd.Timestamp("2015-11-01 01:00:03-0600", tz="America/Chicago")

        ser = pd.Series([ts])
        expected0 = pd.Series([expected0])
        expected1 = pd.Series([expected1])

        with tm.external_error_raised(ValueError):
            ser.dt.tz_localize("America/Chicago")

        result = ser.dt.tz_localize("America/Chicago", ambiguous=True)
        tm.assert_series_equal(result, expected0)

        result = ser.dt.tz_localize("America/Chicago", ambiguous=[True])
        tm.assert_series_equal(result, expected0)

        result = ser.dt.tz_localize("America/Chicago", ambiguous=False)
        tm.assert_series_equal(result, expected1)

        result = ser.dt.tz_localize("America/Chicago", ambiguous=[False])
        tm.assert_series_equal(result, expected1)

    def test_series_tz_localize_matching_index(self):
        # Matching the index of the result with that of the original series
        # GH 43080
        dt_series = pd.Series(
            pd.date_range(start="2021-01-01T02:00:00", periods=5, freq="1D"),
            index=[2, 6, 7, 8, 11],
            dtype="category",
        )
        result = dt_series.dt.tz_localize("Europe/Berlin")
        expected = pd.Series(
            pd.date_range(
                start="2021-01-01T02:00:00", periods=5, freq="1D", tz="Europe/Berlin"
            ),
            index=[2, 6, 7, 8, 11],
        )
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("year", ["2015", "2201"])
    @pytest.mark.parametrize(
        "method, exp",
        [
            ["shift_forward", "2015-03-29 03:00:00"],
            ["shift_backward", "2015-03-29 01:59:59.999999999"],
            ["NaT", pd.NaT],
            ["raise", None],
            ["foo", "invalid"],
        ],
    )
    def test_tz_localize_nonexistent(self, warsaw, method, exp, year, unit):
        # GH 8917
        tz = warsaw
        if year == "2201" and (not isinstance(tz, str) or tz.startswith("dateutil/")):
            # zoneinfo tz passed as string
            pytest.skip("ZoneInfo required for year 2201")
        n = 60
        dti = pd.date_range(
            start=f"{year}-03-29 02:00:00", periods=n, freq="min", unit=unit
        )
        ser = pd.Series(1, index=dti)
        df = ser.to_frame()

        if method == "raise":
            with tm.external_error_raised(ValueError):
                dti.tz_localize(tz, nonexistent=method)
            with tm.external_error_raised(ValueError):
                ser.tz_localize(tz, nonexistent=method)
            with tm.external_error_raised(ValueError):
                df.tz_localize(tz, nonexistent=method)

        elif exp == "invalid":
            msg = (
                "The nonexistent argument must be one of "
                "'raise', 'NaT', 'shift_forward', 'shift_backward' "
                "or a timedelta object"
            )
            with pytest.raises(ValueError, match=msg):
                dti.tz_localize(tz, nonexistent=method)
            with pytest.raises(ValueError, match=msg):
                ser.tz_localize(tz, nonexistent=method)
            with pytest.raises(ValueError, match=msg):
                df.tz_localize(tz, nonexistent=method)

        else:
            if isinstance(exp, str):
                exp = exp.replace("2015", year)
            result = ser.tz_localize(tz, nonexistent=method)
            expected = pd.Series(
                1, index=pd.DatetimeIndex([exp] * n, tz=tz).as_unit(unit)
            )
            tm.assert_series_equal(result, expected)

            result = df.tz_localize(tz, nonexistent=method)
            expected = expected.to_frame()
            tm.assert_frame_equal(result, expected)

            res_index = dti.tz_localize(tz, nonexistent=method)
            tm.assert_index_equal(res_index, expected.index)

    @pytest.mark.parametrize("offset", [pd.Timedelta("1h"), timedelta(hours=1)])
    def test_tz_localize_nonexistent_timedelta(self, warsaw, unit, offset):
        # GH#58517 nonexistent= also accepts a timedelta, but that form was
        #  only covered for DatetimeIndex, not for Series/DataFrame
        tz = warsaw
        dti = pd.date_range(
            start="2015-03-29 02:00:00", periods=3, freq="min", unit=unit
        )
        ser = pd.Series(1, index=dti)

        # localizing shifts the nonexistent times by offset and keeps the unit
        expected_index = (dti + offset).tz_localize(tz).as_unit(unit)

        result = ser.tz_localize(tz, nonexistent=offset)
        tm.assert_series_equal(result, pd.Series(1, index=expected_index))

        result = ser.to_frame().tz_localize(tz, nonexistent=offset)
        tm.assert_frame_equal(result, pd.Series(1, index=expected_index).to_frame())

        res_index = dti.tz_localize(tz, nonexistent=offset)
        tm.assert_index_equal(res_index, expected_index)

    @pytest.mark.parametrize("tzstr", ["America/New_York", "dateutil/America/New_York"])
    def test_series_tz_localize_empty(self, tzstr):
        # GH#2248
        ser = pd.Series(dtype=object)

        ser2 = ser.tz_localize("utc")
        assert ser2.index.tz == UTC

        ser2 = ser.tz_localize(tzstr)
        timezones.tz_compare(ser2.index.tz, timezones.maybe_get_tz(tzstr))
