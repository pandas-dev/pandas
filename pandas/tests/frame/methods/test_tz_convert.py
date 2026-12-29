import zoneinfo

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


class TestTZConvert:
    def test_tz_convert(self, frame_or_series):
        rng = pd.date_range(
            "1/1/2011", periods=200, freq="D", tz=zoneinfo.ZoneInfo("America/New_York")
        )

        obj = pd.DataFrame({"a": 1}, index=rng)
        obj = tm.get_obj(obj, frame_or_series)

        berlin = zoneinfo.ZoneInfo("Europe/Berlin")
        result = obj.tz_convert(berlin)
        expected = pd.DataFrame({"a": 1}, rng.tz_convert(berlin))
        expected = tm.get_obj(expected, frame_or_series)

        assert result.index.tz.key == "Europe/Berlin"
        tm.assert_equal(result, expected)

    def test_tz_convert_axis1(self):
        rng = pd.date_range(
            "1/1/2011", periods=200, freq="D", tz=zoneinfo.ZoneInfo("America/New_York")
        )

        obj = pd.DataFrame({"a": 1}, index=rng)

        obj = obj.T
        berlin = zoneinfo.ZoneInfo("Europe/Berlin")
        result = obj.tz_convert(berlin, axis=1)
        assert result.columns.tz.key == "Europe/Berlin"

        expected = pd.DataFrame({"a": 1}, rng.tz_convert(berlin))

        tm.assert_equal(result, expected.T)

    def test_tz_convert_naive(self, frame_or_series):
        # can't convert tz-naive
        rng = pd.date_range("1/1/2011", periods=200, freq="D")
        ts = pd.Series(1, index=rng)
        ts = frame_or_series(ts)

        with pytest.raises(TypeError, match="Cannot convert tz-naive"):
            ts.tz_convert("America/New_York")

    @pytest.mark.parametrize("fn", ["tz_localize", "tz_convert"])
    def test_tz_convert_and_localize(self, fn):
        l0 = pd.date_range("20140701", periods=5, freq="D")
        l1 = pd.date_range("20140701", periods=5, freq="D")

        int_idx = pd.Index(range(5))

        if fn == "tz_convert":
            l0 = l0.tz_localize("UTC")
            l1 = l1.tz_localize("UTC")

        for idx in [l0, l1]:
            l0_expected = getattr(idx, fn)("America/Los_Angeles")
            l1_expected = getattr(idx, fn)("America/Los_Angeles")

            df1 = pd.DataFrame(np.ones(5), index=l0)
            df1 = getattr(df1, fn)("America/Los_Angeles")
            tm.assert_index_equal(df1.index, l0_expected)

            # MultiIndex
            # GH7846
            df2 = pd.DataFrame(np.ones(5), pd.MultiIndex.from_arrays([l0, l1]))

            df3 = getattr(df2, fn)("America/Los_Angeles", level=0)
            assert not df3.index.levels[0].equals(l0)
            tm.assert_index_equal(df3.index.levels[0], l0_expected)
            tm.assert_index_equal(df3.index.levels[1], l1)
            assert not df3.index.levels[1].equals(l1_expected)

            df3 = getattr(df2, fn)("America/Los_Angeles", level=1)
            tm.assert_index_equal(df3.index.levels[0], l0)
            assert not df3.index.levels[0].equals(l0_expected)
            tm.assert_index_equal(df3.index.levels[1], l1_expected)
            assert not df3.index.levels[1].equals(l1)

            df4 = pd.DataFrame(np.ones(5), pd.MultiIndex.from_arrays([int_idx, l0]))

            # TODO: untested
            getattr(df4, fn)("America/Los_Angeles", level=1)

            tm.assert_index_equal(df3.index.levels[0], l0)
            assert not df3.index.levels[0].equals(l0_expected)
            tm.assert_index_equal(df3.index.levels[1], l1_expected)
            assert not df3.index.levels[1].equals(l1)

    @pytest.mark.parametrize("fn", ["tz_localize", "tz_convert"])
    def test_tz_convert_and_localize_bad_input(self, fn):
        int_idx = pd.Index(range(5))
        l0 = pd.date_range("20140701", periods=5, freq="D")
        # Not DatetimeIndex / PeriodIndex
        df = pd.DataFrame(index=int_idx)
        with pytest.raises(TypeError, match="DatetimeIndex"):
            getattr(df, fn)("America/Los_Angeles")

        # Not DatetimeIndex / PeriodIndex
        df = pd.DataFrame(np.ones(5), pd.MultiIndex.from_arrays([int_idx, l0]))
        with pytest.raises(TypeError, match="DatetimeIndex"):
            getattr(df, fn)("America/Los_Angeles", level=0)

        # Invalid level
        df = pd.DataFrame(index=l0)
        with pytest.raises(ValueError, match="not valid"):
            getattr(df, fn)("America/Los_Angeles", level=1)

    def test_tz_convert_copy_inplace_mutate(self, frame_or_series):
        # GH#6326
        obj = frame_or_series(
            np.arange(0, 5),
            index=pd.date_range("20131027", periods=5, freq="h", tz="Europe/Berlin"),
        )
        orig = obj.copy()
        result = obj.tz_convert("UTC")
        expected = frame_or_series(np.arange(0, 5), index=obj.index.tz_convert("UTC"))
        tm.assert_equal(result, expected)
        tm.assert_equal(obj, orig)
        assert result.index is not obj.index
        assert result is not obj
