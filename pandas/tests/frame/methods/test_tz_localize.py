from datetime import UTC

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


class TestTZLocalize:
    # See also:
    # test_tz_convert_and_localize in test_tz_convert

    def test_tz_localize(self, frame_or_series):
        rng = pd.date_range("1/1/2011", periods=100, freq="h")

        obj = pd.DataFrame({"a": 1}, index=rng)
        obj = tm.get_obj(obj, frame_or_series)

        result = obj.tz_localize("utc")
        expected = pd.DataFrame({"a": 1}, rng.tz_localize("UTC"))
        expected = tm.get_obj(expected, frame_or_series)

        assert result.index.tz is UTC
        tm.assert_equal(result, expected)

    def test_tz_localize_axis1(self):
        rng = pd.date_range("1/1/2011", periods=100, freq="h")

        df = pd.DataFrame({"a": 1}, index=rng)

        df = df.T
        result = df.tz_localize("utc", axis=1)
        assert result.columns.tz is UTC

        expected = pd.DataFrame({"a": 1}, rng.tz_localize("UTC"))

        tm.assert_frame_equal(result, expected.T)

    def test_tz_localize_naive(self, frame_or_series):
        # Can't localize if already tz-aware
        rng = pd.date_range("1/1/2011", periods=100, freq="h", tz="utc")
        ts = pd.Series(1, index=rng)
        ts = frame_or_series(ts)

        with pytest.raises(TypeError, match="Already tz-aware"):
            ts.tz_localize("America/New_York")

    def test_tz_localize_copy_inplace_mutate(self, frame_or_series):
        # GH#6326
        obj = frame_or_series(
            np.arange(0, 5),
            index=pd.date_range("20131027", periods=5, freq="1h", tz=None),
        )
        orig = obj.copy()
        result = obj.tz_localize("UTC")
        expected = frame_or_series(
            np.arange(0, 5),
            index=pd.date_range("20131027", periods=5, freq="1h", tz="UTC"),
        )
        tm.assert_equal(result, expected)
        tm.assert_equal(obj, orig)
        assert result.index is not obj.index
        assert result is not obj
