import pytest

import pandas as pd
import pandas._testing as tm


class TestPickle:
    def test_pickle(self, temp_file):
        # GH#4606
        idx = pd.to_datetime(["2013-01-01", pd.NaT, "2014-01-06"])
        idx_p = tm.round_trip_pickle(idx, temp_file)
        assert idx_p[0] == idx[0]
        assert idx_p[1] is pd.NaT
        assert idx_p[2] == idx[2]

    def test_pickle_dont_infer_freq(self, temp_file):
        # GH#11002
        # don't infer freq
        idx = pd.date_range("1750-1-1", "2050-1-1", freq="7D")
        idx_p = tm.round_trip_pickle(idx, temp_file)
        tm.assert_index_equal(idx, idx_p)

    def test_pickle_after_set_freq(self, temp_file):
        dti = pd.date_range("20130101", periods=3, tz="America/New_York", name="foo")
        dti = dti._with_freq(None)

        res = tm.round_trip_pickle(dti, temp_file)
        tm.assert_index_equal(res, dti)

    def test_roundtrip_pickle_with_tz(self, temp_file):
        # GH#8367
        # round-trip of timezone
        index = pd.date_range("20130101", periods=3, tz="America/New_York", name="foo")
        unpickled = tm.round_trip_pickle(index, temp_file)
        tm.assert_index_equal(index, unpickled)

    @pytest.mark.parametrize("freq", ["B", "C"])
    def test_pickle_unpickle(self, freq, temp_file):
        rng = pd.date_range("2009-01-01", "2010-01-01", freq=freq)
        unpickled = tm.round_trip_pickle(rng, temp_file)
        assert unpickled.freq == freq
