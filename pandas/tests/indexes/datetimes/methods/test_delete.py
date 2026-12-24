import pytest

import pandas as pd
import pandas._testing as tm


class TestDelete:
    def test_delete(self, unit):
        idx = pd.date_range(
            start="2000-01-01", periods=5, freq="ME", name="idx", unit=unit
        )

        # preserve freq
        expected_0 = pd.date_range(
            start="2000-02-01", periods=4, freq="ME", name="idx", unit=unit
        )
        expected_4 = pd.date_range(
            start="2000-01-01", periods=4, freq="ME", name="idx", unit=unit
        )

        # reset freq to None
        expected_1 = pd.DatetimeIndex(
            ["2000-01-31", "2000-03-31", "2000-04-30", "2000-05-31"],
            freq=None,
            name="idx",
        ).as_unit(unit)

        cases = {
            0: expected_0,
            -5: expected_0,
            -1: expected_4,
            4: expected_4,
            1: expected_1,
        }
        for n, expected in cases.items():
            result = idx.delete(n)
            tm.assert_index_equal(result, expected)
            assert result.name == expected.name
            assert result.freq == expected.freq

        with pytest.raises((IndexError, ValueError), match="out of bounds"):
            # either depending on numpy version
            idx.delete(5)

    @pytest.mark.parametrize("tz", [None, "Asia/Tokyo", "America/Los_Angeles"])
    def test_delete2(self, tz):
        idx = pd.date_range(
            start="2000-01-01 09:00", periods=10, freq="h", name="idx", tz=tz
        )

        expected = pd.date_range(
            start="2000-01-01 10:00", periods=9, freq="h", name="idx", tz=tz
        )
        result = idx.delete(0)
        tm.assert_index_equal(result, expected)
        assert result.name == expected.name
        assert result.freqstr == "h"
        assert result.tz == expected.tz

        expected = pd.date_range(
            start="2000-01-01 09:00", periods=9, freq="h", name="idx", tz=tz
        )
        result = idx.delete(-1)
        tm.assert_index_equal(result, expected)
        assert result.name == expected.name
        assert result.freqstr == "h"
        assert result.tz == expected.tz

    def test_delete_slice(self, unit):
        idx = pd.date_range(
            start="2000-01-01", periods=10, freq="D", name="idx", unit=unit
        )

        # preserve freq
        expected_0_2 = pd.date_range(
            start="2000-01-04", periods=7, freq="D", name="idx", unit=unit
        )
        expected_7_9 = pd.date_range(
            start="2000-01-01", periods=7, freq="D", name="idx", unit=unit
        )

        # reset freq to None
        expected_3_5 = pd.DatetimeIndex(
            [
                "2000-01-01",
                "2000-01-02",
                "2000-01-03",
                "2000-01-07",
                "2000-01-08",
                "2000-01-09",
                "2000-01-10",
            ],
            freq=None,
            name="idx",
        ).as_unit(unit)

        cases = {
            (0, 1, 2): expected_0_2,
            (7, 8, 9): expected_7_9,
            (3, 4, 5): expected_3_5,
        }
        for n, expected in cases.items():
            result = idx.delete(n)
            tm.assert_index_equal(result, expected)
            assert result.name == expected.name
            assert result.freq == expected.freq

            result = idx.delete(slice(n[0], n[-1] + 1))
            tm.assert_index_equal(result, expected)
            assert result.name == expected.name
            assert result.freq == expected.freq

    def test_delete_two_sided_preserves_freq(self, unit):
        # GH#58743
        idx = pd.date_range(
            start="2024-05-10", periods=6, freq="D", name="idx", unit=unit
        )
        expected = pd.date_range(
            start="2024-05-11", periods=3, freq="D", name="idx", unit=unit
        )
        result = idx.delete([0, 4, 5])
        tm.assert_index_equal(result, expected)
        assert result.freq == expected.freq

        result_neg = idx.delete([0, -2, -1])
        tm.assert_index_equal(result_neg, expected)
        assert result_neg.freq == expected.freq

        df = pd.DataFrame({"a": [1] * len(idx)}, index=idx)
        to_drop = df.index[
            (df.index > pd.Timestamp("2024-05-13"))
            | (df.index < pd.Timestamp("2024-05-11"))
        ]
        res_df = df.drop(index=to_drop)
        assert res_df.index.freq == idx.freq
