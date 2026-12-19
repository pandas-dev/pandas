"""Regression coverage for Stata's 52-week calendar (GH#71280)."""

import io

import pandas as pd
import pandas._testing as tm


def test_to_stata_weekly_preserves_year_end_and_missing():
    dates = pd.to_datetime(
        [
            "1959-12-31",
            "1960-01-01",
            "1960-01-07",
            "1960-01-08",
            "2001-12-30",
            "2001-12-31",
            "2002-01-01",
            "2004-12-22",
            "2004-12-23",
            "2004-12-29",
            "2004-12-30",
            "2004-12-31",
            "2005-01-01",
            None,
        ]
    )
    frame = pd.DataFrame({"date": dates})
    buf = io.BytesIO()
    frame.to_stata(buf, convert_dates={"date": "tw"}, write_index=False)

    buf.seek(0)
    raw = pd.read_stata(buf, convert_dates=False)["date"]
    expected_raw = pd.Series(
        [
            -1,
            0,
            0,
            1,
            2183,
            2183,
            2184,
            2338,
            2339,
            2339,
            2339,
            2339,
            2340,
            float("nan"),
        ],
        name="date",
        dtype=raw.dtype,
    )
    tm.assert_series_equal(raw, expected_raw)

    buf.seek(0)
    roundtrip = pd.read_stata(buf)["date"]
    expected_dates = pd.Series(
        pd.to_datetime(
            [
                "1959-12-24",
                "1960-01-01",
                "1960-01-01",
                "1960-01-08",
                "2001-12-24",
                "2001-12-24",
                "2002-01-01",
                "2004-12-16",
                "2004-12-23",
                "2004-12-23",
                "2004-12-23",
                "2004-12-23",
                "2005-01-01",
                None,
            ]
        ),
        name="date",
        dtype=roundtrip.dtype,
    )
    tm.assert_series_equal(roundtrip, expected_dates)
