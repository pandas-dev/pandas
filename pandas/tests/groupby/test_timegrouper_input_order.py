import pytest

import pandas as pd
import pandas._testing as tm


@pytest.mark.parametrize("sort", [True, False])
@pytest.mark.parametrize("on_column", [True, False])
def test_timegrouper_input_order(sort, on_column):
    # GH#39610
    times = pd.to_datetime(
        [
            "2020-01-01 18:00",
            "2020-01-02 10:00",
            "2020-01-01 08:00",
            "2020-01-01 12:00",
        ]
    )
    df = pd.DataFrame({"time": times, "value": range(4)}, index=[10, 11, 12, 13])
    if not on_column:
        df = df.set_index("time")
    grouper = pd.Grouper(key="time" if on_column else None, freq="D")
    grouped = df.groupby(grouper, sort=sort)

    day = pd.Timestamp("2020-01-01")
    expected = df.iloc[[0, 2, 3]]
    tm.assert_frame_equal(grouped.get_group(day), expected)
    tm.assert_frame_equal(dict(iter(grouped))[day], expected)
    assert grouped.indices[day] == [0, 2, 3]
    assert grouped["value"].first().tolist() == [0, 1]
    assert grouped["value"].last().tolist() == [3, 1]
    tm.assert_series_equal(grouped.cumcount(), pd.Series([0, 0, 1, 2], index=df.index))


def test_timegrouper_input_order_nat_and_empty_bin():
    # GH#39610
    times = pd.to_datetime(
        ["2020-01-03 12:00", None, "2020-01-01 08:00", "2020-01-03 06:00"]
    )
    ser = pd.Series(range(4), index=times)
    grouped = ser.groupby(pd.Grouper(freq="D"))
    first, empty, last = list(grouped)
    tm.assert_series_equal(first[1], ser.iloc[[2]])
    tm.assert_series_equal(empty[1], ser.iloc[:0])
    tm.assert_series_equal(last[1], ser.iloc[[0, 3]])
    assert grouped.indices[last[0]] == [0, 3]
    assert ser.resample("D").first().iloc[-1] == 3


def test_timegrouper_input_order_multiple_keys():
    # GH#39610 Group codes must align with the other key even with duplicate labels.
    df = pd.DataFrame(
        {
            "time": pd.to_datetime(
                ["2020-01-02 18:00", "2020-01-01 12:00", "2020-01-02 08:00"]
            ),
            "key": ["a", "b", "a"],
        },
        index=[1, 1, 0],
    )
    grouped = df.groupby(["key", pd.Grouper(key="time", freq="D")])
    result = grouped.get_group(("a", pd.Timestamp("2020-01-02")))
    tm.assert_frame_equal(result, df.iloc[[0, 2]])
