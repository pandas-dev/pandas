import numpy as np
import pytest

from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm

from pandas.tseries.offsets import Hour


class TestTimedeltaIndex:
    def test_union(self):
        i1 = pd.timedelta_range("1day", periods=5)
        i2 = pd.timedelta_range("3day", periods=5)
        result = i1.union(i2)
        expected = pd.timedelta_range("1day", periods=7)
        tm.assert_index_equal(result, expected)

        i1 = pd.Index(np.arange(0, 20, 2, dtype=np.int64))
        i2 = pd.timedelta_range(start="1 day", periods=10, freq="D")
        i1.union(i2)  # Works
        i2.union(i1)  # Fails with "AttributeError: can't set attribute"

    def test_union_sort_false(self):
        tdi = pd.timedelta_range("1day", periods=5)

        left = tdi[3:]
        right = tdi[:3]

        # Check that we are testing the desired code path
        assert left._can_fast_union(right)

        result = left.union(right)
        tm.assert_index_equal(result, tdi)

        result = left.union(right, sort=False)
        expected = pd.TimedeltaIndex(["4 Days", "5 Days", "1 Days", "2 Day", "3 Days"])
        tm.assert_index_equal(result, expected)
        # GH#65191 the sort=False result is non-monotonic, so it must not
        #  retain a freq; otherwise e.g. shift silently returns an empty index.
        assert result.freq is None

    def test_union_sort_false_other_extends_past_self(self):
        # GH#66322 with sort=False and self starting after other, the result
        #  is non-monotonic, so the fast path does not apply; previously the
        #  tail past self[-1] was silently dropped.
        tdi = pd.timedelta_range("1day", periods=6)
        left = tdi[2:4]

        result = left.union(tdi, sort=False)
        expected = pd.TimedeltaIndex(
            ["3 Days", "4 Days", "1 Days", "2 Days", "5 Days", "6 Days"]
        )
        tm.assert_index_equal(result, expected)
        assert result.freq is None

    def test_union_coverage(self):
        # GH#59051
        msg = "'d' is deprecated and will be removed in a future version."
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            idx = pd.TimedeltaIndex(["3d", "1d", "2d"])
        ordered = pd.TimedeltaIndex(idx.sort_values(), freq="infer")
        result = ordered.union(idx)
        tm.assert_index_equal(result, ordered)

        result = ordered[:0].union(ordered)
        tm.assert_index_equal(result, ordered)
        assert result.freq == ordered.freq

    def test_union_bug_1730(self):
        rng_a = pd.timedelta_range("1 day", periods=4, freq="3h")
        rng_b = pd.timedelta_range("1 day", periods=4, freq="4h")

        result = rng_a.union(rng_b)
        exp = pd.TimedeltaIndex(sorted(set(rng_a) | set(rng_b)))
        tm.assert_index_equal(result, exp)

    def test_union_bug_1745(self):
        left = pd.TimedeltaIndex(["1 day 15:19:49.695000"])
        right = pd.TimedeltaIndex(
            ["2 day 13:04:21.322000", "1 day 15:27:24.873000", "1 day 15:31:05.350000"]
        )

        result = left.union(right)
        exp = pd.TimedeltaIndex(sorted(set(left) | set(right)))
        tm.assert_index_equal(result, exp)

    def test_union_bug_4564(self):
        left = pd.timedelta_range("1 day", "30D")
        right = left + pd.offsets.Minute(15)

        result = left.union(right)
        exp = pd.TimedeltaIndex(sorted(set(left) | set(right)))
        tm.assert_index_equal(result, exp)

    def test_union_freq_infer(self):
        # When taking the union of two TimedeltaIndexes, we infer
        #  a freq even if the arguments don't have freq.  This matches
        #  DatetimeIndex behavior.
        tdi = pd.timedelta_range("1 Day", periods=5)
        left = tdi[[0, 1, 3, 4]]
        right = tdi[[2, 3, 1]]

        assert left.freq is None
        assert right.freq is None

        result = left.union(right)
        tm.assert_index_equal(result, tdi)
        assert result.freq == "D"

    @pytest.mark.parametrize("sort", [None, True, False])
    def test_union_interleaved_large_ns(self, sort):
        # GH#73151 TimedeltaIndex values > 2**53 ns (~104 days) hit float
        # rounding in RangeIndex._union
        full = pd.timedelta_range("105D", periods=6, freq="ns", unit="ns")
        left = full[::2]
        right = full[1::2]

        result = left.union(right, sort=sort)
        if sort is False:
            expected = left.append(right)
            tm.assert_index_equal(result, expected)
        else:
            tm.assert_index_equal(result, full, exact=True)
            assert result.freq == full.freq

    def test_intersection_bug_1708(self):
        index_1 = pd.timedelta_range("1 day", periods=4, freq="h")
        index_2 = index_1 + pd.offsets.Hour(5)

        result = index_1.intersection(index_2)
        assert len(result) == 0

        index_1 = pd.timedelta_range("1 day", periods=4, freq="h")
        index_2 = index_1 + pd.offsets.Hour(1)

        result = index_1.intersection(index_2)
        expected = pd.timedelta_range("1 day 01:00:00", periods=3, freq="h")
        tm.assert_index_equal(result, expected)
        assert result.freq == expected.freq

    def test_intersection_equal(self, sort):
        # GH 24471 Test intersection outcome given the sort keyword
        # GH#63169 intersection returns a copy to prevent shared mutable state
        first = pd.timedelta_range("1 day", periods=4, freq="h")
        second = pd.timedelta_range("1 day", periods=4, freq="h")
        intersect = first.intersection(second, sort=sort)
        if sort is None:
            tm.assert_index_equal(intersect, second.sort_values())
        tm.assert_index_equal(intersect, second)

        # Corner cases
        inter = first.intersection(first, sort=sort)
        assert inter is not first
        tm.assert_index_equal(inter, first)

    @pytest.mark.parametrize("period_1, period_2", [(0, 4), (4, 0)])
    def test_intersection_zero_length(self, period_1, period_2, sort):
        # GH 24471 test for non overlap the intersection should be zero length
        index_1 = pd.timedelta_range("1 day", periods=period_1, freq="h")
        index_2 = pd.timedelta_range("1 day", periods=period_2, freq="h")
        expected = pd.timedelta_range("1 day", periods=0, freq="h")
        result = index_1.intersection(index_2, sort=sort)
        tm.assert_index_equal(result, expected)

    def test_zero_length_input_index(self, sort):
        # GH 24966 test for 0-len intersections are copied
        index_1 = pd.timedelta_range("1 day", periods=0, freq="h")
        index_2 = pd.timedelta_range("1 day", periods=3, freq="h")
        result = index_1.intersection(index_2, sort=sort)
        assert index_1 is not result
        assert index_2 is not result
        tm.assert_copy(result, index_1)

    @pytest.mark.parametrize(
        "rng, expected",
        # if target has the same name, it is preserved
        [
            (
                pd.timedelta_range("1 day", periods=5, freq="h", name="idx"),
                pd.timedelta_range("1 day", periods=4, freq="h", name="idx"),
            ),
            # if target name is different, it will be reset
            (
                pd.timedelta_range("1 day", periods=5, freq="h", name="other"),
                pd.timedelta_range("1 day", periods=4, freq="h", name=None),
            ),
            # if no overlap exists return empty index
            (
                pd.timedelta_range("1 day", periods=10, freq="h", name="idx")[5:],
                pd.TimedeltaIndex([], freq="h", name="idx", dtype="m8[us]"),
            ),
        ],
    )
    def test_intersection(self, rng, expected, sort):
        # GH 4690 (with tz)
        base = pd.timedelta_range("1 day", periods=4, freq="h", name="idx")
        result = base.intersection(rng, sort=sort)
        if sort is None:
            expected = expected.sort_values()
        tm.assert_index_equal(result, expected)
        assert result.name == expected.name
        assert result.freq == expected.freq

    @pytest.mark.parametrize(
        "rng, expected",
        # part intersection works
        [
            (
                pd.TimedeltaIndex(["5 hour", "2 hour", "4 hour", "9 hour"], name="idx"),
                pd.TimedeltaIndex(["2 hour", "4 hour"], name="idx"),
            ),
            # reordered part intersection
            (
                pd.TimedeltaIndex(
                    ["2 hour", "5 hour", "5 hour", "1 hour"], name="other"
                ),
                pd.TimedeltaIndex(["1 hour", "2 hour"], name=None),
            ),
            # reversed index
            (
                pd.TimedeltaIndex(["1 hour", "2 hour", "4 hour", "3 hour"], name="idx")[
                    ::-1
                ],
                pd.TimedeltaIndex(["1 hour", "2 hour", "4 hour", "3 hour"], name="idx"),
            ),
        ],
    )
    def test_intersection_non_monotonic(self, rng, expected, sort):
        # 24471 non-monotonic
        base = pd.TimedeltaIndex(["1 hour", "2 hour", "4 hour", "3 hour"], name="idx")
        result = base.intersection(rng, sort=sort)
        if sort is None:
            expected = expected.sort_values()
            # if reversed order, frequency is still the same
            if all(base == rng[::-1]):
                expected = expected._with_freq("infer")
        tm.assert_index_equal(result, expected)
        assert result.name == expected.name

        if all(base == rng[::-1]) and sort is None:
            assert isinstance(result.freq, Hour)
        else:
            assert result.freq is None


class TestTimedeltaIndexDifference:
    def test_difference_freq(self, sort):
        # GH14323: Difference of TimedeltaIndex should not preserve frequency

        index = pd.timedelta_range("0 days", "5 days", freq="D")

        other = pd.timedelta_range("1 days", "4 days", freq="D")
        expected = pd.TimedeltaIndex(["0 days", "5 days"], freq=None)
        idx_diff = index.difference(other, sort)
        tm.assert_index_equal(idx_diff, expected)
        tm.assert_attr_equal("freq", idx_diff, expected)

        # preserve frequency when the difference is a contiguous
        # subset of the original range
        other = pd.timedelta_range("2 days", "5 days", freq="D")
        idx_diff = index.difference(other, sort)
        expected = pd.TimedeltaIndex(["0 days", "1 days"], freq="D")
        tm.assert_index_equal(idx_diff, expected)
        tm.assert_attr_equal("freq", idx_diff, expected)

    def test_difference_sort(self, sort):
        index = pd.TimedeltaIndex(
            ["5 days", "3 days", "2 days", "4 days", "1 days", "0 days"]
        )

        other = pd.timedelta_range("1 days", "4 days", freq="D")
        idx_diff = index.difference(other, sort)

        expected = pd.TimedeltaIndex(["5 days", "0 days"], freq=None)

        if sort is None:
            expected = expected.sort_values()

        tm.assert_index_equal(idx_diff, expected)
        tm.assert_attr_equal("freq", idx_diff, expected)

        other = pd.timedelta_range("2 days", "5 days", freq="D")
        idx_diff = index.difference(other, sort)
        expected = pd.TimedeltaIndex(["1 days", "0 days"], freq=None)

        if sort is None:
            expected = expected.sort_values()

        tm.assert_index_equal(idx_diff, expected)
        tm.assert_attr_equal("freq", idx_diff, expected)
