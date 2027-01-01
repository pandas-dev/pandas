from datetime import (
    datetime,
    timedelta,
)

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


class TestRangeIndexSetOps:
    @pytest.mark.parametrize("dtype", [None, "int64", "uint64"])
    def test_intersection_mismatched_dtype(self, dtype):
        # check that we cast to float, not object
        index = pd.RangeIndex(start=0, stop=20, step=2, name="foo")
        index = pd.Index(index, dtype=dtype)

        flt = index.astype(np.float64)

        # bc index.equals(flt), we go through fastpath and get RangeIndex back
        result = index.intersection(flt)
        tm.assert_index_equal(result, index, exact=True)

        result = flt.intersection(index)
        tm.assert_index_equal(result, flt, exact=True)

        # neither empty, not-equals
        result = index.intersection(flt[1:])
        tm.assert_index_equal(result, flt[1:], exact=True)

        result = flt[1:].intersection(index)
        tm.assert_index_equal(result, flt[1:], exact=True)

        # empty other
        result = index.intersection(flt[:0])
        tm.assert_index_equal(result, flt[:0], exact=True)

        result = flt[:0].intersection(index)
        tm.assert_index_equal(result, flt[:0], exact=True)

    def test_intersection_empty(self, sort, names):
        # name retention on empty intersections
        index = pd.RangeIndex(start=0, stop=20, step=2, name=names[0])

        # empty other
        result = index.intersection(index[:0].rename(names[1]), sort=sort)
        tm.assert_index_equal(result, index[:0].rename(names[2]), exact=True)

        # empty self
        result = index[:0].intersection(index.rename(names[1]), sort=sort)
        tm.assert_index_equal(result, index[:0].rename(names[2]), exact=True)

    def test_intersection(self, sort):
        # intersect with Index with dtype int64
        index = pd.RangeIndex(start=0, stop=20, step=2)
        other = pd.Index(np.arange(1, 6))
        result = index.intersection(other, sort=sort)
        expected = pd.Index(np.sort(np.intersect1d(index.values, other.values)))
        tm.assert_index_equal(result, expected, exact="equiv")

        result = other.intersection(index, sort=sort)
        expected = pd.Index(
            np.sort(np.asarray(np.intersect1d(index.values, other.values)))
        )
        tm.assert_index_equal(result, expected)

        # intersect with increasing RangeIndex
        other = pd.RangeIndex(1, 6)
        result = index.intersection(other, sort=sort)
        expected = pd.Index(np.sort(np.intersect1d(index.values, other.values)))
        tm.assert_index_equal(result, expected, exact="equiv")

        # intersect with decreasing RangeIndex
        other = pd.RangeIndex(5, 0, -1)
        result = index.intersection(other, sort=sort)
        expected = pd.Index(np.sort(np.intersect1d(index.values, other.values)))
        tm.assert_index_equal(result, expected, exact="equiv")

        # reversed (GH 17296)
        result = other.intersection(index, sort=sort)
        tm.assert_index_equal(result, expected, exact="equiv")

        # GH 17296: intersect two decreasing RangeIndexes
        first = pd.RangeIndex(10, -2, -2)
        other = pd.RangeIndex(5, -4, -1)
        if sort is None:
            # GH#72511 sort=None sorts the result
            expected = pd.RangeIndex(start=0, stop=6, step=2)
        else:
            expected = pd.RangeIndex(start=4, stop=-2, step=-2)
        result = first.intersection(other, sort=sort)
        tm.assert_index_equal(result, expected)

        # reversed
        result = other.intersection(first, sort=sort)
        tm.assert_index_equal(result, expected)

        index = pd.RangeIndex(5, name="foo")

        # intersect of non-overlapping indices
        other = pd.RangeIndex(5, 10, 1, name="foo")
        result = index.intersection(other, sort=sort)
        expected = pd.RangeIndex(0, 0, 1, name="foo")
        tm.assert_index_equal(result, expected)

        other = pd.RangeIndex(-1, -5, -1)
        result = index.intersection(other, sort=sort)
        expected = pd.RangeIndex(0, 0, 1)
        tm.assert_index_equal(result, expected)

        # intersection of empty indices
        other = pd.RangeIndex(0, 0, 1)
        result = index.intersection(other, sort=sort)
        expected = pd.RangeIndex(0, 0, 1)
        tm.assert_index_equal(result, expected)

        result = other.intersection(index, sort=sort)
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize(
        "sort, expected",
        [
            (None, pd.RangeIndex(3, 9)),
            (True, pd.RangeIndex(3, 9)),
            (False, pd.RangeIndex(8, 2, -1)),
        ],
    )
    def test_intersection_both_decreasing_respects_sort(self, sort, expected):
        # GH#72511 sort was ignored when both RangeIndexes have a negative step
        left = pd.RangeIndex(10, 2, -1)
        right = pd.RangeIndex(8, 0, -1)

        result = left.intersection(right, sort=sort)
        tm.assert_index_equal(result, expected, exact=True)

        result = right.intersection(left, sort=sort)
        tm.assert_index_equal(result, expected, exact=True)

        # matches the result for the equivalent Index with int64 dtype
        alt = pd.Index(list(left)).intersection(pd.Index(list(right)), sort=sort)
        tm.assert_index_equal(result, alt, exact="equiv")

    def test_intersection_non_overlapping_gcd(self, sort, names):
        # intersection of non-overlapping values based on start value and gcd
        index = pd.RangeIndex(1, 10, 2, name=names[0])
        other = pd.RangeIndex(0, 10, 4, name=names[1])
        result = index.intersection(other, sort=sort)
        expected = pd.RangeIndex(0, 0, 1, name=names[2])
        tm.assert_index_equal(result, expected)

    def test_union_noncomparable(self, sort):
        # corner case, Index with non-int64 dtype
        index = pd.RangeIndex(start=0, stop=20, step=2)
        other = pd.Index(
            [datetime(2011, 1, 1) + timedelta(i) for i in range(4)], dtype=object
        )
        result = index.union(other, sort=sort)
        expected = pd.Index(np.concatenate((index, other)))
        tm.assert_index_equal(result, expected)

        result = other.union(index, sort=sort)
        expected = pd.Index(np.concatenate((other, index)))
        tm.assert_index_equal(result, expected)

    @pytest.mark.parametrize(
        "idx1, idx2, expected_sorted, expected_notsorted",
        [
            (
                pd.RangeIndex(0, 10, 1),
                pd.RangeIndex(0, 10, 1),
                pd.RangeIndex(0, 10, 1),
                pd.RangeIndex(0, 10, 1),
            ),
            (
                pd.RangeIndex(0, 10, 1),
                pd.RangeIndex(5, 20, 1),
                pd.RangeIndex(0, 20, 1),
                pd.RangeIndex(0, 20, 1),
            ),
            (
                pd.RangeIndex(0, 10, 1),
                pd.RangeIndex(10, 20, 1),
                pd.RangeIndex(0, 20, 1),
                pd.RangeIndex(0, 20, 1),
            ),
            (
                pd.RangeIndex(0, -10, -1),
                pd.RangeIndex(0, -10, -1),
                pd.RangeIndex(0, -10, -1),
                pd.RangeIndex(0, -10, -1),
            ),
            (
                pd.RangeIndex(0, -10, -1),
                pd.RangeIndex(-10, -20, -1),
                pd.RangeIndex(-19, 1, 1),
                pd.RangeIndex(0, -20, -1),
            ),
            (
                pd.RangeIndex(0, 10, 2),
                pd.RangeIndex(1, 10, 2),
                pd.RangeIndex(0, 10, 1),
                pd.Index(list(range(0, 10, 2)) + list(range(1, 10, 2))),
            ),
            (
                pd.RangeIndex(0, 11, 2),
                pd.RangeIndex(1, 12, 2),
                pd.RangeIndex(0, 12, 1),
                pd.Index(list(range(0, 11, 2)) + list(range(1, 12, 2))),
            ),
            (
                pd.RangeIndex(0, 21, 4),
                pd.RangeIndex(-2, 24, 4),
                pd.RangeIndex(-2, 24, 2),
                pd.Index(list(range(0, 21, 4)) + list(range(-2, 24, 4))),
            ),
            (
                pd.RangeIndex(0, -20, -2),
                pd.RangeIndex(-1, -21, -2),
                pd.RangeIndex(-19, 1, 1),
                pd.Index(list(range(0, -20, -2)) + list(range(-1, -21, -2))),
            ),
            (
                pd.RangeIndex(0, 100, 5),
                pd.RangeIndex(0, 100, 20),
                pd.RangeIndex(0, 100, 5),
                pd.RangeIndex(0, 100, 5),
            ),
            (
                pd.RangeIndex(0, -100, -5),
                pd.RangeIndex(5, -100, -20),
                pd.RangeIndex(-95, 10, 5),
                pd.Index([*list(range(0, -100, -5)), 5]),
            ),
            (
                pd.RangeIndex(0, -11, -1),
                pd.RangeIndex(1, -12, -4),
                pd.RangeIndex(-11, 2, 1),
                pd.Index([*list(range(0, -11, -1)), 1, -11]),
            ),
            (pd.RangeIndex(0), pd.RangeIndex(0), pd.RangeIndex(0), pd.RangeIndex(0)),
            (
                pd.RangeIndex(0, -10, -2),
                pd.RangeIndex(0),
                pd.RangeIndex(0, -10, -2),
                pd.RangeIndex(0, -10, -2),
            ),
            (
                pd.RangeIndex(0, 100, 2),
                pd.RangeIndex(100, 150, 200),
                pd.RangeIndex(0, 102, 2),
                pd.RangeIndex(0, 102, 2),
            ),
            (
                pd.RangeIndex(0, -100, -2),
                pd.RangeIndex(-100, 50, 102),
                pd.RangeIndex(-100, 4, 2),
                pd.Index([*list(range(0, -100, -2)), -100, 2]),
            ),
            (
                pd.RangeIndex(0, -100, -1),
                pd.RangeIndex(0, -50, -3),
                pd.RangeIndex(-99, 1, 1),
                pd.RangeIndex(0, -100, -1),
            ),
            (
                pd.RangeIndex(0, 1, 1),
                pd.RangeIndex(5, 6, 10),
                pd.RangeIndex(0, 6, 5),
                pd.RangeIndex(0, 10, 5),
            ),
            (
                pd.RangeIndex(0, 10, 5),
                pd.RangeIndex(-5, -6, -20),
                pd.RangeIndex(-5, 10, 5),
                pd.Index([0, 5, -5]),
            ),
            (
                pd.RangeIndex(0, 3, 1),
                pd.RangeIndex(4, 5, 1),
                pd.Index([0, 1, 2, 4]),
                pd.Index([0, 1, 2, 4]),
            ),
            (
                pd.RangeIndex(0, 10, 1),
                pd.Index([], dtype=np.int64),
                pd.RangeIndex(0, 10, 1),
                pd.RangeIndex(0, 10, 1),
            ),
            (
                pd.RangeIndex(0),
                pd.Index([1, 5, 6]),
                pd.Index([1, 5, 6]),
                pd.Index([1, 5, 6]),
            ),
            # GH 43885
            (
                pd.RangeIndex(0, 10),
                pd.RangeIndex(0, 5),
                pd.RangeIndex(0, 10),
                pd.RangeIndex(0, 10),
            ),
        ],
        ids=lambda x: repr(x) if isinstance(x, pd.RangeIndex) else x,
    )
    def test_union_sorted(self, idx1, idx2, expected_sorted, expected_notsorted):
        res1 = idx1.union(idx2, sort=None)
        tm.assert_index_equal(res1, expected_sorted, exact=True)

        res1 = idx1.union(idx2, sort=False)
        tm.assert_index_equal(res1, expected_notsorted, exact=True)

        res2 = idx2.union(idx1, sort=None)
        res3 = pd.Index(idx1._values, name=idx1.name).union(idx2, sort=None)
        tm.assert_index_equal(res2, expected_sorted, exact=True)
        tm.assert_index_equal(res3, expected_sorted, exact="equiv")

    def test_union_same_step_misaligned(self):
        # GH#44019
        left = pd.RangeIndex(range(0, 20, 4))
        right = pd.RangeIndex(range(1, 21, 4))

        result = left.union(right)
        expected = pd.Index([0, 1, 4, 5, 8, 9, 12, 13, 16, 17])
        tm.assert_index_equal(result, expected, exact=True)

    @pytest.mark.parametrize(
        "base",
        [0, 10**18, 10**18 + 124],
    )
    @pytest.mark.parametrize("periods, step", [(6, 1), (5, 1), (6, 2)])
    @pytest.mark.parametrize("reverse", [False, True])
    @pytest.mark.parametrize("sort", [None, True, False])
    def test_union_interleaved_large_values(self, base, periods, step, reverse, sort):
        # GH#73151 float64 precision loss when computing half-step / stop
        # for values > 2**53 caused empty, truncated, or over-expanded results
        full = pd.RangeIndex(base, base + periods * step, step)
        if reverse:
            left = full[::-2]
            right = full[-2::-2]
        else:
            left = full[::2]
            right = full[1::2]

        result = left.union(right, sort=sort)
        if sort is False:
            expected = pd.Index(left.tolist() + right.tolist(), dtype="int64")
        else:
            expected = full
        tm.assert_index_equal(result, expected, exact=True)

    def test_difference(self):
        # GH#12034 Cases where we operate against another RangeIndex and may
        #  get back another RangeIndex
        obj = pd.RangeIndex.from_range(range(1, 10), name="foo")

        result = obj.difference(obj)
        expected = pd.RangeIndex.from_range(range(0), name="foo")
        tm.assert_index_equal(result, expected, exact=True)

        result = obj.difference(expected.rename("bar"))
        tm.assert_index_equal(result, obj.rename(None), exact=True)

        result = obj.difference(obj[:3])
        tm.assert_index_equal(result, obj[3:], exact=True)

        result = obj.difference(obj[-3:])
        tm.assert_index_equal(result, obj[:-3], exact=True)

        # Flipping the step of 'other' doesn't affect the result, but
        #  flipping the stepof 'self' does when sort=None
        result = obj[::-1].difference(obj[-3:])
        tm.assert_index_equal(result, obj[:-3], exact=True)

        result = obj[::-1].difference(obj[-3:], sort=False)
        tm.assert_index_equal(result, obj[:-3][::-1], exact=True)

        result = obj[::-1].difference(obj[-3:][::-1])
        tm.assert_index_equal(result, obj[:-3], exact=True)

        result = obj[::-1].difference(obj[-3:][::-1], sort=False)
        tm.assert_index_equal(result, obj[:-3][::-1], exact=True)

        result = obj.difference(obj[2:6])
        expected = pd.Index([1, 2, 7, 8, 9], name="foo")
        tm.assert_index_equal(result, expected, exact=True)

    def test_difference_sort(self):
        # GH#44085 ensure we respect the sort keyword

        idx = pd.Index(range(4))[::-1]
        other = pd.Index(range(3, 4))

        result = idx.difference(other)
        expected = pd.Index(range(3))
        tm.assert_index_equal(result, expected, exact=True)

        result = idx.difference(other, sort=False)
        expected = expected[::-1]
        tm.assert_index_equal(result, expected, exact=True)

        # case where the intersection is empty
        other = range(10, 12)
        result = idx.difference(other, sort=None)
        expected = idx[::-1]
        tm.assert_index_equal(result, expected, exact=True)

    def test_difference_mismatched_step(self):
        obj = pd.RangeIndex.from_range(range(1, 10), name="foo")

        result = obj.difference(obj[::2])
        expected = obj[1::2]
        tm.assert_index_equal(result, expected, exact=True)

        result = obj[::-1].difference(obj[::2], sort=False)
        tm.assert_index_equal(result, expected[::-1], exact=True)

        result = obj.difference(obj[1::2])
        expected = obj[::2]
        tm.assert_index_equal(result, expected, exact=True)

        result = obj[::-1].difference(obj[1::2], sort=False)
        tm.assert_index_equal(result, expected[::-1], exact=True)

    def test_difference_interior_overlap_endpoints_preserved(self):
        left = pd.RangeIndex(range(4))
        right = pd.RangeIndex(range(1, 3))

        result = left.difference(right)
        expected = pd.RangeIndex(0, 4, 3)
        assert expected.tolist() == [0, 3]
        tm.assert_index_equal(result, expected, exact=True)

    def test_difference_endpoints_overlap_interior_preserved(self):
        left = pd.RangeIndex(-8, 20, 7)
        right = pd.RangeIndex(13, -9, -3)

        result = left.difference(right)
        expected = pd.RangeIndex(-1, 13, 7)
        assert expected.tolist() == [-1, 6]
        tm.assert_index_equal(result, expected, exact=True)

    def test_difference_interior_non_preserving(self):
        # case with intersection of length 1 but RangeIndex is not preserved
        idx = pd.Index(range(10))

        other = idx[3:4]
        result = idx.difference(other)
        expected = pd.Index([0, 1, 2, 4, 5, 6, 7, 8, 9])
        tm.assert_index_equal(result, expected, exact=True)

        # case with other.step / self.step > 2
        other = idx[::3]
        result = idx.difference(other)
        expected = pd.Index([1, 2, 4, 5, 7, 8])
        tm.assert_index_equal(result, expected, exact=True)

        # cases with only reaching one end of left
        obj = pd.Index(range(20))
        other = obj[:10:2]
        result = obj.difference(other)
        expected = pd.Index([1, 3, 5, 7, 9, *list(range(10, 20))])
        tm.assert_index_equal(result, expected, exact=True)

        other = obj[1:11:2]
        result = obj.difference(other)
        expected = pd.Index([0, 2, 4, 6, 8, 10, *list(range(11, 20))])
        tm.assert_index_equal(result, expected, exact=True)

    def test_symmetric_difference(self):
        # GH#12034 Cases where we operate against another RangeIndex and may
        #  get back another RangeIndex
        left = pd.RangeIndex.from_range(range(1, 10), name="foo")

        result = left.symmetric_difference(left)
        expected = pd.RangeIndex.from_range(range(0), name="foo")
        tm.assert_index_equal(result, expected)

        result = left.symmetric_difference(expected.rename("bar"))
        tm.assert_index_equal(result, left.rename(None))

        result = left[:-2].symmetric_difference(left[2:])
        expected = pd.Index([1, 2, 8, 9], name="foo")
        tm.assert_index_equal(result, expected, exact=True)

        right = pd.RangeIndex.from_range(range(10, 15))

        result = left.symmetric_difference(right)
        expected = pd.RangeIndex.from_range(range(1, 15))
        tm.assert_index_equal(result, expected)

        result = left.symmetric_difference(right[1:])
        expected = pd.Index([1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14])
        tm.assert_index_equal(result, expected, exact=True)

    def test_symmetric_difference_descending(self):
        # GH#68264 the result was returned in descending order instead of
        #  sorted when one side was an empty RangeIndex and the surviving
        #  side was a negative-step RangeIndex
        left = pd.RangeIndex(-2, -5, -2)
        empty = pd.RangeIndex(0, 0)

        result = left.symmetric_difference(empty)
        expected = pd.RangeIndex(-4, 0, 2)
        tm.assert_index_equal(result, expected, exact=True)

        result = empty.symmetric_difference(left)
        expected = pd.RangeIndex(-4, 0, 2)
        tm.assert_index_equal(result, expected, exact=True)

        result = left.symmetric_difference(pd.RangeIndex(0))
        expected = pd.RangeIndex(-4, 0, 2)
        tm.assert_index_equal(result, expected, exact=True)


def assert_range_or_not_is_rangelike(index):
    """
    Check that we either have a RangeIndex or that this index *cannot*
    be represented as a RangeIndex.
    """
    if not isinstance(index, pd.RangeIndex) and len(index) > 0:
        diff = index[:-1] - index[1:]
        assert not (diff == diff[0]).all()


RANGE_SPECS = [
    (0, 10, 1),
    (10, 0, -1),
    (-20, 20, 5),
    (20, -20, -5),
    (1, 1, 1),
    (-5, 5, 2),
    (0, 20, 3),
    (5, -5, -2),
    (0, 6, 2),
    (2, 3, 1),
    (-8, 20, 7),
    (13, -9, -3),
    (0, 4, 1),
    (1, 3, 1),
    (0, 10, 2),
    (1, 10, 2),
]


@pytest.mark.parametrize("start1,stop1,step1", RANGE_SPECS)
@pytest.mark.parametrize("start2,stop2,step2", RANGE_SPECS)
def test_range_difference(start1, stop1, step1, start2, stop2, step2):
    # test that
    #  a) we match Index[int64].difference and
    #  b) we return RangeIndex whenever it is possible to do so.
    left = pd.RangeIndex(start1, stop1, step1)
    right = pd.RangeIndex(start2, stop2, step2)

    result = left.difference(right, sort=None)
    assert_range_or_not_is_rangelike(result)

    left_int64 = pd.Index(left.to_numpy())
    right_int64 = pd.Index(right.to_numpy())

    alt = left_int64.difference(right_int64, sort=None)
    tm.assert_index_equal(result, alt, exact="equiv")

    result = left.difference(right, sort=False)
    assert_range_or_not_is_rangelike(result)

    alt = left_int64.difference(right_int64, sort=False)
    tm.assert_index_equal(result, alt, exact="equiv")
