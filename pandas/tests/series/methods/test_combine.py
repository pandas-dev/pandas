import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm


class TestCombine:
    def test_combine_scalar(self):
        # GH#21248
        ser = pd.Series([i * 10 for i in range(5)])
        result = ser.combine(3, lambda x, y: x + y)
        expected = pd.Series([i * 10 + 3 for i in range(5)])
        tm.assert_series_equal(result, expected)

        result = ser.combine(22, lambda x, y: min(x, y))
        expected = pd.Series([min(i * 10, 22) for i in range(5)])
        tm.assert_series_equal(result, expected)

    def test_combine_fill_value_with_integer_index_key(self):
        # GH#31142 - fill_value should not use positional indexing
        a = pd.Series([1, 2, 3], index=["a", "b", "c"])
        b = pd.Series([10, 20, 30], index=[0, "e", "f"])
        result = b.combine(a, lambda x, y: x + y, fill_value=0)
        expected = pd.Series(
            [10, 1, 2, 3, 20, 30],
            index=[0, "a", "b", "c", "e", "f"],
        )
        tm.assert_series_equal(result, expected)

    def test_combine_series(self, using_python_scalars):
        # GH#31899
        s1 = pd.Series([91, pd.NA, 94], dtype="Int8")
        s2 = pd.Series([91, pd.NA, 11], dtype="Int8")
        result = s1.combine(s2, lambda x, y: x + y)
        if using_python_scalars:
            # adding Python ints does not overflow
            expected = pd.Series([182, pd.NA, 105], dtype="Int64")
        else:
            expected = pd.Series(
                [-74, pd.NA, 105], dtype="Int8"
            )  # dtype should be preserved
        tm.assert_series_equal(result, expected)

    def test_combine_non_unique_index(self):
        # GH#67446
        # combine follows union rather than join semantics: occurrences of a
        # duplicated label are paired in order, not matched cartesian-style.
        # The second "a" has no partner in `right`, so it uses fill_value
        # and the result is [1 + 10, 2 + 0, 3 + 20].
        left = pd.Series([1, 2, 3], index=["a", "a", "b"])
        right = pd.Series([10, 20], index=["a", "b"])
        result = left.combine(right, lambda x, y: x + y, fill_value=0)
        expected = pd.Series([11, 2, 23], index=["a", "a", "b"])
        tm.assert_series_equal(result, expected)

        result = right.combine(left, lambda x, y: x + y, fill_value=0)
        tm.assert_series_equal(result, expected)

    def test_combine_non_unique_index_equal(self):
        # GH#67446
        left = pd.Series([1, 2, 3], index=["a", "a", "b"])
        right = pd.Series([10, 20, 30], index=["a", "a", "b"])
        result = left.combine(right, lambda x, y: x + y)
        expected = pd.Series([11, 22, 33], index=["a", "a", "b"])
        tm.assert_series_equal(result, expected)

    def test_combine_non_unique_index_both_sides(self):
        # GH#67446
        left = pd.Series([1, 2, 3, 4], index=["b", "a", "a", "a"])
        right = pd.Series([10, 20, 30, 40], index=["a", "a", "b", "c"])
        result = left.combine(right, lambda x, y: x + y, fill_value=0)
        expected = pd.Series([12, 23, 4, 31, 40], index=["a", "a", "a", "b", "c"])
        tm.assert_series_equal(result, expected)

    def test_combine_tz_naive_and_tz_aware(self):
        # GH#67446
        left = pd.Series([1, 2], index=pd.date_range("2020", periods=2))
        right = pd.Series([10, 20], index=pd.date_range("2020", periods=2, tz="UTC"))
        result = left.combine(right, lambda x, y: x + y, fill_value=0)
        expected = pd.Series(
            [1, 2, 10, 20], index=left.index.union(right.index), dtype="int64"
        )
        tm.assert_series_equal(result, expected)

    def test_combine_multiindex_different_names(self):
        # GH#67446
        mi1 = pd.MultiIndex.from_tuples([("a", 1), ("b", 2)], names=["x", "y"])
        mi2 = pd.MultiIndex.from_tuples([("a", 1), ("c", 3)], names=["p", "q"])
        left = pd.Series([1, 2], index=mi1)
        right = pd.Series([10, 20], index=mi2)
        result = left.combine(right, lambda x, y: x + y, fill_value=0)
        expected = pd.Series(
            [11, 2, 20], index=pd.MultiIndex.from_tuples([("a", 1), ("b", 2), ("c", 3)])
        )
        tm.assert_series_equal(result, expected)

    def test_combine_overlapping_interval_index(self):
        # GH#67446
        # is_unique is True for an overlapping IntervalIndex, but get_indexer
        # is not supported; combine must use exact matching of intervals
        ii1 = pd.IntervalIndex.from_tuples([(0, 2), (1, 3)])
        ii2 = pd.IntervalIndex.from_tuples([(0, 2), (4, 5)])
        left = pd.Series([1, 2], index=ii1)
        right = pd.Series([10, 20], index=ii2)
        result = left.combine(right, lambda x, y: x + y, fill_value=0)
        expected = pd.Series(
            [11, 2, 20], index=pd.IntervalIndex.from_tuples([(0, 2), (1, 3), (4, 5)])
        )
        tm.assert_series_equal(result, expected)

    def test_combine_overlapping_interval_index_non_unique(self):
        # GH#67446
        ii1 = pd.IntervalIndex.from_tuples([(0, 2), (1, 3), (0, 2)])
        ii2 = pd.IntervalIndex.from_tuples([(0, 2), (4, 5)])
        left = pd.Series([1, 2, 3], index=ii1)
        right = pd.Series([10, 20], index=ii2)
        result = left.combine(right, lambda x, y: x + y, fill_value=0)
        expected = pd.Series(
            [11, 3, 2, 20],
            index=pd.IntervalIndex.from_tuples([(0, 2), (0, 2), (1, 3), (4, 5)]),
        )
        tm.assert_series_equal(result, expected)

    def test_combine_equal_index_different_names(self):
        # GH#67446
        # result index follows union semantics: mismatched names are dropped
        left = pd.Series([1, 2], index=pd.Index(["a", "b"], name="x"))
        right = pd.Series([10, 20], index=pd.Index(["a", "b"], name="y"))
        result = left.combine(right, lambda x, y: x + y)
        expected = pd.Series([11, 22], index=pd.Index(["a", "b"]))
        tm.assert_series_equal(result, expected)

    def test_combine_equal_index_different_dtypes(self):
        # GH#67446
        # result index follows union semantics: dtypes are reconciled
        left = pd.Series([1, 2], index=pd.Index([1, 2]))
        right = pd.Series([10, 20], index=pd.Index([1.0, 2.0]))
        result = left.combine(right, lambda x, y: x + y)
        expected = pd.Series([11, 22], index=pd.Index([1.0, 2.0]))
        tm.assert_series_equal(result, expected)

    def test_combine_multiindex_different_nlevels_raises(self):
        # GH#67446
        left = pd.Series([1, 2], index=pd.MultiIndex.from_tuples([("a", 1), ("b", 2)]))
        right = pd.Series([10], index=pd.MultiIndex.from_tuples([("a", 1, "z")]))
        msg = "different numbers of levels: 2 and 3"
        with pytest.raises(ValueError, match=msg):
            left.combine(right, lambda x, y: x + y)
        msg = "different numbers of levels: 3 and 2"
        with pytest.raises(ValueError, match=msg):
            right.combine(left, lambda x, y: x + y)

    @pytest.mark.parametrize(
        "dtype, python_type",
        [
            ("int64", int),
            ("float64", float),
            ("bool", bool),
            ("Int64", int),
            ("Sparse[int64]", int),
            ("longdouble", np.longdouble),
        ],
    )
    @pytest.mark.parametrize("other_is_series", [True, False])
    def test_combine_python_scalars(
        self, dtype, python_type, other_is_series, using_python_scalars
    ):
        # GH#64266
        ser = pd.Series([1, 0], dtype=dtype)
        other = ser if other_is_series else python_type(1)
        args = []
        result = ser.combine(other, lambda x, y: args.extend([x, y]) or x)
        tm.assert_series_equal(result, ser)
        if using_python_scalars:
            assert [type(x) for x in args] == [python_type] * 4

    def test_combine_python_scalars_default_fill_value(self, using_python_scalars):
        # GH#64266
        left = pd.Series(pd.to_datetime(["2020-01-01"]), index=[0])
        right = pd.Series(pd.to_datetime(["2021-01-01"]), index=[1])
        args = []
        left.combine(right, lambda x, y: args.append((x, y)) or x)
        if using_python_scalars:
            assert args[0][1] is pd.NaT
            assert args[1][0] is pd.NaT
        else:
            assert isinstance(args[0][1], np.datetime64)

    def test_combine_object_dtype_preserves_numpy_scalars(self):
        # GH#64266
        val = np.int8(1)
        ser = pd.Series([val], dtype=object)
        args = []
        ser.combine(ser, lambda x, y: args.extend([x, y]) or x)
        ser.combine(2, lambda x, y: args.append(x) or x)
        assert all(arg is val for arg in args)
