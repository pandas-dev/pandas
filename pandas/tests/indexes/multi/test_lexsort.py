import pytest

from pandas.errors import UnsortedIndexError

import pandas as pd
import pandas._testing as tm


class TestIsLexsorted:
    def test_is_lexsorted(self):
        levels = [[0, 1], [0, 1, 2]]

        index = pd.MultiIndex(
            levels=levels, codes=[[0, 0, 0, 1, 1, 1], [0, 1, 2, 0, 1, 2]]
        )
        assert index._is_lexsorted()

        index = pd.MultiIndex(
            levels=levels, codes=[[0, 0, 0, 1, 1, 1], [0, 1, 2, 0, 2, 1]]
        )
        assert not index._is_lexsorted()

        index = pd.MultiIndex(
            levels=levels, codes=[[0, 0, 1, 0, 1, 1], [0, 1, 0, 2, 2, 1]]
        )
        assert not index._is_lexsorted()
        assert index._lexsort_depth == 0


class TestLexsortDepth:
    def test_lexsort_depth(self):
        # Test that lexsort_depth return the correct sortorder
        # when it was given to the MultiIndex const.
        # GH#28518

        levels = [[0, 1], [0, 1, 2]]

        index = pd.MultiIndex(
            levels=levels, codes=[[0, 0, 0, 1, 1, 1], [0, 1, 2, 0, 1, 2]], sortorder=2
        )
        assert index._lexsort_depth == 2

        index = pd.MultiIndex(
            levels=levels, codes=[[0, 0, 0, 1, 1, 1], [0, 1, 2, 0, 2, 1]], sortorder=1
        )
        assert index._lexsort_depth == 1

        index = pd.MultiIndex(
            levels=levels, codes=[[0, 0, 1, 0, 1, 1], [0, 1, 0, 2, 2, 1]], sortorder=0
        )
        assert index._lexsort_depth == 0


class TestLexsortDepthMissingValues:
    def test_loc_slice_with_missing_values_last(self):
        # GH#73067 sort_index puts missing values last, but they are stored as
        # code -1, which left the index looking unsorted at that level
        df = (
            pd.DataFrame(
                {
                    "a": pd.Series(["LBR", None, "FRA", "LBR"]),
                    "b": ["9", "9", "9", "9"],
                    "c": [2027, 2028, 2029, 2030],
                    "v": [100, 200, 300, 400],
                }
            )
            .set_index(["a", "b", "c"])
            .sort_index()
        )

        result = df.loc[("LBR", "9", slice(2027, 2030)), "v"]
        expected = pd.Series(
            [100, 400],
            name="v",
            index=pd.MultiIndex.from_tuples(
                [("LBR", "9", 2027), ("LBR", "9", 2030)], names=["a", "b", "c"]
            ),
        )
        tm.assert_series_equal(result, expected)

    def test_loc_slice_with_missing_values_first(self):
        # na_position="first" matches the order the codes compare in, so this
        # already worked and has to keep working
        df = (
            pd.DataFrame(
                {
                    "a": pd.Series([None, "FRA", "LBR", "LBR"]),
                    "b": ["9", "9", "9", "9"],
                    "c": [2027, 2028, 2029, 2030],
                    "v": [100, 200, 300, 400],
                }
            )
            .set_index(["a", "b", "c"])
            .sort_index(na_position="first")
        )

        result = df.loc[("LBR", "9", slice(2029, 2030)), "v"]
        assert result.tolist() == [300, 400]

    def test_loc_slice_with_missing_values_interleaved(self):
        # missing values in the middle of a level are not sorted, so slicing on
        # a trailing level still has to complain
        df = pd.DataFrame(
            {
                "a": ["x", None, "x"],
                "b": ["1", "1", "1"],
                "c": [0, 1, 2],
                "v": [1, 2, 3],
            }
        ).set_index(["a", "b", "c"])

        with pytest.raises(UnsortedIndexError, match="lexsorted"):
            df.loc[("x", "1", slice(0, 2))]
