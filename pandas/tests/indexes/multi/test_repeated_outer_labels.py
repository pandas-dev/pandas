import pandas as pd
import pytest


@pytest.mark.parametrize("labels", [[1, 1], [2, 1, 2], [1, 2]])
def test_repeated_outer_labels(labels):
    df = pd.DataFrame({"a": [1, 1, 2], "b": [1, 0, 1], "v": [5, 6, 7]}).set_index(["a", "b"])
    pd.testing.assert_frame_equal(df.loc[(labels,), :], df.loc[labels])


def test_outer_boolean_mask():
    idx = pd.MultiIndex.from_product([[1, 2], [3, 4]])
    assert list(idx.get_locs(([True, False, False, True],))) == [0, 3]
