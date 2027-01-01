import pytest

import pandas as pd
import pandas.testing as tm


@pytest.mark.parametrize("method", ["nlargest", "nsmallest"])
def test_multiple_keys_with_missing_border(method):
    df = pd.DataFrame({"a": [1.0, None, None], "b": [0, 1, 2]})
    result = getattr(df, method)(2, ["a", "b"])
    expected = df.sort_values(["a", "b"], ascending=method == "nsmallest").head(2)
    tm.assert_frame_equal(result, expected)
