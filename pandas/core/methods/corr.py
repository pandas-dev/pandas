from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pandas.core.arrays.categorical import Categorical

if TYPE_CHECKING:
    from pandas._typing import CorrelationMethod

    from pandas import (
        DataFrame,
        Series,
    )


def get_corr_values(series: Series, method: CorrelationMethod) -> np.ndarray:
    """Use the category order only for built-in rank correlations."""
    if method in ("spearman", "kendall"):
        arr = series._values
        if isinstance(arr, Categorical) and arr.ordered:
            return arr._values_for_rank()
    return series.to_numpy(dtype=float, na_value=np.nan, copy=False)


def encode_ordered_categoricals(data: DataFrame) -> DataFrame:
    """Replace ordered categoricals with their codes, keeping missing values as NaN."""
    if not data._mgr.any_extension_types:
        return data

    result = data
    for i, arr in enumerate(data._iter_column_arrays()):
        if isinstance(arr, Categorical) and arr.ordered:
            if result is data:
                result = data.copy(deep=False)
            result.isetitem(i, arr._values_for_rank())
    return result
