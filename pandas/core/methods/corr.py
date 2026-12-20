from __future__ import annotations

from typing import TYPE_CHECKING

from pandas.core.arrays.categorical import Categorical

if TYPE_CHECKING:
    from pandas import DataFrame


def encode_ordered_categoricals(data: DataFrame) -> DataFrame:
    """Replace ordered categoricals with their codes, keeping missing values as NaN."""
    result = data
    for i, arr in enumerate(data._iter_column_arrays()):
        if isinstance(arr, Categorical) and arr.ordered:
            if result is data:
                result = data.copy(deep=False)
            result.isetitem(i, arr._values_for_rank())
    return result
