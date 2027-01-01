from __future__ import annotations

from typing import (
    TYPE_CHECKING,
    Literal,
    cast,
)
import warnings

import numpy as np

from pandas.errors import Pandas4Warning
from pandas.util._decorators import cache_readonly
from pandas.util._exceptions import find_stack_level

from pandas.core.dtypes.common import (
    is_integer,
    is_list_like,
)

if TYPE_CHECKING:
    from collections.abc import Iterable
    from typing import Any

    from pandas._typing import PositionalIndexer

    from pandas import (
        DataFrame,
        Series,
    )
    from pandas.core.groupby import groupby


class GroupByIndexingMixin:
    """
    Mixin for adding positional row selection within each group to GroupBy.
    """

    def _make_mask_from_positional_indexer(
        self,
        arg: PositionalIndexer | tuple[int | slice, ...],
    ) -> np.ndarray:
        if is_list_like(arg):
            if all(is_integer(i) for i in cast("Iterable[Any]", arg)):
                mask = self._make_mask_from_list(cast("Iterable[int]", arg))
            else:
                mask = self._make_mask_from_tuple(cast("tuple[int | slice, ...]", arg))

        elif isinstance(arg, slice):
            mask = self._make_mask_from_slice(arg)
        elif is_integer(arg):
            mask = self._make_mask_from_int(cast("int", arg))
        else:
            raise TypeError(
                f"Invalid index {type(arg)}. "
                "Must be integer, list-like, slice or a tuple of "
                "integers and slices"
            )

        if isinstance(mask, bool):
            if mask:
                mask = self._ascending_count >= 0
            else:
                mask = self._ascending_count < 0

        return cast("np.ndarray", mask)

    def _make_mask_from_int(self, arg: int) -> np.ndarray:
        if arg >= 0:
            return self._ascending_count == arg  # pyrefly: ignore[no-any-return-explicit]
        else:
            return self._descending_count == (-arg - 1)  # pyrefly: ignore[no-any-return-explicit]

    def _make_mask_from_list(self, args: Iterable[int]) -> bool | np.ndarray:
        positive = [arg for arg in args if arg >= 0]
        negative = [-arg - 1 for arg in args if arg < 0]

        mask: bool | np.ndarray = False

        if positive:
            mask |= np.isin(self._ascending_count, positive)

        if negative:
            mask |= np.isin(self._descending_count, negative)

        return mask

    def _make_mask_from_tuple(self, args: tuple[int | slice, ...]) -> bool | np.ndarray:
        mask: bool | np.ndarray = False

        for arg in args:
            if is_integer(arg):
                mask |= self._make_mask_from_int(cast("int", arg))
            elif isinstance(arg, slice):
                mask |= self._make_mask_from_slice(arg)
            else:
                raise ValueError(
                    f"Invalid argument {type(arg)}. Should be int or slice."
                )

        return mask

    def _make_mask_from_slice(self, arg: slice) -> bool | np.ndarray:
        start = arg.start
        stop = arg.stop
        step = arg.step

        if step is not None and step < 0:
            raise ValueError(f"Invalid step {step}. Must be non-negative")

        mask: bool | np.ndarray = True

        if step is None:
            step = 1

        if start is None:
            if step > 1:
                mask &= self._ascending_count % step == 0

        elif start >= 0:
            mask &= self._ascending_count >= start

            if step > 1:
                mask &= (self._ascending_count - start) % step == 0

        else:
            mask &= self._descending_count < -start

            offset_array = self._descending_count + start + 1
            limit_array = (
                self._ascending_count + self._descending_count + (start + 1)
            ) < 0
            offset_array = np.where(limit_array, self._ascending_count, offset_array)

            mask &= offset_array % step == 0

        if stop is not None:
            if stop >= 0:
                mask &= self._ascending_count < stop
            else:
                mask &= self._descending_count >= -stop

        return mask

    @cache_readonly
    def _ascending_count(self) -> np.ndarray:
        if TYPE_CHECKING:
            groupby_self = cast("groupby.GroupBy[Any]", self)
        else:
            groupby_self = self

        return groupby_self._cumcount_array()

    @cache_readonly
    def _descending_count(self) -> np.ndarray:
        if TYPE_CHECKING:
            groupby_self = cast("groupby.GroupBy[Any]", self)
        else:
            groupby_self = self

        return groupby_self._cumcount_array(ascending=False)


class GroupByNthSelector:
    """
    Dynamically substituted for GroupBy.nth to enable both call and index
    """

    def __init__(self, groupby_object: groupby.GroupBy[Any]) -> None:
        self.groupby_object = groupby_object

    def __call__(
        self,
        n: PositionalIndexer | tuple[int | slice, ...],
        dropna: Literal["any", "all"] | None = None,
    ) -> DataFrame | Series:
        return self.groupby_object._nth(n, dropna)  # pyrefly: ignore[no-any-return-explicit]

    def __getitem__(
        self, n: PositionalIndexer | tuple[int | slice, ...]
    ) -> DataFrame | Series:
        warnings.warn(
            "GroupBy.nth[...] is deprecated and will be removed in a future "
            "version of pandas. Use GroupBy.nth(...) instead.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
        return self.groupby_object._nth(n)  # pyrefly: ignore[no-any-return-explicit]
