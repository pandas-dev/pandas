from __future__ import annotations

from collections import abc
from contextlib import suppress
import sys
from typing import (
    TYPE_CHECKING,
    Any,
    Self,
    TypeAlias,
    TypeVar,
    cast,
    final,
)
import warnings

import numpy as np

from pandas._libs.indexing import NDFrameIndexerBase
from pandas._libs.lib import (
    is_bool,
    is_bool_array,
    is_np_dtype,
    item_from_zerodim,
)
from pandas.compat import CHAINED_WARNING_DISABLED
from pandas.compat._constants import REF_COUNT_IDX
from pandas.errors import (
    AbstractMethodError,
    ChainedAssignmentError,
    IndexingError,
    InvalidIndexError,
    LossySetitemError,
    Pandas4Warning,
)
from pandas.errors.cow import _chained_assignment_msg
from pandas.errors.messages import INVALID_SETITEM_VALUE
from pandas.util._exceptions import find_stack_level

from pandas.core.dtypes.cast import (
    can_hold_element,
    floats_fit_integer_dtype,
    maybe_downcast_to_dtype,
)
from pandas.core.dtypes.common import (
    is_array_like_deprecate_non_pandas,
    is_bool_dtype,
    is_hashable,
    is_integer,
    is_iterator,
    is_list_like,
    is_numeric_dtype,
    is_object_dtype,
    is_scalar,
    is_sequence,
)
from pandas.core.dtypes.concat import concat_compat
from pandas.core.dtypes.dtypes import (
    ArrowDtype,
    BaseMaskedDtype,
    DatetimeTZDtype,
    ExtensionDtype,
    IntervalDtype,
    NumpyEADtype,
    PeriodDtype,
    SparseDtype,
)
from pandas.core.dtypes.generic import (
    ABCDataFrame,
    ABCExtensionArray,
    ABCIndex,
    ABCSeries,
)
from pandas.core.dtypes.missing import (
    array_equivalent,
    construct_1d_array_from_inferred_fill_value,
    is_valid_na_for_dtype,
    isna,
    na_value_for_dtype,
)

from pandas.core import algorithms as algos
from pandas.core.arrays.string_ import StringDtype
import pandas.core.common as com
from pandas.core.construction import (
    array as pd_array,
    ensure_wrapped_if_datetimelike,
    extract_array,
    sanitize_array,
)
from pandas.core.indexers import (
    check_array_indexer,
    is_list_like_indexer,
    is_scalar_indexer,
    length_of_indexer,
)
from pandas.core.indexes.api import (
    Index,
    MultiIndex,
)

if TYPE_CHECKING:
    from collections.abc import (
        Hashable,
        Sequence,
    )

    from pandas._typing import (
        ArrayLike,
        Axis,
        AxisInt,
        DtypeObj,
        Scalar,
        T,
        npt,
    )

    from pandas import (
        DataFrame,
        Series,
    )
    from pandas.core.arrays import ExtensionArray
    from pandas.core.base import IndexOpsMixin

    _IndexSliceTuple: TypeAlias = tuple[
        IndexOpsMixin | Scalar | Sequence[Any] | slice, ...
    ]

    _IndexSliceUnion: TypeAlias = (
        Scalar | Sequence[Any] | slice | _IndexSliceTuple | tuple[_IndexSliceTuple, ...]
    )

    _IndexSliceUnionT = TypeVar("_IndexSliceUnionT", bound=_IndexSliceUnion)

    _NDFrameIndexerBase: TypeAlias = NDFrameIndexerBase[Any]
else:
    # the cdef class is not subscriptable at runtime
    _NDFrameIndexerBase = NDFrameIndexerBase


# "null slice"
_NS = slice(None, None)
_one_ellipsis_message = "indexer may only contain one '...' entry"


# the public IndexSlicerMaker
class _IndexSlice:
    """
    Create an object to more easily perform multi-index slicing.

    ``IndexSlice`` is a convenience object that allows the use of natural
    slice syntax (``start:stop``) when selecting from a :class:`MultiIndex`,
    rather than requiring explicit ``slice()`` calls.

    See Also
    --------
    MultiIndex.remove_unused_levels : New MultiIndex with no unused levels.

    Notes
    -----
    See :ref:`Defined Levels <advanced.shown_levels>`
    for further info on slicing a MultiIndex.

    Examples
    --------
    >>> midx = pd.MultiIndex.from_product([["A0", "A1"], ["B0", "B1", "B2", "B3"]])
    >>> columns = ["foo", "bar"]
    >>> dfmi = pd.DataFrame(
    ...     np.arange(16).reshape((len(midx), len(columns))),
    ...     index=midx,
    ...     columns=columns,
    ... )

    Using the default slice command:

    >>> dfmi.loc[(slice(None), slice("B0", "B1")), :]
               foo  bar
        A0 B0    0    1
           B1    2    3
        A1 B0    8    9
           B1   10   11

    Using the IndexSlice class for a more intuitive command:

    >>> idx = pd.IndexSlice
    >>> dfmi.loc[idx[:, "B0":"B1"], :]
               foo  bar
        A0 B0    0    1
           B1    2    3
        A1 B0    8    9
           B1   10   11
    """

    def __getitem__(self, arg: _IndexSliceUnionT) -> _IndexSliceUnionT:
        return arg


IndexSlice = _IndexSlice()
IndexSlice.__module__ = "pandas"


class IndexingMixin:
    """
    Mixin for adding .loc/.iloc/.at/.iat to Dataframes and Series.
    """

    @property
    def iloc(self) -> _iLocIndexer:
        """
        Purely integer-location based indexing for selection by position.

        .. versionchanged:: 3.0

           Callables which return a tuple are deprecated as input.

        ``.iloc[]`` is primarily integer position based (from ``0`` to
        ``length-1`` of the axis), but may also be used with a boolean
        array.

        Allowed inputs are:

        - An integer, e.g. ``5``.
        - A list or array of integers, e.g. ``[4, 3, 0]``.
        - A slice object with ints, e.g. ``1:7``.
        - A boolean array.
        - A ``callable`` function with one argument (the calling Series or
          DataFrame) and that returns valid output for indexing (one of the above).
          This is useful in method chains, when you don't have a reference to the
          calling object, but would like to base your selection on
          some value.
        - A tuple of row and column indexes. The tuple elements consist of one of the
          above inputs, e.g. ``(0, 1)``.

        ``.iloc`` will raise ``IndexError`` if a requested indexer is
        out-of-bounds, except *slice* indexers which allow out-of-bounds
        indexing (this conforms with python/numpy *slice* semantics).

        See more at :ref:`Selection by Position <indexing.integer>`.

        See Also
        --------
        DataFrame.iat : Fast integer location scalar accessor.
        DataFrame.loc : Purely label-location based indexer for selection by label.
        Series.iloc : Purely integer-location based indexing for
                       selection by position.

        Examples
        --------
        >>> mydict = [
        ...     {"a": 1, "b": 2, "c": 3, "d": 4},
        ...     {"a": 100, "b": 200, "c": 300, "d": 400},
        ...     {"a": 1000, "b": 2000, "c": 3000, "d": 4000},
        ... ]
        >>> df = pd.DataFrame(mydict)
        >>> df
              a     b     c     d
        0     1     2     3     4
        1   100   200   300   400
        2  1000  2000  3000  4000

        **Indexing just the rows**

        With a scalar integer.

        >>> type(df.iloc[0])
        <class 'pandas.Series'>
        >>> df.iloc[0]
        a    1
        b    2
        c    3
        d    4
        Name: 0, dtype: int64

        With a list of integers.

        >>> df.iloc[[0]]
           a  b  c  d
        0  1  2  3  4
        >>> type(df.iloc[[0]])
        <class 'pandas.DataFrame'>

        >>> df.iloc[[0, 1]]
             a    b    c    d
        0    1    2    3    4
        1  100  200  300  400

        With a `slice` object.

        >>> df.iloc[:3]
              a     b     c     d
        0     1     2     3     4
        1   100   200   300   400
        2  1000  2000  3000  4000

        With a boolean mask the same length as the index.

        >>> df.iloc[[True, False, True]]
              a     b     c     d
        0     1     2     3     4
        2  1000  2000  3000  4000

        With a callable, useful in method chains. The `x` passed
        to the ``lambda`` is the DataFrame being sliced. This selects
        the rows whose index label even.

        >>> df.iloc[lambda x: x.index % 2 == 0]
              a     b     c     d
        0     1     2     3     4
        2  1000  2000  3000  4000

        **Indexing both axes**

        You can mix the indexer types for the index and columns. Use ``:`` to
        select the entire axis.

        With scalar integers.

        >>> df.iloc[0, 1]
        2

        With lists of integers.

        >>> df.iloc[[0, 2], [1, 3]]
              b     d
        0     2     4
        2  2000  4000

        With `slice` objects.

        >>> df.iloc[1:3, 0:3]
              a     b     c
        1   100   200   300
        2  1000  2000  3000

        With a boolean array whose length matches the columns.

        >>> df.iloc[:, [True, False, True, False]]
              a     c
        0     1     3
        1   100   300
        2  1000  3000

        With a callable function that expects the Series or DataFrame.

        >>> df.iloc[:, lambda df: [0, 2]]
              a     c
        0     1     3
        1   100   300
        2  1000  3000

        **Selecting along an explicit axis**

        ``.iloc`` can be called with an ``axis`` argument to apply a single
        indexer to that axis.

        >>> df.iloc(axis=0)[1]
        a    100
        b    200
        c    300
        d    400
        Name: 1, dtype: int64

        >>> df.iloc(axis=1)[1]
        0       2
        1     200
        2    2000
        Name: b, dtype: int64
        """
        return _iLocIndexer("iloc", self)

    @property
    def loc(self) -> _LocIndexer:
        """
        Access a group of rows and columns by label(s) or a boolean array.

        ``.loc[]`` is primarily label based, but may also be used with a
        boolean array.

        Allowed inputs are:

        - A single label, e.g. ``5`` or ``'a'``, (note that ``5`` is
          interpreted as a *label* of the index, and **never** as an
          integer position along the index).
        - A list or array of labels, e.g. ``['a', 'b', 'c']``.
        - A slice object with labels, e.g. ``'a':'f'``.

          .. warning:: Note that contrary to usual python slices, **both** the
              start and the stop are included

        - A boolean array of the same length as the axis being sliced,
          e.g. ``[True, False, True]``.
        - An alignable boolean Series. The index of the key will be aligned before
          masking.
        - An alignable Index. The Index of the returned selection will be the input.
        - A ``callable`` function with one argument (the calling Series or
          DataFrame) and that returns valid output for indexing (one of the above)

        See more at :ref:`Selection by Label <indexing.label>`.

        Raises
        ------
        KeyError
            If any items are not found.
        IndexingError
            If an indexed key is passed and its index is unalignable to the frame index.

        See Also
        --------
        DataFrame.at : Access a single value for a row/column label pair.
        DataFrame.iloc : Access group of rows and columns by integer position(s).
        DataFrame.xs : Returns a cross-section (row(s) or column(s)) from the
                       Series/DataFrame.
        Series.loc : Access group of values using labels.

        Examples
        --------
        **Getting values**

        >>> df = pd.DataFrame(
        ...     [[1, 2], [4, 5], [7, 8]],
        ...     index=["cobra", "viper", "sidewinder"],
        ...     columns=["max_speed", "shield"],
        ... )
        >>> df
                    max_speed  shield
        cobra               1       2
        viper               4       5
        sidewinder          7       8

        Single label. Note this returns the row as a Series.

        >>> df.loc["viper"]
        max_speed    4
        shield       5
        Name: viper, dtype: int64

        List of labels. Note using ``[[]]`` returns a DataFrame.

        >>> df.loc[["viper", "sidewinder"]]
                    max_speed  shield
        viper               4       5
        sidewinder          7       8

        Single label for row and column

        >>> df.loc["cobra", "shield"]
        2

        Slice with labels for row and single label for column. As mentioned
        above, note that both the start and stop of the slice are included.

        >>> df.loc["cobra":"viper", "max_speed"]
        cobra    1
        viper    4
        Name: max_speed, dtype: int64

        Boolean list with the same length as the row axis

        >>> df.loc[[False, False, True]]
                    max_speed  shield
        sidewinder          7       8

        Alignable boolean Series:

        >>> df.loc[
        ...     pd.Series([False, True, False], index=["viper", "sidewinder", "cobra"])
        ... ]
                             max_speed  shield
        sidewinder          7       8

        Conditional that returns a boolean Series

        >>> df.loc[df["shield"] > 6]
                    max_speed  shield
        sidewinder          7       8

        Conditional that returns a boolean Series with column labels specified

        >>> df.loc[df["shield"] > 6, ["max_speed"]]
                    max_speed
        sidewinder          7

        Multiple conditional using ``&`` that returns a boolean Series

        >>> df.loc[(df["max_speed"] > 1) & (df["shield"] < 8)]
                    max_speed  shield
        viper          4       5

        Multiple conditional using ``|`` that returns a boolean Series

        >>> df.loc[(df["max_speed"] > 4) | (df["shield"] < 5)]
                    max_speed  shield
        cobra               1       2
        sidewinder          7       8

        Please ensure that each condition is wrapped in parentheses ``()``.
        See the :ref:`user guide<indexing.boolean>`
        for more details and explanations of Boolean indexing.

        .. note::
            If you find yourself using 3 or more conditionals in ``.loc[]``,
            consider using :ref:`advanced indexing<advanced.advanced_hierarchical>`.

            See below for using ``.loc[]`` on MultiIndex DataFrames.

        Callable that returns a boolean Series

        >>> df.loc[lambda df: df["shield"] == 8]
                    max_speed  shield
        sidewinder          7       8

        **Selecting along an explicit axis**

        ``.loc`` can be called with an ``axis`` argument to apply a single
        indexer to that axis.

        >>> df.loc(axis=0)["viper"]
        max_speed    4
        shield       5
        Name: viper, dtype: int64

        >>> df.loc(axis=1)["shield"]
        cobra         2
        viper         5
        sidewinder    8
        Name: shield, dtype: int64

        **Setting values**

        Set value for all items matching the list of labels

        >>> df.loc[["viper", "sidewinder"], ["shield"]] = 50
        >>> df
                    max_speed  shield
        cobra               1       2
        viper               4      50
        sidewinder          7      50

        Set value for an entire row

        >>> df.loc["cobra"] = 10
        >>> df
                    max_speed  shield
        cobra              10      10
        viper               4      50
        sidewinder          7      50

        Set value for an entire column

        >>> df.loc[:, "max_speed"] = 30
        >>> df
                    max_speed  shield
        cobra              30      10
        viper              30      50
        sidewinder         30      50

        Set value for rows matching callable condition

        >>> df.loc[df["shield"] > 35] = 0
        >>> df
                    max_speed  shield
        cobra              30      10
        viper               0       0
        sidewinder          0       0

        Add value matching location

        >>> df.loc["viper", "shield"] += 5
        >>> df
                    max_speed  shield
        cobra              30      10
        viper               0       5
        sidewinder          0       0

        Setting using a ``Series`` or a ``DataFrame`` sets the values matching the
        index labels, not the index positions.

        >>> shuffled_df = df.loc[["viper", "cobra", "sidewinder"]]
        >>> df.loc[:] += shuffled_df
        >>> df
                    max_speed  shield
        cobra              60      20
        viper               0      10
        sidewinder          0       0

        **Getting values on a DataFrame with an index that has integer labels**

        Another example using integers for the index

        >>> df = pd.DataFrame(
        ...     [[1, 2], [4, 5], [7, 8]],
        ...     index=[7, 8, 9],
        ...     columns=["max_speed", "shield"],
        ... )
        >>> df
           max_speed  shield
        7          1       2
        8          4       5
        9          7       8

        Slice with integer labels for rows. As mentioned above, note that both
        the start and stop of the slice are included.

        >>> df.loc[7:9]
           max_speed  shield
        7          1       2
        8          4       5
        9          7       8

        **Getting values with a MultiIndex**

        A number of examples using a DataFrame with a MultiIndex

        >>> tuples = [
        ...     ("cobra", "mark i"),
        ...     ("cobra", "mark ii"),
        ...     ("sidewinder", "mark i"),
        ...     ("sidewinder", "mark ii"),
        ...     ("viper", "mark ii"),
        ...     ("viper", "mark iii"),
        ... ]
        >>> index = pd.MultiIndex.from_tuples(tuples)
        >>> values = [[12, 2], [0, 4], [10, 20], [1, 4], [7, 1], [16, 36]]
        >>> df = pd.DataFrame(values, columns=["max_speed", "shield"], index=index)
        >>> df
                             max_speed  shield
        cobra      mark i           12       2
                   mark ii           0       4
        sidewinder mark i           10      20
                   mark ii           1       4
        viper      mark ii           7       1
                   mark iii         16      36

        Single label. Note this returns a DataFrame with a single index.

        >>> df.loc["cobra"]
                 max_speed  shield
        mark i          12       2
        mark ii          0       4

        Single index tuple. Note this returns a Series.

        >>> df.loc[("cobra", "mark ii")]
        max_speed    0
        shield       4
        Name: (cobra, mark ii), dtype: int64

        Single label for row and column. Similar to passing in a tuple, this
        returns a Series.

        >>> df.loc["cobra", "mark i"]
        max_speed    12
        shield        2
        Name: (cobra, mark i), dtype: int64

        Single tuple. Note using ``[[]]`` returns a DataFrame.

        >>> df.loc[[("cobra", "mark ii")]]
                       max_speed  shield
        cobra mark ii          0       4

        Single tuple for the index with a single label for the column

        >>> df.loc[("cobra", "mark i"), "shield"]
        2

        Slice from index tuple to single label

        >>> df.loc[("cobra", "mark i") : "viper"]
                             max_speed  shield
        cobra      mark i           12       2
                   mark ii           0       4
        sidewinder mark i           10      20
                   mark ii           1       4
        viper      mark ii           7       1
                   mark iii         16      36

        Slice from index tuple to index tuple

        >>> df.loc[("cobra", "mark i") : ("viper", "mark ii")]
                            max_speed  shield
        cobra      mark i          12       2
                   mark ii          0       4
        sidewinder mark i          10      20
                   mark ii          1       4
        viper      mark ii          7       1

        Please see the :ref:`user guide<advanced.advanced_hierarchical>`
        for more details and explanations of advanced indexing.

        **Assignment with Series**

        When assigning a Series to .loc[row_indexer, col_indexer], pandas aligns
        the Series by index labels, not by order or position.

        Series assignment with .loc and index alignment:

        >>> df = pd.DataFrame({"A": [1, 2, 3]}, index=[0, 1, 2])
        >>> s = pd.Series([10, 20], index=[1, 0])  # Note reversed order
        >>> df.loc[:, "B"] = s  # Aligns by index, not order
        >>> df
           A   B
        0  1  20.0
        1  2  10.0
        2  3 NaN
        """
        return _LocIndexer("loc", self)

    @property
    def at(self) -> _AtIndexer:
        """
        Access a single value for a row/column label pair.

        Similar to ``loc``, in that both provide label-based lookups. Use
        ``at`` if you only need to get or set a single value in a DataFrame
        or Series.

        Raises
        ------
        KeyError
            If getting a value and 'label' does not exist in a DataFrame or Series.

        ValueError
            If row/column label pair is not a tuple or if any label
            from the pair is not a scalar for DataFrame.
            If label is list-like (*excluding* NamedTuple) for Series.

        See Also
        --------
        DataFrame.at : Access a single value for a row/column pair by label.
        DataFrame.iat : Access a single value for a row/column pair by integer
            position.
        DataFrame.loc : Access a group of rows and columns by label(s).
        DataFrame.iloc : Access a group of rows and columns by integer
            position(s).
        Series.at : Access a single value by label.
        Series.iat : Access a single value by integer position.
        Series.loc : Access a group of rows by label(s).
        Series.iloc : Access a group of rows by integer position(s).

        Notes
        -----
        See :ref:`Fast scalar value getting and setting <indexing.basics.get_value>`
        for more details.

        Examples
        --------
        >>> df = pd.DataFrame(
        ...     [[0, 2, 3], [0, 4, 1], [10, 20, 30]],
        ...     index=[4, 5, 6],
        ...     columns=["A", "B", "C"],
        ... )
        >>> df
            A   B   C
        4   0   2   3
        5   0   4   1
        6  10  20  30

        Get value at specified row/column pair

        >>> df.at[4, "B"]
        2

        Set value at specified row/column pair

        >>> df.at[4, "B"] = 10
        >>> df.at[4, "B"]
        10

        Get value within a Series

        >>> df.loc[5].at["B"]
        4
        """
        return _AtIndexer("at", self)

    @property
    def iat(self) -> _iAtIndexer:
        """
        Access a single value for a row/column pair by integer position.

        Similar to ``iloc``, in that both provide integer-based lookups. Use
        ``iat`` if you only need to get or set a single value in a DataFrame
        or Series.

        Raises
        ------
        IndexError
            When integer position is out of bounds.

        See Also
        --------
        DataFrame.at : Access a single value for a row/column label pair.
        DataFrame.loc : Access a group of rows and columns by label(s).
        DataFrame.iloc : Access a group of rows and columns by integer position(s).

        Examples
        --------
        >>> df = pd.DataFrame(
        ...     [[0, 2, 3], [0, 4, 1], [10, 20, 30]], columns=["A", "B", "C"]
        ... )
        >>> df
            A   B   C
        0   0   2   3
        1   0   4   1
        2  10  20  30

        Get value at specified row/column pair

        >>> df.iat[1, 2]
        1

        Set value at specified row/column pair

        >>> df.iat[1, 2] = 10
        >>> df.iat[1, 2]
        10

        Get value within a series

        >>> df.loc[0].iat[1]
        2
        """
        return _iAtIndexer("iat", self)


class _LocationIndexer(_NDFrameIndexerBase):
    _valid_types: str
    axis: AxisInt | None = None

    # sub-classes need to set _takeable
    _takeable: bool

    @final
    def __call__(self, axis: Axis | None = None) -> Self:
        # we need to return a copy of ourselves
        new_self = type(self)(self.name, self.obj)

        if axis is not None:
            axis_int_none = self.obj._get_axis_number(axis)
        else:
            axis_int_none = axis
        new_self.axis = axis_int_none
        return new_self

    def _get_setitem_indexer(self, key):
        """
        Convert a potentially-label-based key into a positional indexer.
        """
        if self.name == "loc":
            # always holds here bc iloc overrides _get_setitem_indexer
            self._ensure_listlike_indexer(key, axis=self.axis)

        if isinstance(key, tuple):
            for x in key:
                check_dict_or_set_indexers(x)

        if self.axis is not None:
            key = _tupleize_axis_indexer(self.ndim, self.axis, key)

        ax = self.obj._get_axis(0)

        if (
            isinstance(ax, MultiIndex)
            and self.name != "iloc"
            and is_hashable(key, allow_slice=False)
        ):
            with suppress(KeyError, InvalidIndexError):
                # TypeError e.g. passed a bool
                return ax.get_loc(key)

        if isinstance(key, tuple):
            with suppress(IndexingError):
                # suppress "Too many indexers"
                return self._convert_tuple(key)

        if isinstance(key, range):
            # GH#45479 test_loc_setitem_range_key
            key = list(key)

        return self._convert_to_indexer(key, axis=0)

    @final
    def _maybe_mask_setitem_value(self, indexer, value):
        """
        If we have obj.iloc[mask] = series_or_frame and series_or_frame has the
        same length as obj, we treat this as obj.iloc[mask] = series_or_frame[mask],
        similar to Series.__setitem__.

        Note this is only for loc, not iloc.
        """

        if (
            isinstance(indexer, tuple)
            and len(indexer) == 2
            and isinstance(value, (ABCSeries, ABCDataFrame))
        ):
            pi, icols = indexer
            ndim = value.ndim
            if com.is_bool_indexer(pi) and len(value) == len(pi):
                newkey = pi.nonzero()[0]

                if is_scalar_indexer(icols, self.ndim - 1) and ndim == 1:
                    # e.g. test_loc_setitem_boolean_mask_allfalse
                    if len(newkey) == 0:
                        value = value.iloc[:0]
                    else:
                        # test_loc_setitem_ndframe_values_alignment
                        value = self.obj.iloc._align_series(indexer, value)
                    indexer = (newkey, icols)

                elif (
                    isinstance(icols, np.ndarray)
                    and icols.dtype.kind == "i"
                    and len(icols) == 1
                ):
                    if ndim == 1:
                        # We implicitly broadcast, though numpy does not, see
                        # github.com/pandas-dev/pandas/pull/45501#discussion_r789071825
                        # test_loc_setitem_ndframe_values_alignment
                        value = self.obj.iloc._align_series(indexer, value)
                        indexer = (newkey, icols)

                    elif ndim == 2 and value.shape[1] == 1:
                        if len(newkey) == 0:
                            value = value.iloc[:0]
                        else:
                            # test_loc_setitem_ndframe_values_alignment
                            value = self.obj.iloc._align_frame(indexer, value)
                        indexer = (newkey, icols)
        elif com.is_bool_indexer(indexer):
            indexer = indexer.nonzero()[0]

        return indexer, value

    @final
    def _maybe_restore_dropped_levels(self, key, indexer, value):
        """
        Relabel a Series/DataFrame value whose axis lacks the MultiIndex levels
        matched by the leading scalars of that axis's key.

        ``obj.loc[partial_key]`` drops those levels, so without this
        ``obj.loc[partial_key] = obj.loc[partial_key] * 2`` aligns to all-NaN.
        """
        if not isinstance(value, (ABCSeries, ABCDataFrame)):
            return value

        if self.axis is not None:
            key = _tupleize_axis_indexer(self.ndim, self.axis, key)
        # mirror how _get_setitem_indexer split the key between the axes
        if isinstance(indexer, tuple):
            keys = key
        else:
            keys, indexer = (key,), (indexer,)

        if value.ndim == 2:
            axes = list(range(len(indexer)))
        elif self.ndim == 1 or not (
            # a dict is a missing scalar key, see convert_missing_indexer
            is_scalar(indexer[0]) or isinstance(indexer[0], dict)
        ):
            # a Series value aligns on the rows unless they are selected by a scalar
            axes = [0]
        elif len(indexer) > 1:
            axes = [1]
        else:
            return value

        for axis in axes:
            ax = self.obj._get_axis(axis)
            idx = indexer[axis]
            value_axis = axis if value.ndim == 2 else 0
            value_ax = value._get_axis(value_axis)
            ndropped = ax.nlevels - value_ax.nlevels
            if (
                not isinstance(ax, MultiIndex)
                or not 0 < ndropped <= _count_leading_scalars(keys[axis])
                or not (
                    isinstance(idx, slice)
                    or (is_list_like_indexer(idx) and getattr(idx, "ndim", 1) == 1)
                )
                or isinstance(idx, dict)
            ):
                continue
            target = ax[idx]
            if not len(target) or not target.is_unique or not value_ax.is_unique:
                continue
            dropped = target._drop_level_numbers(list(range(ndropped))[::-1])
            # dropped repeats labels if the key matched several, see
            #  test_loc_setitem_partial_key_matching_several_labels
            positions = value_ax.get_indexer(dropped)
            found = positions != -1
            if not found.any():
                # e.g. the value is already labeled like the target
                continue
            # labels unmatched on either side are left to the usual alignment
            value = value.take(positions[found], axis=value_axis)
            value = value.set_axis(target[found], axis=value_axis)
        return value

    @final
    def _ensure_listlike_indexer(self, key, axis=None) -> None:
        """
        Ensure that a list-like of column labels are all present by adding them if
        they do not already exist.

        Parameters
        ----------
        key : list-like of column labels
            Target labels.
        axis : key axis if known
        """
        # column only exists in 2-dimensional DataFrame
        if self.ndim != 2:
            return

        if isinstance(key, tuple) and len(key) > 1:
            # key may be a tuple if we are .loc
            # if length of key is > 1 set key to column part
            # unless axis is already specified, then go with that
            if axis is None:
                axis = 1
            key = key[axis]

        if (
            axis == 1
            and not isinstance(self.obj.columns, MultiIndex)
            and is_list_like_indexer(key)
            and not com.is_bool_indexer(key)
            and all(is_hashable(k) for k in key)
            and not _is_flat_tuple_label(key, self.obj.columns)
        ):
            # GH#38148
            keys = self.obj.columns.union(key, sort=False)
            diff = Index(key, copy=False).difference(self.obj.columns, sort=False)

            if len(diff):
                # e.g. if we are doing df.loc[:, ["A", "B"]] = 7 and "B"
                #  is a new column, add the new columns with dtype=np.void
                #  so that later when we go through setitem_single_column
                #  we will use isetitem. Without this, the reindex_axis
                #  below would create float64 columns in this example, which
                #  would successfully hold 7, so we would end up with the wrong
                #  dtype.
                indexer = self.obj.columns.get_indexer(keys)
                new_mgr = self.obj._mgr.reindex_indexer(
                    keys, indexer=indexer, axis=0, only_slice=True, use_na_proxy=True
                )
                self.obj._mgr = new_mgr
                return

            self.obj._mgr = self.obj._mgr.reindex_axis(keys, axis=0, only_slice=True)

    @final
    def __setitem__(self, key, value) -> None:
        if not CHAINED_WARNING_DISABLED:
            if sys.getrefcount(self.obj) <= REF_COUNT_IDX:
                warnings.warn(
                    _chained_assignment_msg, ChainedAssignmentError, stacklevel=2
                )

        check_dict_or_set_indexers(key)
        # GH#70256 - Treat zero-dimensional ndarray keys as scalars.
        if isinstance(key, tuple):
            key = (list(x) if is_iterator(x) else x for x in key)
            key = tuple(
                item_from_zerodim(com.apply_if_callable(x, self.obj)) for x in key
            )
        else:
            maybe_callable = com.apply_if_callable(key, self.obj)
            key = self._raise_callable_usage(key, maybe_callable)
            key = item_from_zerodim(key)
        # Capture the row count before _get_setitem_indexer which may add
        # columns (but not rows).
        orig_nrows = self.obj.shape[0]
        indexer = self._get_setitem_indexer(key)  # may alter self.obj
        self._has_valid_setitem_indexer(key)
        if self.name == "loc":
            value = self._maybe_restore_dropped_levels(key, indexer, value)

        # Capture dtype info cheaply between potential column expansion
        # (above) and potential row expansion (below).
        if self.obj.ndim == 1:
            orig_dtype_info = self.obj.dtype
            orig_columns = None
        else:
            orig_dtype_info = self.obj._mgr.get_dtypes()
            orig_columns = self.obj.columns

        iloc: _iLocIndexer = (
            cast("_iLocIndexer", self) if self.name == "iloc" else self.obj.iloc
        )
        orig_mgr = self.obj._mgr
        try:
            iloc._setitem_with_indexer(indexer, value, self.name)
            if self.obj.shape[0] != orig_nrows:
                self._post_expansion_casting(orig_dtype_info, orig_columns)
        except Exception:
            if self.obj.shape[0] != orig_nrows:
                # GH#15490 undo the added rows; adding rows copies, so
                #  orig_mgr is unmodified
                self.obj._mgr = orig_mgr
            raise

    def _post_expansion_casting(
        self,
        orig_dtype_info: DtypeObj | npt.NDArray[np.object_],
        orig_columns: Index | None,
    ) -> None:
        # setitem-with-expansion added new rows.  Where a column's dtype
        #  changed, warn if the original dtype could not hold the new values
        #  (a future version will disallow the silent change).
        if self.obj.ndim == 1:
            assert not isinstance(orig_dtype_info, np.ndarray)
            if orig_dtype_info != self.obj.dtype:
                if is_np_dtype(orig_dtype_info, "V"):
                    # GH#49388 avoid pd.array's void-dtype warning
                    orig_arr = pd_array(np.array([], dtype=orig_dtype_info))
                else:
                    orig_arr = pd_array([], dtype=orig_dtype_info)
                new_arr = infer_and_maybe_downcast(orig_arr, self.obj._values)
                new_ser = self.obj._constructor(
                    new_arr, index=self.obj.index, name=self.obj.name
                )
                self.obj._mgr = new_ser._mgr
        else:
            assert isinstance(orig_dtype_info, np.ndarray)
            assert orig_columns is not None
            orig_dtypes = orig_dtype_info
            new_dtypes = self.obj._mgr.get_dtypes()
            if len(orig_dtypes) == len(new_dtypes):
                # We added rows but not columns
                changed_dtypes = new_dtypes != orig_dtypes
                for idx in np.flatnonzero(changed_dtypes):
                    if orig_dtypes[idx].kind == "V":
                        # np.void NA-proxy placeholder from new-column
                        #  creation; not a meaningful dtype to retain
                        continue
                    orig_arr = pd_array([], dtype=orig_dtypes[idx])
                    new_arr = infer_and_maybe_downcast(
                        orig_arr, self.obj.iloc[:, idx]._values
                    )
                    self.obj.isetitem(idx, new_arr)

            elif orig_columns.is_unique and self.obj.columns.is_unique:
                # Added rows and columns; iterate by label since positional
                # correspondence between orig and new is not guaranteed.
                for col, orig_dtype in zip(orig_columns, orig_dtypes, strict=True):
                    new_dtype = self.obj[col].dtype
                    if new_dtype != orig_dtype:
                        if orig_dtype.kind == "V":
                            # np.void NA-proxy placeholder, as above
                            continue
                        orig_arr = pd_array([], dtype=orig_dtype)
                        new_arr = infer_and_maybe_downcast(
                            orig_arr, self.obj[col]._values
                        )
                        self.obj[col] = new_arr
            else:
                # In these cases there isn't a one-to-one correspondence between
                #  old columns and new columns, which makes casting hairy.
                #  Punt on these for now, as there are no tests that get here
                #  as of 2025-09-29
                pass

    def _validate_key(self, key, axis: AxisInt) -> None:
        """
        Ensure that key is valid for current indexer.

        Parameters
        ----------
        key : scalar, slice or list-like
            Key requested.
        axis : int
            Dimension on which the indexing is being made.

        Raises
        ------
        TypeError
            If the key (or some element of it) has wrong type.
        IndexError
            If the key (or some element of it) is out of bounds.
        KeyError
            If the key was not found.
        """
        raise AbstractMethodError(self)

    @final
    def _expand_ellipsis(self, tup: tuple[Any, ...]) -> tuple[Any, ...]:
        """
        If a tuple key includes an Ellipsis, replace it with an appropriate
        number of null slices.
        """
        if any(x is Ellipsis for x in tup):
            if tup.count(Ellipsis) > 1:
                raise IndexingError(_one_ellipsis_message)

            if len(tup) == self.ndim:
                # It is unambiguous what axis this Ellipsis is indexing,
                #  treat as a single null slice.
                i = tup.index(Ellipsis)
                new_key = (*tup[:i], _NS, *tup[i + 1 :])
                return new_key

            # TODO: other cases?  only one test gets here, and that is covered
            #  by _validate_key_length
        return tup

    @final
    def _validate_tuple_indexer(self, key: tuple[Any, ...]) -> tuple[Any, ...]:
        """
        Check the key for valid keys across my indexer.
        """
        key = self._validate_key_length(key)
        key = self._expand_ellipsis(key)
        for i, k in enumerate(key):
            try:
                self._validate_key(k, i)
            except ValueError as err:
                raise ValueError(
                    f"Location based indexing can only have [{self._valid_types}] types"
                ) from err
        return key

    @final
    def _is_nested_tuple_indexer(self, tup: tuple[Any, ...]) -> bool:
        """
        Returns
        -------
        bool
        """
        if any(isinstance(ax, MultiIndex) for ax in self.obj.axes):
            return any(is_nested_tuple(tup, ax) for ax in self.obj.axes)
        return False

    @final
    def _convert_tuple(self, key: tuple[Any, ...]) -> tuple[Any, ...]:
        # Note: we assume _tupleize_axis_indexer has been called, if necessary.
        self._validate_key_length(key)
        keyidx = [self._convert_to_indexer(k, axis=i) for i, k in enumerate(key)]
        return tuple(keyidx)

    @final
    def _validate_key_length(self, key: tuple[Any, ...]) -> tuple[Any, ...]:
        if len(key) > self.ndim:
            if key[0] is Ellipsis:
                # e.g. Series.iloc[..., 3] reduces to just Series.iloc[3]
                key = key[1:]
                if Ellipsis in key:
                    raise IndexingError(_one_ellipsis_message)
                return self._validate_key_length(key)
            raise IndexingError("Too many indexers")
        return key

    @final
    def _getitem_tuple_same_dim(self, tup: tuple[Any, ...]):
        """
        Index with indexers that should return an object of the same dimension
        as self.obj.

        This is only called after a failed call to _getitem_lowerdim.
        """
        retval = self.obj
        # Selecting columns before rows is significantly faster
        start_val = (self.ndim - len(tup)) + 1
        for i, key in enumerate(reversed(tup)):
            i = self.ndim - i - start_val
            if com.is_null_slice(key):
                continue

            retval = getattr(retval, self.name)._getitem_axis(key, axis=i)
            # We should never have retval.ndim < self.ndim, as that should
            #  be handled by the _getitem_lowerdim call above.
            assert retval.ndim == self.ndim

        if retval is self.obj:
            # if all axes were a null slice (`df.loc[:, :]`), ensure we still
            # return a new object (https://github.com/pandas-dev/pandas/pull/49469)
            retval = retval.copy(deep=False)

        return retval

    @final
    def _getitem_lowerdim(self, tup: tuple[Any, ...]):
        # we can directly get the axis result since the axis is specified
        if self.axis is not None:
            axis = self.obj._get_axis_number(self.axis)
            return self._getitem_axis(tup, axis=axis)

        # we may have a nested tuples indexer here
        if self._is_nested_tuple_indexer(tup):
            return self._getitem_nested_tuple(tup)

        # we may be using a tuple to represent multiple dimensions here
        ax0 = self.obj._get_axis(0)
        # ...but iloc should handle the tuple as simple integer-location
        # instead of checking it as multiindex representation (GH 13797)
        if (
            isinstance(ax0, MultiIndex)
            and self.name != "iloc"
            and not any(isinstance(x, slice) for x in tup)
        ):
            # Note: in all extant test cases, replacing the slice condition with
            #  `all(is_hashable(x) or com.is_null_slice(x) for x in tup)`
            #  is equivalent.
            #  (see the other place where we call _handle_lowerdim_multi_index_axis0)
            with suppress(IndexingError):
                return cast("_LocIndexer", self)._handle_lowerdim_multi_index_axis0(tup)

        tup = self._validate_key_length(tup)

        # Reverse tuple so that we are indexing along columns before rows
        # and avoid unintended dtype inference. # GH60600
        for i, key in zip(range(len(tup) - 1, -1, -1), reversed(tup), strict=True):
            if (
                is_label_like(key)
                or is_list_like(key)
                or (isinstance(key, slice) and need_slice(key))
            ):
                # We don't need to check for tuples here because those are
                #  caught by the _is_nested_tuple_indexer check above.
                section = self._getitem_axis(key, axis=i)

                # We should never have a scalar section here, because
                #  _getitem_lowerdim is only called after a check for
                #  is_scalar_access, which that would be.
                if section.ndim == self.ndim:
                    # we're in the middle of slicing through a MultiIndex
                    # revise the key wrt to `section` by inserting an _NS
                    new_key = (*tup[:i], _NS, *tup[i + 1 :])

                else:
                    # Note: the section.ndim == self.ndim check above
                    #  rules out having DataFrame here, so we dont need to worry
                    #  about transposing.
                    new_key = tup[:i] + tup[i + 1 :]

                    if len(new_key) == 1:
                        new_key = new_key[0]

                # Slices should return views, but calling iloc/loc with a null
                # slice returns a new object.
                if com.is_null_slice(new_key):
                    return section
                # This is an elided recursive call to iloc/loc
                result = getattr(section, self.name)[new_key]
                if (
                    isinstance(result, (ABCDataFrame, ABCSeries))
                    and 2 * result.size <= section.size
                    and _is_view_of_new_data(result, section)
                ):
                    # don't let a small view keep the whole temporary alive, GH#69477;
                    #  a copy isn't worth it for a view of most of the temporary
                    return result.copy()
                return result

        raise IndexingError("not applicable")

    @final
    def _getitem_nested_tuple(self, tup: tuple[Any, ...]):
        # we have a nested tuple so have at least 1 multi-index level
        # we should be able to match up the dimensionality here

        for key in tup:
            check_dict_or_set_indexers(key)

        # we have too many indexers for our dim, but have at least 1
        # multi-index dimension, try to see if we have something like
        # a tuple passed to a series with a multi-index
        if len(tup) > self.ndim:
            if self.name != "loc":
                # This should never be reached, but let's be explicit about it
                raise ValueError("Too many indices")  # pragma: no cover
            if all(
                is_hashable(x, allow_slice=False) or com.is_null_slice(x) for x in tup
            ):
                # GH#10521 Series should reduce MultiIndex dimensions instead of
                #  DataFrame, IndexingError is not raised when slice(None,None,None)
                #  with one row.
                with suppress(IndexingError):
                    return cast("_LocIndexer", self)._handle_lowerdim_multi_index_axis0(
                        tup
                    )
            elif isinstance(self.obj, ABCSeries) and any(
                isinstance(k, tuple) for k in tup
            ):
                # GH#35349 Raise if tuple in tuple for series
                # Do this after the all-hashable-or-null-slice check so that
                #  we are only getting non-hashable tuples, in particular ones
                #  that themselves contain a slice entry
                # See test_loc_series_getitem_too_many_dimensions
                raise IndexingError("Too many indexers")

            # this is a series with a multi-index specified a tuple of
            # selectors
            axis = self.axis or 0
            return self._getitem_axis(tup, axis=axis)

        # handle the multi-axis by taking sections and reducing
        # this is iterative
        obj = self.obj
        # GH#41369 Loop in reverse order ensures indexing along columns before rows
        # which selects only necessary blocks which avoids dtype conversion if possible
        axis = len(tup) - 1
        for key in reversed(tup):
            if com.is_null_slice(key):
                axis -= 1
                continue

            obj = getattr(obj, self.name)._getitem_axis(key, axis=axis)
            axis -= 1

            # if we have a scalar, we are done
            if is_scalar(obj) or not hasattr(obj, "ndim"):
                break

        return obj

    def _convert_to_indexer(self, key, axis: AxisInt):
        raise AbstractMethodError(self)

    def _raise_callable_usage(self, key: Any, maybe_callable: T) -> T:
        # GH53533
        if self.name == "iloc" and callable(key) and isinstance(maybe_callable, tuple):
            raise ValueError(
                "Returning a tuple from a callable with iloc is not allowed.",
            )
        return maybe_callable

    @final
    def __getitem__(self, key):
        check_dict_or_set_indexers(key)
        if type(key) is tuple:
            key = (list(x) if is_iterator(x) else x for x in key)
            key = tuple(com.apply_if_callable(x, self.obj) for x in key)
            if self._is_scalar_access(key):
                return self.obj._get_value(*key, takeable=self._takeable)
            return self._getitem_tuple(key)
        else:
            # we by definition only have the 0th axis
            axis = self.axis or 0

            maybe_callable = com.apply_if_callable(key, self.obj)
            maybe_callable = self._raise_callable_usage(key, maybe_callable)
            return self._getitem_axis(maybe_callable, axis=axis)

    def _is_scalar_access(self, key: tuple[Any, ...]):
        raise NotImplementedError

    def _getitem_tuple(self, tup: tuple[Any, ...]):
        raise AbstractMethodError(self)

    def _getitem_axis(self, key, axis: AxisInt):
        raise NotImplementedError

    def _has_valid_setitem_indexer(self, indexer) -> bool:
        raise AbstractMethodError(self)

    @final
    def _getbool_axis(self, key, axis: AxisInt):
        # caller is responsible for ensuring non-None axis
        labels = self.obj._get_axis(axis)
        key = check_bool_indexer(labels, key)
        inds = key.nonzero()[0]
        return self.obj.take(inds, axis=axis)


class _LocIndexer(_LocationIndexer):
    """
    Access a group of rows and columns by label(s) or a boolean array.

    ``.loc[]`` is primarily label based, but may also be used with a
    boolean array.

    Allowed inputs are:

    - A single label, e.g. ``5`` or ``'a'``, (note that ``5`` is
      interpreted as a *label* of the index, and **never** as an
      integer position along the index).
    - A list or array of labels, e.g. ``['a', 'b', 'c']``.
    - A slice object with labels, e.g. ``'a':'f'``.

      .. warning:: Note that contrary to usual python slices, **both** the
          start and the stop are included

    - A boolean array of the same length as the axis being sliced,
      e.g. ``[True, False, True]``.
    - An alignable boolean Series. The index of the key will be aligned before
      masking.
    - An alignable Index. The Index of the returned selection will be the input.
    - A ``callable`` function with one argument (the calling Series or
      DataFrame) and that returns valid output for indexing (one of the above)

    See more at :ref:`Selection by Label <indexing.label>`.

    Raises
    ------
    KeyError
        If any items are not found.
    IndexingError
        If an indexed key is passed and its index is unalignable to the frame index.

    See Also
    --------
    DataFrame.at : Access a single value for a row/column label pair.
    DataFrame.iloc : Access group of rows and columns by integer position(s).
    DataFrame.xs : Returns a cross-section (row(s) or column(s)) from the
                   Series/DataFrame.
    Series.loc : Access group of values using labels.

    Examples
    --------
    **Getting values**

    >>> df = pd.DataFrame(
    ...     [[1, 2], [4, 5], [7, 8]],
    ...     index=["cobra", "viper", "sidewinder"],
    ...     columns=["max_speed", "shield"],
    ... )
    >>> df
                max_speed  shield
    cobra               1       2
    viper               4       5
    sidewinder          7       8

    Single label. Note this returns the row as a Series.

    >>> df.loc["viper"]
    max_speed    4
    shield       5
    Name: viper, dtype: int64

    List of labels. Note using ``[[]]`` returns a DataFrame.

    >>> df.loc[["viper", "sidewinder"]]
                max_speed  shield
    viper               4       5
    sidewinder          7       8

    Single column label. Note this returns the column as a Series.

    >>> df.loc[:, "max_speed"]
    cobra         1
    viper         4
    sidewinder    7
    Name: max_speed, dtype: int64

    List with a single column label. Note this returns a DataFrame.

    >>> df.loc[:, ["max_speed"]]
                max_speed
    cobra               1
    viper               4
    sidewinder          7

    Single label for row and column

    >>> df.loc["cobra", "shield"]
    2

    Slice with labels for row and single label for column. As mentioned
    above, note that both the start and stop of the slice are included.

    >>> df.loc["cobra":"viper", "max_speed"]
    cobra    1
    viper    4
    Name: max_speed, dtype: int64

    Boolean list with the same length as the row axis

    >>> df.loc[[False, False, True]]
                max_speed  shield
    sidewinder          7       8

    Alignable boolean Series:

    >>> df.loc[pd.Series([False, True, False], index=["viper", "sidewinder", "cobra"])]
                         max_speed  shield
    sidewinder          7       8

    Conditional that returns a boolean Series

    >>> df.loc[df["shield"] > 6]
                max_speed  shield
    sidewinder          7       8

    Conditional that returns a boolean Series with column labels specified

    >>> df.loc[df["shield"] > 6, ["max_speed"]]
                max_speed
    sidewinder          7

    Multiple conditional using ``&`` that returns a boolean Series

    >>> df.loc[(df["max_speed"] > 1) & (df["shield"] < 8)]
                max_speed  shield
    viper          4       5

    Multiple conditional using ``|`` that returns a boolean Series

    >>> df.loc[(df["max_speed"] > 4) | (df["shield"] < 5)]
                max_speed  shield
    cobra               1       2
    sidewinder          7       8

    Please ensure that each condition is wrapped in parentheses ``()``.
    See the :ref:`user guide<indexing.boolean>`
    for more details and explanations of Boolean indexing.

    .. note::
        If you find yourself using 3 or more conditionals in ``.loc[]``,
        consider using :ref:`advanced indexing<advanced.advanced_hierarchical>`.

        See below for using ``.loc[]`` on MultiIndex DataFrames.

    Callable that returns a boolean Series

    >>> df.loc[lambda df: df["shield"] == 8]
                max_speed  shield
    sidewinder          7       8

    **Setting values**

    Set value for all items matching the list of labels

    >>> df.loc[["viper", "sidewinder"], ["shield"]] = 50
    >>> df
                max_speed  shield
    cobra               1       2
    viper               4      50
    sidewinder          7      50

    Set value for an entire row

    >>> df.loc["cobra"] = 10
    >>> df
                max_speed  shield
    cobra              10      10
    viper               4      50
    sidewinder          7      50

    Set value for an entire column

    >>> df.loc[:, "max_speed"] = 30
    >>> df
                max_speed  shield
    cobra              30      10
    viper              30      50
    sidewinder         30      50

    Set value for rows matching callable condition

    >>> df.loc[df["shield"] > 35] = 0
    >>> df
                max_speed  shield
    cobra              30      10
    viper               0       0
    sidewinder          0       0

    Add value matching location

    >>> df.loc["viper", "shield"] += 5
    >>> df
                max_speed  shield
    cobra              30      10
    viper               0       5
    sidewinder          0       0

    Setting using a ``Series`` or a ``DataFrame`` sets the values matching the
    index labels, not the index positions.

    >>> shuffled_df = df.loc[["viper", "cobra", "sidewinder"]]
    >>> df.loc[:] += shuffled_df
    >>> df
                max_speed  shield
    cobra              60      20
    viper               0      10
    sidewinder          0       0

    **Getting values on a DataFrame with an index that has integer labels**

    Another example using integers for the index

    >>> df = pd.DataFrame(
    ...     [[1, 2], [4, 5], [7, 8]],
    ...     index=[7, 8, 9],
    ...     columns=["max_speed", "shield"],
    ... )
    >>> df
       max_speed  shield
    7          1       2
    8          4       5
    9          7       8

    Slice with integer labels for rows. As mentioned above, note that both
    the start and stop of the slice are included.

    >>> df.loc[7:9]
       max_speed  shield
    7          1       2
    8          4       5
    9          7       8

    **Getting values with a MultiIndex**

    A number of examples using a DataFrame with a MultiIndex

    >>> tuples = [
    ...     ("cobra", "mark i"),
    ...     ("cobra", "mark ii"),
    ...     ("sidewinder", "mark i"),
    ...     ("sidewinder", "mark ii"),
    ...     ("viper", "mark ii"),
    ...     ("viper", "mark iii"),
    ... ]
    >>> index = pd.MultiIndex.from_tuples(tuples)
    >>> values = [[12, 2], [0, 4], [10, 20], [1, 4], [7, 1], [16, 36]]
    >>> df = pd.DataFrame(values, columns=["max_speed", "shield"], index=index)
    >>> df
                         max_speed  shield
    cobra      mark i           12       2
               mark ii           0       4
    sidewinder mark i           10      20
               mark ii           1       4
    viper      mark ii           7       1
               mark iii         16      36

    Single label. Note this returns a DataFrame with a single index.

    >>> df.loc["cobra"]
             max_speed  shield
    mark i          12       2
    mark ii          0       4

    Single index tuple. Note this returns a Series.

    >>> df.loc[("cobra", "mark ii")]
    max_speed    0
    shield       4
    Name: (cobra, mark ii), dtype: int64

    Single label for row and column. Similar to passing in a tuple, this
    returns a Series.

    >>> df.loc["cobra", "mark i"]
    max_speed    12
    shield        2
    Name: (cobra, mark i), dtype: int64

    Single tuple. Note using ``[[]]`` returns a DataFrame.

    >>> df.loc[[("cobra", "mark ii")]]
                   max_speed  shield
    cobra mark ii          0       4

    Single tuple for the index with a single label for the column

    >>> df.loc[("cobra", "mark i"), "shield"]
    2

    Slice from index tuple to single label

    >>> df.loc[("cobra", "mark i") : "viper"]
                         max_speed  shield
    cobra      mark i           12       2
               mark ii           0       4
    sidewinder mark i           10      20
               mark ii           1       4
    viper      mark ii           7       1
               mark iii         16      36

    Slice from index tuple to index tuple

    >>> df.loc[("cobra", "mark i") : ("viper", "mark ii")]
                        max_speed  shield
    cobra      mark i          12       2
               mark ii          0       4
    sidewinder mark i          10      20
               mark ii          1       4
    viper      mark ii          7       1

    Please see the :ref:`user guide<advanced.advanced_hierarchical>`
    for more details and explanations of advanced indexing.

    **Assignment with Series**

    When assigning a Series to .loc[row_indexer, col_indexer], pandas aligns
    the Series by index labels, not by order or position.

    Series assignment with .loc and index alignment:

    >>> df = pd.DataFrame({"A": [1, 2, 3]}, index=[0, 1, 2])
    >>> s = pd.Series([10, 20], index=[1, 0])  # Note reversed order
    >>> df.loc[:, "B"] = s  # Aligns by index, not order
    >>> df
       A   B
    0  1  20.0
    1  2  10.0
    2  3 NaN
    """

    _takeable: bool = False
    _valid_types = (
        "labels (MUST BE IN THE INDEX), slices of labels (BOTH "
        "endpoints included! Can be slices of integers if the "
        "index is integers), listlike of labels, boolean"
    )

    # -------------------------------------------------------------------
    # Key Checks

    def _validate_key(self, key, axis: Axis) -> None:
        """
        Ensure that key is valid for current indexer.

        Parameters
        ----------
        key : scalar, slice or list-like
            Key requested.
        axis : int
            Dimension on which the indexing is being made.

        Raises
        ------
        TypeError
            If the key (or some element of it) has wrong type.
        IndexError
            If the key (or some element of it) is out of bounds.
        KeyError
            If the key was not found.
        """
        # valid for a collection of labels (we check their presence later)
        # slice of labels (where start-end in labels)
        # slice of integers (only if in the labels)
        # boolean not in slice and with boolean index
        ax = self.obj._get_axis(axis)
        if isinstance(key, bool) and not _holds_bool_label(ax, key):
            raise KeyError(
                f"{key}: boolean label can not be used without a boolean index"
            )

        if isinstance(key, slice) and (
            isinstance(key.start, bool) or isinstance(key.stop, bool)
        ):
            raise TypeError(f"{key}: boolean values can not be used in a slice")

    def _has_valid_setitem_indexer(self, indexer) -> bool:
        return True

    def _is_scalar_access(self, key: tuple[Any, ...]) -> bool:
        """
        Returns
        -------
        bool
        """
        # this is a shortcut accessor to both .loc and .iloc
        # that provide the equivalent access of .at and .iat
        # a) avoid getting things via sections and (to minimize dtype changes)
        # b) provide a performant path
        if len(key) != self.ndim:
            return False

        for i, k in enumerate(key):
            ax = self.obj.axes[i]
            if not (is_scalar(k) or _is_flat_tuple_label(k, ax)):
                return False

            if isinstance(ax, MultiIndex):
                return False

            if isinstance(k, str) and ax._supports_partial_string_indexing:
                # partial string indexing, df.loc['2000', 'A']
                # should not be considered scalar
                return False

            if not ax._index_as_unique:
                return False

        return True

    # -------------------------------------------------------------------
    # MultiIndex Handling

    def _multi_take_opportunity(self, tup: tuple[Any, ...]) -> bool:
        """
        Check whether there is the possibility to use ``_multi_take``.

        Currently the limit is that all axes being indexed, must be indexed with
        list-likes.

        Parameters
        ----------
        tup : tuple
            Tuple of indexers, one per axis.

        Returns
        -------
        bool
            Whether the current indexing,
            can be passed through `_multi_take`.
        """
        if not all(is_list_like_indexer(x) for x in tup):
            return False

        # just too complicated
        return not any(com.is_bool_indexer(x) for x in tup)

    def _multi_take(self, tup: tuple[Any, ...]):
        """
        Create the indexers for the passed tuple of keys, and
        executes the take operation. This allows the take operation to be
        executed all at once, rather than once for each dimension.
        Improving efficiency.

        Parameters
        ----------
        tup : tuple
            Tuple of indexers, one per axis.

        Returns
        -------
        values: same type as the object being indexed
        """
        # GH 836
        d = {
            axis: self._get_listlike_indexer(key, axis)
            for (key, axis) in zip(tup, self.obj._AXIS_ORDERS, strict=True)
        }
        return self.obj._reindex_with_indexers(d, allow_dups=True)

    # -------------------------------------------------------------------

    def _getitem_iterable(self, key, axis: AxisInt):
        """
        Index current object with an iterable collection of keys.

        Parameters
        ----------
        key : iterable
            Targeted labels.
        axis : int
            Dimension on which the indexing is being made.

        Raises
        ------
        KeyError
            If no key was found. Will change in the future to raise if not all
            keys were found.

        Returns
        -------
        scalar, DataFrame, or Series: indexed value(s).
        """
        # we assume that not com.is_bool_indexer(key), as that is
        #  handled before we get here.
        self._validate_key(key, axis)

        # A collection of keys
        keyarr, indexer = self._get_listlike_indexer(key, axis)
        return self.obj._reindex_with_indexers(
            {axis: [keyarr, indexer]}, allow_dups=True
        )

    def _getitem_tuple(self, tup: tuple[Any, ...]):
        if (
            self.axis is None
            and len(tup) > self.ndim
            and _is_flat_tuple_label(tup, self.obj.index)
        ):
            return self._get_label(tup, axis=0)

        with suppress(IndexingError):
            tup = self._expand_ellipsis(tup)
            return self._getitem_lowerdim(tup)

        # no multi-index, so validate all of the indexers
        tup = self._validate_tuple_indexer(tup)

        # ugly hack for GH #836
        if self._multi_take_opportunity(tup):
            return self._multi_take(tup)

        return self._getitem_tuple_same_dim(tup)

    def _get_label(self, label, axis: AxisInt):
        # GH#5567 this will fail if the label is not present in the axis.
        return self.obj.xs(label, axis=axis)

    def _handle_lowerdim_multi_index_axis0(self, tup: tuple[Any, ...]):
        # we have an axis0 multi-index, handle or raise
        axis = self.axis or 0
        try:
            # fast path for series or for tup devoid of slices
            return self._get_label(tup, axis=axis)

        except KeyError as ek:
            # raise KeyError if number of indexers match
            # else IndexingError will be raised
            if self.ndim < len(tup) <= self.obj.index.nlevels:
                raise ek
            raise IndexingError("No label returned") from ek

    def _getitem_axis(self, key, axis: AxisInt):
        key = item_from_zerodim(key)
        if is_iterator(key):
            key = list(key)
        if key is Ellipsis:
            key = slice(None)

        labels = self.obj._get_axis(axis)

        if isinstance(key, tuple) and isinstance(labels, MultiIndex):
            key = tuple(key)

        if isinstance(key, slice):
            self._validate_key(key, axis)
            return self._get_slice_axis(key, axis=axis)
        elif com.is_bool_indexer(key):
            return self._getbool_axis(key, axis=axis)
        elif _is_flat_tuple_label(key, labels):
            return self._get_label(key, axis=axis)
        elif is_list_like_indexer(key):
            # an iterable multi-selection
            if not (isinstance(key, tuple) and isinstance(labels, MultiIndex)):
                if hasattr(key, "ndim") and key.ndim > 1:
                    raise ValueError("Cannot index with multidimensional key")

                return self._getitem_iterable(key, axis=axis)

            # nested tuple slicing
            if is_nested_tuple(key, labels):
                locs = labels._get_locs(key)
                indexer: list[slice | npt.NDArray[np.intp]] = [slice(None)] * self.ndim
                indexer[axis] = locs
                result = self.obj.iloc[tuple(indexer)]

                # GH#18631 Drop levels that were indexed with scalars,
                # but only when the key has no slices or bool indexers.
                # Dropping scalar levels in the presence of slices would
                # be correct in principle, but many internal operations
                # (e.g. stack/unstack) rely on the current behavior.
                has_slice_or_mask = any(
                    isinstance(k, slice) or com.is_bool_indexer(k) for k in key
                )
                if not has_slice_or_mask:
                    levels_to_drop = []
                    for idx, k in enumerate(key):
                        if not is_list_like(k):
                            levels_to_drop.append(idx)
                        elif isinstance(k, tuple):
                            # GH#27591 A tuple might be a single label
                            # in this level rather than a sequence of labels
                            try:
                                labels.levels[idx].get_loc(k)
                                levels_to_drop.append(idx)
                            except KeyError:
                                pass
                    if levels_to_drop:
                        if len(levels_to_drop) >= labels.nlevels:
                            # All levels are scalar-indexed; reduce
                            # dimensionality instead of droplevel (which
                            # cannot remove every level).
                            result = result._ixs(0, axis=axis)
                        else:
                            result = result.droplevel(levels_to_drop, axis=axis)

                return result

        # fall thru to straight lookup
        self._validate_key(key, axis)
        return self._get_label(key, axis=axis)

    def _get_slice_axis(self, slice_obj: slice, axis: AxisInt):
        """
        This is pretty simple as we just have to deal with labels.
        """
        # caller is responsible for ensuring non-None axis
        obj = self.obj
        if not need_slice(slice_obj):
            return obj.copy(deep=False)

        labels = obj._get_axis(axis)
        indexer = labels.slice_indexer(slice_obj.start, slice_obj.stop, slice_obj.step)

        if isinstance(indexer, slice):
            return self.obj._slice(indexer, axis=axis)
        else:
            # DatetimeIndex overrides Index.slice_indexer and may
            #  return a DatetimeIndex instead of a slice object.
            return self.obj.take(indexer, axis=axis)

    def _convert_to_indexer(self, key, axis: AxisInt):
        """
        Convert indexing key into something we can use to do actual fancy
        indexing on an ndarray.

        Examples
        ix[:5] -> slice(0, 5)
        ix[[1,2,3]] -> [1,2,3]
        ix[['foo', 'bar', 'baz']] -> [i, j, k] (indices of foo, bar, baz)

        Going by Zen of Python?
        'In the face of ambiguity, refuse the temptation to guess.'
        raise AmbiguousIndexError with integer labels?
        - No, prefer label-based indexing
        """
        labels = self.obj._get_axis(axis)

        if isinstance(key, slice):
            return labels._convert_slice_indexer(key, kind="loc")

        if _is_flat_tuple_label(key, labels):
            return labels.get_loc(key)

        if (
            isinstance(key, tuple)
            and not isinstance(labels, MultiIndex)
            and self.ndim < 2
            and len(key) > 1
        ):
            raise IndexingError("Too many indexers")

        # Slices are not valid keys passed in by the user,
        # even though they are hashable in Python 3.12
        contains_slice = False
        if isinstance(key, tuple):
            contains_slice = any(isinstance(v, slice) for v in key)

        if is_scalar(key) or (
            isinstance(labels, MultiIndex) and is_hashable(key) and not contains_slice
        ):
            # Otherwise get_loc will raise InvalidIndexError

            # if we are a label return me
            try:
                return labels.get_loc(key)
            except LookupError:
                if isinstance(key, tuple) and isinstance(labels, MultiIndex):
                    if len(key) == labels.nlevels:
                        return {"key": key}
                    raise
            except InvalidIndexError:
                # GH35015, using datetime as column indices raises exception
                if not isinstance(labels, MultiIndex):
                    raise
            except ValueError:
                if not is_integer(key):
                    raise
                return {"key": key}

        if is_nested_tuple(key, labels):
            if self.ndim == 1 and any(isinstance(k, tuple) for k in key):
                # GH#35349 Raise if tuple in tuple for series
                raise IndexingError("Too many indexers")
            return labels.get_locs(key)

        elif is_list_like_indexer(key):
            if is_iterator(key):
                key = list(key)

            if com.is_bool_indexer(key):
                key = check_bool_indexer(labels, key)
                return key
            else:
                return self._get_listlike_indexer(key, axis)[1]
        else:
            try:
                return labels.get_loc(key)
            except LookupError:
                # allow a not found key only if we are a setter
                if not is_list_like_indexer(key):
                    return {"key": key}
                raise

    def _get_listlike_indexer(self, key, axis: AxisInt):
        """
        Transform a list-like of keys into a new index and an indexer.

        Parameters
        ----------
        key : list-like
            Targeted labels.
        axis:  int
            Dimension on which the indexing is being made.

        Raises
        ------
        KeyError
            If at least one key was requested but none was found.

        Returns
        -------
        keyarr: Index
            New index (coinciding with 'key' if the axis is unique).
        values : array-like
            Indexer for the return object, -1 denotes keys not found.
        """
        ax = self.obj._get_axis(axis)
        axis_name = self.obj._get_axis_name(axis)

        keyarr, indexer = ax._get_indexer_strict(key, axis_name)

        return keyarr, indexer


class _iLocIndexer(_LocationIndexer):
    """
    Purely integer-location based indexing for selection by position.

    .. versionchanged:: 3.0

       Callables which return a tuple are deprecated as input.

    ``.iloc[]`` is primarily integer position based (from ``0`` to
    ``length-1`` of the axis), but may also be used with a boolean
    array.

    Allowed inputs are:

    - An integer, e.g. ``5``.
    - A list or array of integers, e.g. ``[4, 3, 0]``.
    - A slice object with ints, e.g. ``1:7``.
    - A boolean array.
    - A ``callable`` function with one argument (the calling Series or
      DataFrame) and that returns valid output for indexing (one of the above).
      This is useful in method chains, when you don't have a reference to the
      calling object, but would like to base your selection on
      some value.
    - A tuple of row and column indexes. The tuple elements consist of one of the
      above inputs, e.g. ``(0, 1)``.

    ``.iloc`` will raise ``IndexError`` if a requested indexer is
    out-of-bounds, except *slice* indexers which allow out-of-bounds
    indexing (this conforms with python/numpy *slice* semantics).

    See more at :ref:`Selection by Position <indexing.integer>`.

    See Also
    --------
    DataFrame.iat : Fast integer location scalar accessor.
    DataFrame.loc : Purely label-location based indexer for selection by label.
    Series.iloc : Purely integer-location based indexing for
                   selection by position.

    Examples
    --------
    >>> mydict = [
    ...     {"a": 1, "b": 2, "c": 3, "d": 4},
    ...     {"a": 100, "b": 200, "c": 300, "d": 400},
    ...     {"a": 1000, "b": 2000, "c": 3000, "d": 4000},
    ... ]
    >>> df = pd.DataFrame(mydict)
    >>> df
          a     b     c     d
    0     1     2     3     4
    1   100   200   300   400
    2  1000  2000  3000  4000

    **Indexing just the rows**

    With a scalar integer.

    >>> type(df.iloc[0])
    <class 'pandas.Series'>
    >>> df.iloc[0]
    a    1
    b    2
    c    3
    d    4
    Name: 0, dtype: int64

    With a list of integers.

    >>> df.iloc[[0]]
       a  b  c  d
    0  1  2  3  4
    >>> type(df.iloc[[0]])
    <class 'pandas.DataFrame'>

    >>> df.iloc[[0, 1]]
         a    b    c    d
    0    1    2    3    4
    1  100  200  300  400

    With a `slice` object.

    >>> df.iloc[:3]
          a     b     c     d
    0     1     2     3     4
    1   100   200   300   400
    2  1000  2000  3000  4000

    With a boolean mask the same length as the index.

    >>> df.iloc[[True, False, True]]
          a     b     c     d
    0     1     2     3     4
    2  1000  2000  3000  4000

    With a callable, useful in method chains. The `x` passed
    to the ``lambda`` is the DataFrame being sliced. This selects
    the rows whose index label even.

    >>> df.iloc[lambda x: x.index % 2 == 0]
          a     b     c     d
    0     1     2     3     4
    2  1000  2000  3000  4000

    **Indexing both axes**

    You can mix the indexer types for the index and columns. Use ``:`` to
    select the entire axis.

    With scalar integers.

    >>> df.iloc[0, 1]
    2

    With lists of integers.

    >>> df.iloc[[0, 2], [1, 3]]
          b     d
    0     2     4
    2  2000  4000

    With `slice` objects.

    >>> df.iloc[1:3, 0:3]
          a     b     c
    1   100   200   300
    2  1000  2000  3000

    With a boolean array whose length matches the columns.

    >>> df.iloc[:, [True, False, True, False]]
          a     c
    0     1     3
    1   100   300
    2  1000  3000

    With a callable function that expects the Series or DataFrame.

    >>> df.iloc[:, lambda df: [0, 2]]
          a     c
    0     1     3
    1   100   300
    2  1000  3000
    """

    _valid_types = (
        "integer, integer slice (START point is INCLUDED, END "
        "point is EXCLUDED), listlike of integers, boolean array"
    )
    _takeable = True

    # -------------------------------------------------------------------
    # Key Checks

    def _validate_key(self, key, axis: AxisInt) -> None:
        if com.is_bool_indexer(key):
            if hasattr(key, "index") and isinstance(key.index, Index):
                if key.index.inferred_type == "integer":
                    return
                raise ValueError(
                    "iLocation based boolean indexing cannot use an indexable as a mask"
                )
            return

        if isinstance(key, slice):
            return
        elif is_integer(key):
            self._validate_integer(key, axis)
        elif isinstance(key, tuple):
            # a tuple should already have been caught by this point
            # so don't treat a tuple as a valid indexer
            raise IndexingError("Too many indexers")
        elif is_list_like_indexer(key):
            if isinstance(key, ABCSeries):
                arr = key._values
            elif is_array_like_deprecate_non_pandas(key):
                arr = key
            else:
                arr = np.array(key)
            len_axis = len(self.obj._get_axis(axis))

            # check that the key has a numeric dtype
            if not is_numeric_dtype(arr.dtype):
                raise IndexError(f".iloc requires numeric indexers, got {arr}")

            if len(arr):
                if isinstance(arr.dtype, ExtensionDtype):
                    arr_max = arr._reduce("max")
                    arr_min = arr._reduce("min")
                else:
                    arr_max = np.max(arr)
                    arr_min = np.min(arr)

                # check that the key does not exceed the maximum size
                if arr_max >= len_axis or arr_min < -len_axis:
                    raise IndexError("positional indexers are out-of-bounds")
        else:
            raise ValueError(f"Can only index by location with a [{self._valid_types}]")

    def _has_valid_setitem_indexer(self, indexer) -> bool:
        """
        Validate that a positional indexer cannot enlarge its target
        will raise if needed, does not modify the indexer externally.

        Returns
        -------
        bool
        """
        if isinstance(indexer, dict):
            raise IndexError("iloc cannot enlarge its target object")

        if isinstance(indexer, ABCDataFrame):
            raise TypeError(
                "DataFrame indexer for .iloc is not supported. "
                "Consider using .loc with a DataFrame indexer for automatic alignment.",
            )

        if not isinstance(indexer, tuple):
            indexer = _tuplify(self.ndim, indexer)

        for ax, i in zip(self.obj.axes, indexer, strict=False):
            if isinstance(i, slice):
                # should check the stop slice?
                pass
            elif is_list_like_indexer(i):
                # should check the elements?
                pass
            elif is_integer(i):
                if i >= len(ax):
                    raise IndexError("iloc cannot enlarge its target object")
            elif isinstance(i, dict):
                raise IndexError("iloc cannot enlarge its target object")

        return True

    def _is_scalar_access(self, key: tuple[Any, ...]) -> bool:
        """
        Returns
        -------
        bool
        """
        # this is a shortcut accessor to both .loc and .iloc
        # that provide the equivalent access of .at and .iat
        # a) avoid getting things via sections and (to minimize dtype changes)
        # b) provide a performant path
        if len(key) != self.ndim:
            return False

        return all(is_integer(k) for k in key)

    def _validate_integer(self, key: int | np.integer, axis: AxisInt) -> None:
        """
        Check that 'key' is a valid position in the desired axis.

        Parameters
        ----------
        key : int
            Requested position.
        axis : int
            Desired axis.

        Raises
        ------
        IndexError
            If 'key' is not a valid position in axis 'axis'.
        """
        len_axis = len(self.obj._get_axis(axis))
        if key >= len_axis or key < -len_axis:
            raise IndexError("single positional indexer is out-of-bounds")

    # -------------------------------------------------------------------

    def _getitem_tuple(self, tup: tuple[Any, ...]):
        tup = self._validate_tuple_indexer(tup)
        with suppress(IndexingError):
            return self._getitem_lowerdim(tup)

        return self._getitem_tuple_same_dim(tup)

    def _get_list_axis(self, key, axis: AxisInt):
        """
        Return Series values by list or array of integers.

        Parameters
        ----------
        key : list-like positional indexer
        axis : int

        Returns
        -------
        Series object

        Notes
        -----
        `axis` can only be zero.
        """
        try:
            return self.obj.take(key, axis=axis)
        except IndexError as err:
            # re-raise with different error message, e.g. test_getitem_ndarray_3d
            raise IndexError("positional indexers are out-of-bounds") from err

    def _getitem_axis(self, key, axis: AxisInt):
        if key is Ellipsis:
            key = slice(None)
        elif isinstance(key, ABCDataFrame):
            raise IndexError(
                "DataFrame indexer is not allowed for .iloc\n"
                "Consider using .loc for automatic alignment."
            )

        if isinstance(key, slice):
            return self._get_slice_axis(key, axis=axis)

        if is_iterator(key):
            key = list(key)

        if isinstance(key, list):
            key = np.asarray(key)

        if com.is_bool_indexer(key):
            self._validate_key(key, axis)
            return self._getbool_axis(key, axis=axis)

        # a list of integers
        elif is_list_like_indexer(key):
            return self._get_list_axis(key, axis=axis)

        # a single integer
        else:
            key = item_from_zerodim(key)
            if not is_integer(key):
                raise TypeError("Cannot index by location index with a non-integer key")

            # validate the location
            self._validate_integer(key, axis)

            return self.obj._ixs(key, axis=axis)

    def _get_slice_axis(self, slice_obj: slice, axis: AxisInt):
        # caller is responsible for ensuring non-None axis
        obj = self.obj

        if not need_slice(slice_obj):
            return obj.copy(deep=False)

        labels = obj._get_axis(axis)
        labels._validate_positional_slice(slice_obj)
        return self.obj._slice(slice_obj, axis=axis)

    def _convert_to_indexer(self, key: T, axis: AxisInt) -> T:
        """
        Much simpler as we only have to deal with our valid types.
        """
        return key

    def _get_setitem_indexer(self, key):
        # GH#32257 Fall through to let numpy do validation
        if is_iterator(key):
            key = list(key)

        if self.axis is not None:
            key = _tupleize_axis_indexer(self.ndim, self.axis, key)

        return key

    # -------------------------------------------------------------------

    def _decide_split_path(self, indexer, value) -> bool:
        """
        Decide whether we will take a block-by-block path.
        """
        take_split_path = not self.obj._mgr.is_single_block

        if not take_split_path and isinstance(value, ABCDataFrame):
            info_axis = self.obj._info_axis_number
            if (
                isinstance(indexer, tuple)
                and len(indexer) == self.ndim == 2
                and is_integer(indexer[info_axis])
            ):
                # GH#58482 setting a scalar column with a DataFrame value must
                # go through the split path to align columns and series properly
                take_split_path = True
            else:
                # Avoid cast of values
                take_split_path = not value._mgr.is_single_block

        # if there is only one block/type, still have to take split path
        # unless the block is one-dimensional or it can hold the value
        if not take_split_path and len(self.obj._mgr.blocks) and self.ndim > 1:
            # in case of dict, keys are indices
            val = list(value.values()) if isinstance(value, dict) else value
            arr = self.obj._mgr.blocks[0].values
            take_split_path = not can_hold_element(
                arr, extract_array(val, extract_numpy=True)
            )

        # if we have any multi-indexes that have non-trivial slices
        # (not null slices) then we must take the split path, xref
        # GH 10360, GH 27841
        if isinstance(indexer, tuple) and len(indexer) == len(self.obj.axes):
            for i, ax in zip(indexer, self.obj.axes, strict=True):
                if isinstance(ax, MultiIndex) and not (
                    is_integer(i) or com.is_null_slice(i)
                ):
                    take_split_path = True
                    break

        # GH#44103 - setting a scalar row across columns with a list-like
        # value must go through the split path so each column gets its
        # corresponding scalar value.  Restricted to ExtensionArray blocks:
        # the non-split path already handles the others correctly (GH#65241).
        if (
            not take_split_path
            and isinstance(indexer, tuple)
            and len(indexer) == 2
            and is_integer(indexer[0])
            and not is_integer(indexer[1])
            and is_list_like(value)
            and not isinstance(value, (ABCSeries, ABCDataFrame))
            # not take_split_path guarantees exactly one block
            and self.obj._mgr.blocks[0].is_extension
        ):
            take_split_path = True

        return take_split_path

    def _setitem_new_column(self, indexer, key, value, name: str) -> None:
        """
        _setitem_with_indexer cases that can go through DataFrame.__setitem__.
        """
        # GH#65418 a dict is a label->value mapping; treat it as a Series so it
        #  is aligned by key like the non-expansion paths, rather than being
        #  sanitized positionally into its keys.
        if isinstance(value, dict):
            from pandas import Series

            value = Series(value)

        # add the new item, and set the value
        # must have all defined axes if we have a scalar
        # or a list-like on the non-info axes if we have a
        # list-like
        if not len(self.obj):
            if not is_list_like_indexer(value):
                raise ValueError(
                    "cannot set a frame with no defined index and a scalar"
                )
            self.obj[key] = value
            return

        # add a new item with the dtype setup
        if com.is_null_slice(indexer[0]):
            # We are setting an entire column
            self.obj[key] = value
            return
        elif is_array_like_deprecate_non_pandas(value):
            # GH#42099
            arr = extract_array(value, extract_numpy=True)
            taker = -1 * np.ones(len(self.obj), dtype=np.intp)
            empty_value = algos.take_nd(arr, taker)
            if not isinstance(value, ABCSeries):
                # if not Series (in which case we need to align),
                #  we can short-circuit
                if (
                    isinstance(arr, np.ndarray)
                    and arr.ndim == 1
                    and len(arr) == 1
                    and empty_value.dtype != object
                ):
                    # Not for object dtype, where a cell can hold the array. GH#53565
                    arr = arr[0]
                empty_value[indexer[0]] = arr
                self.obj[key] = empty_value
                return

            self.obj[key] = empty_value
        elif not is_list_like(value):
            self.obj[key] = construct_1d_array_from_inferred_fill_value(
                value, len(self.obj)
            )
        else:
            # GH#42099 list-like (non-array-like): convert to an array first
            #  so we can preserve dtype the same way as the is_array_like path
            arr = sanitize_array(value, Index(range(len(value))), copy=False)
            if is_integer(indexer[0]) and (
                is_object_dtype(arr.dtype) or isinstance(arr.dtype, StringDtype)
            ):
                # GH#30649 the single cell holds the list-like itself, as in an
                #  existing object column
                empty_value = np.full(len(self.obj), np.nan, dtype=object)
                empty_value[indexer[0]] = value
                self.obj[key] = empty_value
                return
            taker = -1 * np.ones(len(self.obj), dtype=np.intp)
            empty_value = algos.take_nd(arr, taker)
            if (
                arr.ndim == 1
                and len(arr) == 1
                and (isinstance(arr, np.ndarray) or is_integer(indexer[0]))
            ):
                # GH#46268 a length-1 value is unpacked
                arr = arr[0]
            empty_value[indexer[0]] = arr
            self.obj[key] = empty_value
            return

        new_indexer = convert_from_missing_indexer_tuple(indexer, self.obj.axes)
        self._setitem_with_indexer(new_indexer, value, name)

        return

    def _setitem_with_indexer(self, indexer, value, name: str = "iloc") -> None:
        """
        _setitem_with_indexer is for setting values on a Series/DataFrame
        using positional indexers.

        If the relevant keys are not present, the Series/DataFrame may be
        expanded.
        """
        info_axis = self.obj._info_axis_number
        take_split_path = self._decide_split_path(indexer, value)

        if isinstance(indexer, tuple):
            nindexer = []
            for i, idx in enumerate(indexer):
                idx, missing = convert_missing_indexer(idx)
                if missing:
                    # reindex the axis to the new value
                    # and set inplace
                    key = idx

                    # if this is the items axes, then take the main missing
                    # path first
                    # this correctly sets the dtype
                    # essentially this separates out the block that is needed
                    # to possibly be modified
                    if self.ndim > 1 and i == info_axis:
                        self._setitem_new_column(indexer, key, value, name=name)
                        return

                    # reindex the axis
                    index = self.obj._get_axis(i)
                    maybe_warn_multiindex_expansion(
                        index,
                        key,
                        target="row on a DataFrame",
                        hint="Use a full-length tuple key instead.",
                    )
                    labels = index.insert(len(index), key)

                    # We are expanding the Series/DataFrame values to match
                    #  the length of the new index `labels`.  GH#40096 ensure
                    #  this is valid even if the index has duplicates.
                    taker = np.arange(len(index) + 1, dtype=np.intp)
                    taker[-1] = -1
                    reindexers = {i: (labels, taker)}
                    new_obj = self.obj._reindex_with_indexers(
                        reindexers, allow_dups=True
                    )
                    self.obj._mgr = new_obj._mgr

                    nindexer.append(labels.get_loc(key))

                else:
                    nindexer.append(idx)

            indexer = tuple(nindexer)
        else:
            indexer, missing = convert_missing_indexer(indexer)

            if missing:
                self._setitem_with_indexer_missing(indexer, value)
                return

        if name == "loc":
            # must come after setting of missing
            indexer, value = self._maybe_mask_setitem_value(indexer, value)

        # align and set the values
        if take_split_path:
            # We have to operate column-wise
            self._setitem_with_indexer_split_path(indexer, value, name)
        else:
            self._setitem_single_block(indexer, value, name)

        self._maybe_warn_object_columns_kept(indexer, value, name)

    def _maybe_warn_object_columns_kept(self, indexer, value, name: str) -> None:
        """
        Warn if typed values were set in place into entire object-dtype columns,
        which therefore stayed object. GH#52593
        """
        # only (rows, columns) keys; row-only keys like df[:] = values are
        #  deliberately in-place
        if not (self.ndim == 2 and isinstance(indexer, tuple) and len(indexer) == 2):
            return
        rows = indexer[0]
        nrows = len(self.obj)
        # unlike com.is_full_slice, also accepts e.g. slice(None, nrows)
        if not (isinstance(rows, slice) and rows.indices(nrows) == (0, nrows, 1)):
            return

        positions = np.asarray(self._ensure_iterable_column_indexer(indexer[1]))
        if positions.dtype.kind not in "iu":
            return
        mgr = self.obj._mgr
        # only look up the blocks being set, not every block in the frame
        blknos = mgr.blknos[positions]
        object_blknos = [
            blkno for blkno in np.unique(blknos) if mgr.blocks[blkno].dtype == object
        ]
        is_object = np.isin(blknos, object_blknos)
        if not is_object.any():
            return

        if isinstance(value, ABCDataFrame):
            if name == "iloc":
                if value.shape[1] != len(positions):
                    return
                dtypes = list(value.dtypes._values[is_object])
            elif value.columns.is_unique:
                labels = self.obj.columns[positions[is_object]]
                value_dtypes = value.dtypes
                dtypes = [value_dtypes[lab] for lab in labels if lab in value.columns]
            else:
                return
        elif is_list_like(value) and hasattr(value, "dtype"):
            dtypes = [value.dtype]
        else:
            return

        if any(dtype != object for dtype in dtypes):
            warnings.warn(
                "Setting non-object values into entire object-dtype column(s) "
                "with `.loc`/`.iloc` sets them in place and keeps object dtype. To "
                "replace the column(s) with the values' dtype, use "
                "`df[cols] = values` instead.",
                UserWarning,
                stacklevel=find_stack_level(),
            )

    def _setitem_with_indexer_split_path(self, indexer, value, name: str):
        """
        Setitem column-wise.
        """
        # Above we only set take_split_path to True for 2D cases
        assert self.ndim == 2

        if not isinstance(indexer, tuple):
            indexer = _tuplify(self.ndim, indexer)
        if len(indexer) > self.ndim:
            raise IndexError("too many indices for array")
        if isinstance(indexer[0], np.ndarray) and indexer[0].ndim > 2:
            raise ValueError(r"Cannot set values with ndim > 2")

        if (isinstance(value, ABCSeries) and name != "iloc") or isinstance(value, dict):
            from pandas import Series

            value = self._align_series(indexer, Series(value))

        # Ensure we have something we can iterate over
        info_axis = indexer[1]
        ilocs = self._ensure_iterable_column_indexer(info_axis)

        pi = indexer[0]
        lplane_indexer = length_of_indexer(pi, self.obj.index)
        # lplane_indexer gives the expected length of obj[indexer[0]]

        # we need an iterable, with an ndim of at least 1
        # eg. don't pass through np.array(0)
        if is_list_like_indexer(value) and getattr(value, "ndim", 1) > 0:
            if isinstance(value, ABCDataFrame):
                self._setitem_with_indexer_frame_value(indexer, value, name)

            elif self._is_scalar_access(indexer) and is_object_dtype(
                self.obj.dtypes._values[ilocs[0]]
            ):
                # We are setting nested data into a single cell, only possible
                #  for object dtype. Bypasses length checks, and precedes the
                #  2-D check to match the single-block path. GH#69152
                self._setitem_single_column(ilocs[0], value, pi)

            elif (
                is_scalar(pi)
                and len(value) == len(ilocs)
                and getattr(value, "ndim", 1) == 1
            ):
                # One row: one element per column even if the elements are
                #  nested, matching the single-block path. GH#72446
                for loc, v in zip(ilocs, value, strict=True):
                    self._setitem_single_column(loc, v, pi)

            elif _is_2d_value_for_columns(value, len(ilocs)):
                self._setitem_with_indexer_2d_value(indexer, value)

            elif len(ilocs) == 1 and lplane_indexer == len(value) and not is_scalar(pi):
                # We are setting multiple rows in a single column.
                self._setitem_single_column(ilocs[0], value, pi)

            elif len(ilocs) == 1 and 0 != lplane_indexer != len(value):
                # We are trying to set N values into M entries of a single
                #  column, which is invalid for N != M
                # Exclude zero-len for e.g. boolean masking that is all-false

                if len(value) == 1 and not is_integer(info_axis):
                    # This is a case like df.iloc[:3, [1]] = [0]
                    #  where we treat as df.iloc[:3, 1] = 0
                    return self._setitem_with_indexer((pi, info_axis[0]), value[0])

                raise ValueError(
                    "Must have equal len keys and value when setting with an iterable"
                )

            elif lplane_indexer == 0 and len(value) == len(self.obj.index):
                # We get here in one case via .loc with an all-False mask
                pass

            elif len(ilocs) == 1 and com.is_null_slice(pi) and len(self.obj) == 0:
                # This is a setitem-with-expansion, see
                #  test_loc_setitem_empty_append_expands_rows_mixed_dtype
                # e.g. df = DataFrame(columns=["x", "y"])
                #  df["x"] = df["x"].astype(np.int64)
                #  df.loc[:, "x"] = [1, 2, 3]
                # Checked before the single-row case so a length-1 value
                #  enlarges too, GH#56203
                self._setitem_single_column(ilocs[0], value, pi)

            elif len(ilocs) == len(value):
                # We are setting multiple columns in a single row.
                for loc, v in zip(ilocs, value, strict=True):
                    self._setitem_single_column(loc, v, pi)

            else:
                raise ValueError(
                    "Must have equal len keys and value when setting with an iterable"
                )

        else:
            # scalar value
            for loc in ilocs:
                self._setitem_single_column(loc, value, pi)

    def _setitem_with_indexer_2d_value(self, indexer, value) -> None:
        # We get here with a 2D value (array-like or list-of-lists),
        # excluding DataFrame which goes through _setitem_with_indexer_frame_value
        pi = indexer[0]
        ilocs = self._ensure_iterable_column_indexer(indexer[1])

        if not isinstance(value, list) and not is_array_like_deprecate_non_pandas(
            value
        ):
            value = np.asarray(value)

        msg = "Must have equal len keys and value when setting with an ndarray"
        if is_scalar(pi) and len(value) != 1:
            # a scalar row key takes exactly one row
            raise ValueError(msg)
        width = len(value[0]) if isinstance(value, list) else value.shape[1]
        if width not in (1, len(ilocs)):
            raise ValueError(msg)
        if width == 1 and len(ilocs) > 1:
            # broadcast only a single row or one row per selected row
            nrows = length_of_indexer(pi, self.obj.index)
            if len(value) not in (1, nrows):
                raise ValueError(msg)
        if isinstance(value, list):
            rows = []
            for row in value:
                if len(row) != width:
                    raise ValueError(msg)
                if type(row) is not list:
                    row = _positional_row(row)
                rows.append(row)
            value = rows

        for i, loc in enumerate(ilocs):
            # a one-column value broadcasts across every column, as numpy
            #  does on the single-block path
            pos = 0 if width == 1 else i
            if isinstance(value, list):
                value_col = [row[pos] for row in value]
            else:
                value_col = value[:, pos]
                if isinstance(value_col, np.ndarray) and _is_single_row_key(indexer):
                    # an object cell would otherwise hold a length-1 array or list
                    value_col = value_col[0]
                elif is_object_dtype(value_col.dtype):
                    value_col = value_col.tolist()
            self._setitem_single_column(loc, value_col, pi)

        if _is_single_row_key(indexer):
            _warn_2d_value_for_row()

    def _setitem_with_indexer_frame_value(
        self, indexer, value: DataFrame, name: str
    ) -> None:
        ilocs = self._ensure_iterable_column_indexer(indexer[1])

        sub_indexer = list(indexer)
        pi = indexer[0]

        multiindex_indexer = isinstance(self.obj.columns, MultiIndex)

        unique_cols = value.columns.is_unique

        # We do not want to align the value in case of iloc GH#37728
        if name == "iloc":
            for i, loc in enumerate(ilocs):
                val = value.iloc[:, i]
                self._setitem_single_column(loc, val, pi)

        elif not unique_cols and value.columns.equals(self.obj.columns):
            # We assume we are already aligned, see
            # test_iloc_setitem_frame_duplicate_columns_multiple_blocks
            for loc in ilocs:
                item = self.obj.columns[loc]
                if item in value:
                    sub_indexer[1] = item
                    val = self._align_series(
                        tuple(sub_indexer),
                        value.iloc[:, loc],
                        multiindex_indexer,
                    )
                else:
                    val = np.nan

                self._setitem_single_column(loc, val, pi)

        elif not unique_cols:
            raise ValueError("Setting with non-unique columns is not allowed.")

        else:
            for loc in ilocs:
                item = self.obj.columns[loc]
                if item in value:
                    sub_indexer[1] = item
                    ser = value[item]
                    val = self._align_series(
                        tuple(sub_indexer),
                        ser,
                        multiindex_indexer,
                    )
                    # If _align_series did not need to reindex, pass the
                    # original Series so that _setitem_single_column can
                    # preserve CoW ref tracking through isetitem.
                    if val is ser._values:
                        val = ser
                else:
                    val = np.nan

                self._setitem_single_column(loc, val, pi)

        if _is_single_row_key(indexer):
            _warn_2d_value_for_row()

    def _setitem_single_column(self, loc: int, value, plane_indexer) -> None:
        """

        Parameters
        ----------
        loc : int
            Indexer for column position
        plane_indexer : int, slice, listlike[int]
            The indexer we use for setitem along axis=0.
        """
        pi = plane_indexer

        is_full_setter = com.is_null_slice(pi) or com.is_full_slice(pi, len(self.obj))

        is_null_setter = com.is_empty_slice(pi) or (
            is_array_like_deprecate_non_pandas(pi) and len(pi) == 0
        )

        if is_null_setter:
            # no-op, don't cast dtype later
            return

        elif is_full_setter:
            if (
                self.obj.empty
                and is_list_like(value)
                and isinstance(value, abc.Sized)
                and len(value)
            ):
                # Enlarge to fit the value, including length 1 which would
                #  otherwise broadcast into zero rows, GH#56203
                self.obj.isetitem(loc, value)
                return
            try:
                self.obj._mgr.column_setitem(
                    loc, plane_indexer, value, inplace_only=True
                )
            except (ValueError, TypeError, LossySetitemError) as exc:
                # If we're setting an entire column and we can't do it inplace,
                #  then we can use value's dtype (or inferred dtype)
                #  instead of object
                dtype = self.obj.dtypes.iloc[loc]
                if dtype not in (np.void, object) and not self.obj.empty:
                    # - Exclude np.void, as that is a special case for expansion.
                    #   We want to raise for
                    #       df = pd.DataFrame({'a': [1, 2]})
                    #       df.loc[:, 'a'] = .3
                    #   but not for
                    #       df = pd.DataFrame({'a': [1, 2]})
                    #       df.loc[:, 'b'] = .3
                    # - Exclude `object`, as then no upcasting happens.
                    # - Exclude an empty frame, as then there's nothing
                    #   to be inconsistent with.
                    raise TypeError(
                        INVALID_SETITEM_VALUE.format(value=value, dtype=dtype)
                    ) from exc
                self.obj.isetitem(loc, value)
        else:
            # set value into the column (first attempting to operate inplace, then
            #  falling back to casting if necessary)
            dtype = self.obj.dtypes.iloc[loc]
            if dtype == np.void:
                # This means we're expanding, with multiple columns, e.g.
                #     df = pd.DataFrame({'A': [1,2,3], 'B': [4,5,6]})
                #     df.loc[df.index <= 2, ['F', 'G']] = (1, 'abc')
                # Columns F and G will initially be set to np.void.
                # Here, we replace those temporary `np.void` columns with
                # columns of the appropriate dtype, based on `value`.
                new_arr = construct_1d_array_from_inferred_fill_value(
                    value, len(self.obj)
                )
                self.obj.isetitem(loc, new_arr)
            self.obj._mgr.column_setitem(loc, plane_indexer, value)

    def _setitem_single_block(self, indexer, value, name: str) -> None:
        """
        _setitem_with_indexer for the case when we have a single Block.
        """
        from pandas import Series

        if (isinstance(value, ABCSeries) and name != "iloc") or isinstance(value, dict):
            # TODO(EA): ExtensionBlock.setitem this causes issues with
            # setting for extensionarrays that store dicts. Need to decide
            # if it's worth supporting that.
            value = self._align_series(indexer, Series(value))

        info_axis = self.obj._info_axis_number
        item_labels = self.obj._get_axis(info_axis)
        if isinstance(indexer, tuple):
            # GH#71378 convert to ndarray so e.g. an EA key takes the cross
            #  product below like a list key does
            indexer = tuple(
                np.asarray(key)
                if is_list_like(key)
                and not isinstance(
                    key, (tuple, list, range, np.ndarray, ABCSeries, Index)
                )
                else key
                for key in indexer
            )

            # if we are setting on the info axis ONLY
            # set using those methods to avoid block-splitting
            # logic here
            if (
                self.ndim == len(indexer) == 2
                and is_integer(indexer[1])
                and com.is_null_slice(indexer[0])
            ):
                col = item_labels[indexer[info_axis]]
                if len(item_labels.get_indexer_for([col])) == 1:
                    # e.g. test_loc_setitem_empty_append_expands_rows
                    loc = item_labels.get_loc(col)
                    self._setitem_single_column(loc, value, indexer[0])
                    return

            if (
                self.ndim == 2
                and len(indexer) == 2
                and self.obj.shape[1] > 1
                and not com.is_null_slice(indexer[1])
                and not isinstance(value, ABCDataFrame)
                and not can_hold_element(
                    self.obj._mgr.blocks[0].values,
                    extract_array(value, extract_numpy=True),
                )
            ):
                self._setitem_with_indexer_split_path(indexer, value, name)
                return

            if (
                self.ndim == 2
                and len(indexer) == 2
                # an integer column key drops the column axis, so the selection
                #  stays 1-D and numpy broadcasts the value into it just fine
                and not is_integer(indexer[1])
                and not is_scalar(indexer[0])
                and not isinstance(value, ABCDataFrame)
                and is_list_like_indexer(value)
                and getattr(value, "ndim", 1) == 1
                # length_of_indexer below measures only these, and only in
                #  one dimension; every other row key (tuple, 0-d or 2-D
                #  ndarray) has to keep taking the whole-block path,
                #  which reports its own, clearer errors.  GH#68021
                and isinstance(
                    indexer[0], (slice, range, list, np.ndarray, ABCSeries, ABCIndex)
                )
                and getattr(indexer[0], "ndim", 1) == 1
            ):
                ilocs = self._ensure_iterable_column_indexer(indexer[1])
                if len(ilocs) == 1 and not _is_2d_value_for_columns(value, 1):
                    # _ensure_iterable_column_indexer leaves a non-ndarray
                    #  boolean key alone, so ilocs[0] can be True rather than a
                    #  position; that is not ours to set column-wise
                    loc = ilocs[0]
                    if is_integer(loc):
                        nrows = length_of_indexer(indexer[0], self.obj.index)
                        if nrows == len(value):
                            # GH#68021 the cross-product selection is (N, 1) but
                            #  the value is 1-D of length N, which numpy cannot
                            #  broadcast into it.  Set the single column row-wise,
                            #  as the split path does.
                            self._setitem_single_column(int(loc), value, indexer[0])
                            return

            indexer = maybe_convert_ix(*indexer)  # e.g. test_setitem_frame_align

        if isinstance(value, ABCDataFrame) and name != "iloc":
            value = self._align_frame(indexer, value)._values

        # actually do the set
        self.obj._mgr = self.obj._mgr.setitem(indexer=indexer, value=value)

        if self.ndim == 2 and _is_single_row_key(indexer):
            if getattr(value, "ndim", None) == 2 or (
                isinstance(value, (list, tuple))
                # an object block already stores a nested value's elements per cell
                and not is_object_dtype(self.obj._mgr.blocks[0].dtype)
                and _is_2d_value(list(value))
            ):
                _warn_2d_value_for_row()

    def _setitem_with_indexer_missing(self, indexer, value):
        """
        Insert new row(s) or column(s) into the Series or DataFrame.
        """
        from pandas import Series

        # reindex the axis to the new value
        # and set inplace
        if self.ndim == 1:
            index = self.obj.index
            maybe_warn_multiindex_expansion(
                index,
                indexer,
                target="value on a Series",
                hint="Use a full-length tuple key instead.",
            )
            new_index = index.insert(len(index), indexer)

            # we have a coerced indexer, e.g. a float
            # that matches in an int64 Index, so
            # we will not create a duplicate index, rather
            # index to that element
            # e.g. 0.0 -> 0
            # GH#12246
            if index.is_unique:
                # pass new_index[-1:] instead if [new_index[-1]]
                #  so that we retain dtype
                new_indexer = index.get_indexer(new_index[-1:])
                if (new_indexer != -1).any():
                    # We get only here with loc, so can hard code
                    return self._setitem_with_indexer(new_indexer, value, "loc")

            # this preserves dtype of the value and of the object
            if not is_scalar(value):
                pass

            elif is_valid_na_for_dtype(value, self.obj.dtype):
                if not is_object_dtype(self.obj.dtype):
                    # Every NA value is suitable for object, no conversion needed
                    value = na_value_for_dtype(self.obj.dtype, compat=False)

            new_values = infer_and_maybe_downcast(
                self.obj.array, [value], warn_if_cast=False
            )

            if len(self.obj._values):
                # GH#22717 handle casting compatibility that np.concatenate
                #  does incorrectly
                # GH#62523 infer_and_maybe_downcast may return a raw M8/m8
                #  ndarray for datetimelike; wrap it so concat_compat does not
                #  mix a bare ndarray with the DatetimeArray/TimedeltaArray
                #  _values
                new_values = ensure_wrapped_if_datetimelike(new_values)
                new_values = concat_compat([self.obj._values, new_values])
            self.obj._mgr = self.obj._constructor(
                new_values, index=new_index, name=self.obj.name
            )._mgr

        elif self.ndim == 2:
            maybe_warn_multiindex_expansion(
                self.obj.index,
                indexer,
                target="row on a DataFrame",
                hint="Use a full-length tuple key and an explicit column "
                "indexer instead, e.g. df.loc[key, :] = values.",
            )

            has_dtype = hasattr(value, "dtype")
            if isinstance(value, ABCSeries):
                # append a Series
                value = value.reindex(index=self.obj.columns)
                value.name = indexer
            elif isinstance(value, dict):
                value = Series(
                    value, index=self.obj.columns, name=indexer, dtype=object
                )
            else:
                # a list-list
                if is_list_like_indexer(value):
                    # must have conforming columns
                    if len(value) != len(self.obj.columns):
                        raise ValueError("cannot set a row with mismatched columns")

                # GH#12499 inferring one dtype for the whole row can change a
                #  value to suit another column, e.g. NaN -> NaT, so fall back
                #  to object and let _append_internal infer each column.  An
                #  empty frame ignores column dtypes below, so is left as is.
                row = Series(value, index=self.obj.columns, name=indexer)
                if (
                    len(self.obj)
                    and row.dtype != object
                    and is_object_dtype(getattr(value, "dtype", object))
                    and not all(
                        _can_hold_row_dtype(dtype, row.dtype)
                        for dtype in set(self.obj._mgr.get_dtypes())
                    )
                ):
                    row = Series(
                        value, index=self.obj.columns, name=indexer, dtype=object
                    )
                value = row

            if not len(self.obj.columns):
                # GH#17895 no columns, just expand the index
                new_index = self.obj.index.insert(len(self.obj.index), indexer)
                self.obj._mgr = self.obj._constructor(
                    index=new_index, columns=self.obj.columns
                )._mgr
                return

            if not len(self.obj):
                # We will ignore the existing dtypes instead of using
                #  internals.concat logic
                df = value.to_frame().T

                idx = self.obj.index
                if isinstance(idx, MultiIndex):
                    name = idx.names
                else:
                    name = idx.name

                df.index = Index([indexer], name=name)
                if not has_dtype:
                    # i.e. if we already had a Series or ndarray, keep that
                    #  dtype.  But if we had a list or dict, then do inference
                    df = df.infer_objects()
                self.obj._mgr = df._mgr
            else:
                self.obj._mgr = self.obj._append_internal(value)._mgr

    def _ensure_iterable_column_indexer(self, column_indexer):
        """
        Ensure that our column indexer is something that can be iterated over.
        """
        ilocs: Sequence[int | np.integer] | np.ndarray | range
        if is_integer(column_indexer):
            ilocs = [column_indexer]
        elif isinstance(column_indexer, slice):
            ilocs = range(len(self.obj.columns))[column_indexer]
        elif com.is_bool_indexer(column_indexer):
            ilocs = np.arange(len(column_indexer))[
                np.asarray(column_indexer, dtype=bool)
            ]
        else:
            ilocs = column_indexer
        return ilocs

    def _align_series(
        self,
        indexer,
        ser: Series,
        multiindex_indexer: bool = False,
    ) -> ArrayLike | Series:
        """
        Parameters
        ----------
        indexer : tuple, slice, scalar
            Indexer used to get the locations that will be set to `ser`.
        ser : pd.Series
            Values to assign to the locations specified by `indexer`.
        multiindex_indexer : bool, optional
            Defaults to False. Should be set to True if `indexer` was from
            a `pd.MultiIndex`, to avoid unnecessary broadcasting.

        Returns
        -------
        `np.array` of `ser` broadcast to the appropriate shape for assignment
        to the locations selected by `indexer`
        """
        if isinstance(indexer, (slice, np.ndarray, list, Index)):
            indexer = (indexer,)

        if isinstance(indexer, tuple):
            # flatten np.ndarray indexers
            if (
                len(indexer) == 2
                and isinstance(indexer[1], np.ndarray)
                and indexer[1].dtype == np.bool_
            ):
                indexer = (indexer[0], np.where(indexer[1])[0])

            def ravel(i):
                return i.ravel() if isinstance(i, np.ndarray) else i

            indexer = tuple(map(ravel, indexer))
            aligners = [not com.is_null_slice(idx) for idx in indexer]
            sum_aligners = sum(aligners)
            single_aligner = sum_aligners == 1
            is_frame = self.ndim == 2
            obj = self.obj

            # are we a single alignable value on a non-primary
            # dim (e.g. panel: 1,2, or frame: 0) ?
            # hence need to align to a single axis dimension
            # rather that find all valid dims

            # frame
            if is_frame:
                single_aligner = single_aligner and aligners[0]

            # we have a frame, with multiple indexers on both axes; and a
            # series, so need to broadcast (see GH5206)
            if all(is_sequence(_) or isinstance(_, slice) for _ in indexer):
                ser_values = ser.reindex(obj.axes[0][indexer[0]])._values

                # single indexer
                if len(indexer) > 1 and not multiindex_indexer:
                    if isinstance(indexer[1], slice):
                        len_indexer = len(obj.axes[1][indexer[1]])
                    else:
                        len_indexer = len(indexer[1])
                    ser_values = (
                        np.tile(ser_values, len_indexer).reshape(len_indexer, -1).T
                    )

                return ser_values

            for i, idx in enumerate(indexer):
                ax = obj.axes[i]

                # multiple aligners (or null slices)
                if is_sequence(idx) or isinstance(idx, slice):
                    if single_aligner and com.is_null_slice(idx):
                        continue
                    new_ix = ax[idx]
                    if not is_list_like_indexer(new_ix):
                        new_ix = Index([new_ix])
                    else:
                        new_ix = Index(new_ix)
                    if not len(new_ix) or ser.index.equals(new_ix):
                        return ser._values

                    return ser.reindex(new_ix)._values

                # 2 dims
                elif single_aligner:
                    # reindex along index
                    ax = self.obj.axes[1]
                    if ser.index.equals(ax) or not len(ax):
                        return ser._values.copy()
                    return ser.reindex(ax)._values

        elif is_integer(indexer) and self.ndim == 1:
            if is_object_dtype(self.obj.dtype):
                # Store the Series as a scalar element in object-dtype Series
                return ser
            ax = self.obj._get_axis(0)

            if ser.index.equals(ax):
                return ser._values.copy()

            return ser.reindex(ax)._values[indexer]

        elif is_integer(indexer):
            ax = self.obj._get_axis(1)

            if ser.index.equals(ax):
                return ser._values.copy()

            return ser.reindex(ax)._values

        raise ValueError("Incompatible indexer with Series")

    def _align_frame(self, indexer, df: DataFrame) -> DataFrame:
        is_frame = self.ndim == 2

        if isinstance(indexer, tuple):
            idx, cols = None, None
            sindexers = []
            for i, ix in enumerate(indexer):
                ax = self.obj.axes[i]
                if is_sequence(ix) or isinstance(ix, slice):
                    if isinstance(ix, np.ndarray):
                        ix = ix.reshape(-1)
                    if idx is None:
                        idx = ax[ix]
                    elif cols is None:
                        cols = ax[ix]
                    else:
                        break
                else:
                    sindexers.append(i)

            if idx is not None and cols is not None:
                if df.index.equals(idx) and df.columns.equals(cols):
                    val = df.copy()
                else:
                    val = df.reindex(idx, columns=cols)
                return val

        elif (isinstance(indexer, slice) or is_list_like_indexer(indexer)) and is_frame:
            ax = self.obj.index[indexer]
            if df.index.equals(ax):
                val = df.copy()
            else:
                # we have a multi-index and are trying to align
                # with a particular, level GH3738
                if (
                    isinstance(ax, MultiIndex)
                    and isinstance(df.index, MultiIndex)
                    and ax.nlevels != df.index.nlevels
                ):
                    raise TypeError(
                        "cannot align on a multi-index with out "
                        "specifying the join levels"
                    )

                val = df.reindex(index=ax)
            return val

        raise ValueError("Incompatible indexer with DataFrame")


class _ScalarAccessIndexer(_NDFrameIndexerBase):
    """
    Access scalars quickly.
    """

    # sub-classes need to set _takeable
    _takeable: bool

    def _convert_key(self, key):
        raise AbstractMethodError(self)

    def __getitem__(self, key):
        if not isinstance(key, tuple):
            # we could have a convertible item here (e.g. Timestamp)
            if not is_list_like_indexer(key):
                key = (key,)
            else:
                raise ValueError("Invalid call for scalar access (getting)!")

        key = self._convert_key(key)
        return self.obj._get_value(*key, takeable=self._takeable)

    def __setitem__(self, key, value) -> None:
        if isinstance(key, tuple):
            key = tuple(com.apply_if_callable(x, self.obj) for x in key)
        else:
            # scalar callable may return tuple
            key = com.apply_if_callable(key, self.obj)

        if not isinstance(key, tuple):
            key = _tuplify(self.ndim, key)
        key = list(self._convert_key(key))
        if len(key) != self.ndim:
            raise ValueError("Not enough indexers for scalar access (setting)!")

        self.obj._set_value(*key, value=value, takeable=self._takeable)


class _AtIndexer(_ScalarAccessIndexer):
    """
    Access a single value for a row/column label pair.

    Similar to ``loc``, in that both provide label-based lookups. Use
    ``at`` if you only need to get or set a single value in a DataFrame
    or Series.

    Raises
    ------
    KeyError
        If getting a value and 'label' does not exist in a DataFrame or Series.

    ValueError
        If row/column label pair is not a tuple or if any label
        from the pair is not a scalar for DataFrame.
        If label is list-like (*excluding* NamedTuple) for Series.

    See Also
    --------
    DataFrame.at : Access a single value for a row/column pair by label.
    DataFrame.iat : Access a single value for a row/column pair by integer
        position.
    DataFrame.loc : Access a group of rows and columns by label(s).
    DataFrame.iloc : Access a group of rows and columns by integer
        position(s).
    Series.at : Access a single value by label.
    Series.iat : Access a single value by integer position.
    Series.loc : Access a group of rows by label(s).
    Series.iloc : Access a group of rows by integer position(s).

    Notes
    -----
    See :ref:`Fast scalar value getting and setting <indexing.basics.get_value>`
    for more details.

    Examples
    --------
    >>> df = pd.DataFrame(
    ...     [[0, 2, 3], [0, 4, 1], [10, 20, 30]],
    ...     index=[4, 5, 6],
    ...     columns=["A", "B", "C"],
    ... )
    >>> df
        A   B   C
    4   0   2   3
    5   0   4   1
    6  10  20  30

    Get value at specified row/column pair

    >>> df.at[4, "B"]
    2

    Set value at specified row/column pair

    >>> df.at[4, "B"] = 10
    >>> df.at[4, "B"]
    10

    Get value within a Series

    >>> df.loc[5].at["B"]
    4
    """

    _takeable = False

    def _convert_key(self, key):
        """
        Require they keys to be the same type as the index. (so we don't
        fallback)
        """
        # GH 26989
        # For series, unpacking key needs to result in the label.
        # This is already the case for len(key) == 1; e.g. (1,)
        if self.ndim == 1 and len(key) > 1:
            key = (key,)

        return key

    def _warn_if_expanding(self, key) -> None:
        """
        GH#48323 - Warn if .at setitem would expand the object.
        """
        if self.ndim == 2:
            if not isinstance(key, tuple) or len(key) != 2:
                return
            checks = [(key[0], self.obj.index), (key[1], self.obj.columns)]
        else:
            check_key = key
            if isinstance(key, tuple) and len(key) == 1:
                check_key = key[0]
            checks = [(check_key, self.obj.index)]

        for check_key, axis in checks:
            # Only check for scalar-like keys (including tuples for MultiIndex).
            # Slices and list-likes are invalid for .at and will raise elsewhere.
            if isinstance(check_key, slice) or is_list_like_indexer(check_key):
                if not isinstance(check_key, tuple):
                    continue

            try:
                is_expanding = check_key not in axis
            except (TypeError, InvalidIndexError):
                continue

            if is_expanding:
                obj_type = "DataFrame" if self.ndim == 2 else "Series"
                warnings.warn(
                    f"Setting a value on a {obj_type} via .at with a key "
                    "that does not exist in the index is deprecated "
                    "and will raise a KeyError in a future version. "
                    "Use .loc instead.",
                    Pandas4Warning,
                    stacklevel=find_stack_level(),
                )
                return

    @property
    def _axes_are_unique(self) -> bool:
        # Only relevant for self.ndim == 2
        assert self.ndim == 2
        return self.obj.index.is_unique and self.obj.columns.is_unique

    def __getitem__(self, key):
        if self.ndim == 2 and not self._axes_are_unique:
            # GH#33041 fall back to .loc
            if not isinstance(key, tuple) or not all(is_scalar(x) for x in key):
                raise ValueError("Invalid call for scalar access (getting)!")
            return self.obj.loc[key]

        return super().__getitem__(key)

    def __setitem__(self, key, value) -> None:
        if not CHAINED_WARNING_DISABLED:
            if sys.getrefcount(self.obj) <= REF_COUNT_IDX:
                warnings.warn(
                    _chained_assignment_msg, ChainedAssignmentError, stacklevel=2
                )

        # GH#48323 - deprecate .at setitem with expansion
        self._warn_if_expanding(key)

        if self.ndim == 2 and not self._axes_are_unique:
            # GH#33041 fall back to .loc
            if not isinstance(key, tuple) or not all(is_scalar(x) for x in key):
                raise ValueError("Invalid call for scalar access (setting)!")

            self.obj.loc[key] = value
            return

        return super().__setitem__(key, value)


class _iAtIndexer(_ScalarAccessIndexer):
    """
    Access a single value for a row/column pair by integer position.

    Similar to ``iloc``, in that both provide integer-based lookups. Use
    ``iat`` if you only need to get or set a single value in a DataFrame
    or Series.

    Raises
    ------
    IndexError
        When integer position is out of bounds.

    See Also
    --------
    DataFrame.at : Access a single value for a row/column label pair.
    DataFrame.loc : Access a group of rows and columns by label(s).
    DataFrame.iloc : Access a group of rows and columns by integer position(s).

    Examples
    --------
    >>> df = pd.DataFrame([[0, 2, 3], [0, 4, 1], [10, 20, 30]], columns=["A", "B", "C"])
    >>> df
        A   B   C
    0   0   2   3
    1   0   4   1
    2  10  20  30

    Get value at specified row/column pair

    >>> df.iat[1, 2]
    1

    Set value at specified row/column pair

    >>> df.iat[1, 2] = 10
    >>> df.iat[1, 2]
    10

    Get value within a series

    >>> df.loc[0].iat[1]
    2
    """

    _takeable = True

    def _convert_key(self, key):
        """
        Require integer args. (and convert to label arguments)
        """
        for i in key:
            if not is_integer(i):
                raise ValueError("iAt based indexing can only have integer indexers")
        return key

    def __setitem__(self, key, value) -> None:
        if not CHAINED_WARNING_DISABLED:
            if sys.getrefcount(self.obj) <= REF_COUNT_IDX:
                warnings.warn(
                    _chained_assignment_msg, ChainedAssignmentError, stacklevel=2
                )

        return super().__setitem__(key, value)


def _positional_row(row):
    """
    Return a row of a 2D setitem value that can be indexed by position.

    ``_setitem_with_indexer_2d_value`` extracts each column with ``row[i]``,
    which is wrong for a Series (indexed by *label*) and for a foreign array
    such as ``pyarrow.Array`` (``__getitem__`` hands back a boxed scalar).
    Rows that already index positionally are returned as-is, to skip a copy.
    Anything else goes through ``np.asarray``, as every row did before GH#64230
    replaced it with ``row[i]``; ``dtype=object`` is what keeps a heterogeneous
    row from being collapsed onto one numpy dtype, and ``pd.NA`` from becoming
    ``nan``.
    """
    if isinstance(row, ABCSeries):
        return row._values
    if isinstance(row, (tuple, np.ndarray, ABCExtensionArray, ABCIndex)):
        return row
    return np.asarray(row, dtype=object)


def _is_2d_value_for_columns(value, ncols: int) -> bool:
    """
    Whether ``value`` should be treated as a 2-D value for ``ncols`` columns.

    A list of tuples aimed at a single column is per-cell values unless the
    tuples are length-1 (GH#37629). With more columns it is 2-D whatever the
    tuple width (GH#65264). The split path checks first for a scalar row key
    with one element per column, which stores each element as given.
    """
    if not _is_2d_value(value):
        return False
    return not (
        isinstance(value, list)
        and ncols == 1
        and isinstance(value[0], tuple)
        and len(value[0]) != 1
    )


def _is_single_row_key(indexer) -> bool:
    """Whether a positional indexer selects one row and not a single cell."""
    key = indexer if isinstance(indexer, tuple) else (indexer,)
    return is_integer(item_from_zerodim(key[0])) and not (
        len(key) == 2 and is_integer(key[1])
    )


def _warn_2d_value_for_row() -> None:
    # GH#70257 called only after a successful set, so spellings that already
    #  raise do not also warn
    warnings.warn(
        "Setting a 2-D value into a single row is deprecated. In a future "
        "version, a value set with a scalar row key will be treated as 1-D, "
        "one element per selected column. Pass a 1-D value instead, e.g. "
        "arr[0] or df.iloc[0] for a one-row value.",
        Pandas4Warning,
        stacklevel=find_stack_level(),
    )


def _is_view_of_new_data(obj: DataFrame | Series, section: DataFrame | Series) -> bool:
    """
    Check if ``obj`` views data first allocated by ``section``, i.e. a temporary
    copy made while indexing rather than the data of the object being indexed.
    """
    section_blocks = {id(blk) for blk in section._mgr.blocks}
    for blk in obj._mgr.blocks:
        # the first reference is the block the data was created for; checking
        #  only that one keeps this O(1), unlike has_reference
        refs = blk.refs.referenced_blocks
        if refs and id(refs[0]()) in section_blocks:
            return True
    return False


def _is_2d_value(value) -> bool:
    """Check if value is 2-dimensional, avoiding np.asarray for plain lists."""
    if isinstance(value, list):
        if len(value) == 0:
            return False
        first = value[0]
        if isinstance(first, (list, tuple)):
            return True
        # A row is anything np.asarray would have stacked into a 2-D array: a
        #  sized, subscriptable, non-mapping sequence, i.e. ndarray/Series/Index/
        #  ExtensionArray but also e.g. deque/array.array/range. A 0-d element is
        #  a scalar and a 2-D element makes value 3D.
        # Note: deliberately not is_list_like, which also requires __iter__ and
        #  so would exclude sequences that only implement __len__/__getitem__.
        return (
            not isinstance(first, (str, bytes, type, abc.Mapping))
            and hasattr(first, "__len__")
            and hasattr(first, "__getitem__")
            and getattr(first, "ndim", 1) == 1
        )
    return np.ndim(value) == 2


def _tuplify(ndim: int, loc: Hashable) -> tuple[Hashable | slice, ...]:
    """
    Given an indexer for the first dimension, create an equivalent tuple
    for indexing over all dimensions.

    Parameters
    ----------
    ndim : int
    loc : object

    Returns
    -------
    tuple
    """
    _tup: list[Hashable | slice]
    _tup = [slice(None, None) for _ in range(ndim)]
    _tup[0] = loc
    return tuple(_tup)


def _count_leading_scalars(key) -> int:
    """
    Number of leading MultiIndex levels pinned to a single label by ``key``.
    """
    if not isinstance(key, tuple):
        return int(is_scalar(key))
    count = 0
    for item in key:
        if not is_scalar(item):
            break
        count += 1
    return count


def _tupleize_axis_indexer(ndim: int, axis: AxisInt, key) -> tuple[Any, ...]:
    """
    If we have an axis, adapt the given key to be axis-independent.
    """
    new_key = [slice(None)] * ndim
    new_key[axis] = key
    return tuple(new_key)


def check_bool_indexer(index: Index, key) -> np.ndarray:
    """
    Check if key is a valid boolean indexer for an object with such index and
    perform reindexing or conversion if needed.

    This function assumes that is_bool_indexer(key) == True.

    Parameters
    ----------
    index : Index
        Index of the object on which the indexing is done.
    key : list-like
        Boolean indexer to check.

    Returns
    -------
    np.array
        Resulting key.

    Raises
    ------
    IndexError
        If the key does not have the same length as index.
    IndexingError
        If the index of the key is unalignable to index.
    """
    result = key
    if isinstance(key, ABCSeries) and not key.index.equals(index):
        indexer = result.index.get_indexer_for(index)
        if -1 in indexer:
            raise IndexingError(
                "Unalignable boolean Series provided as "
                "indexer (index of the boolean Series and of "
                "the indexed object do not match)."
            )

        result = result.take(indexer)

        # fall through for boolean
        if not isinstance(result.dtype, ExtensionDtype):
            return result.astype(bool)._values

    if is_object_dtype(key):
        # key might be object-dtype bool, check_array_indexer needs bool array
        result = np.asarray(result, dtype=bool)
    elif not is_array_like_deprecate_non_pandas(result):
        # GH 33924
        # key may contain nan elements, check_array_indexer needs bool array
        result = pd_array(result, dtype=bool)
    return check_array_indexer(index, result)


def _holds_bool_label(index: Index, key: bool) -> bool:
    """
    Check whether a bool ``key`` can be looked up as a label in ``index``.

    For a MultiIndex, the key is matched against the first level.
    """
    if isinstance(index, MultiIndex):
        index = index.levels[0]
    if is_bool_dtype(index.dtype):
        return True
    if index.dtype != object:
        return False
    # object-dtype lookups match False to 0 and True to 1, so require that the
    # matched labels are actually bools, see GH#20432, GH#50165
    try:
        loc = index.get_loc(key)
    except KeyError:
        return False
    values = index._values[loc]
    if isinstance(values, np.ndarray):
        return is_bool_array(values)
    return is_bool(values)


def convert_missing_indexer(indexer):
    """
    Reverse convert a missing indexer, which is a dict
    return the scalar indexer and a boolean indicating if we converted
    """
    if isinstance(indexer, dict):
        # a missing key (but not a tuple indexer)
        indexer = indexer["key"]

        if isinstance(indexer, bool):
            raise KeyError("cannot use a single bool to index into setitem")
        return indexer, True

    return indexer, False


def convert_from_missing_indexer_tuple(
    indexer: tuple[Any, ...], axes: list[Index]
) -> tuple[Any, ...]:
    """
    Create a filtered indexer that doesn't have any missing indexers.
    """

    def get_indexer(_i, _idx):
        return axes[_i].get_loc(_idx["key"]) if isinstance(_idx, dict) else _idx

    return tuple(get_indexer(_i, _idx) for _i, _idx in enumerate(indexer))


def maybe_convert_ix(*args):
    """
    We likely want to take the cross-product.
    """
    for arg in args:
        if not isinstance(arg, (np.ndarray, list, range, ABCSeries, Index)):
            return args
    return np.ix_(*args)


def _is_flat_tuple_label(key, labels: Index) -> bool:
    """
    Whether ``key`` is a tuple that is itself a label of a non-MultiIndex axis,
    and so should be looked up as one label rather than as a list of labels.
    """
    # GH#21574
    return (
        isinstance(key, tuple)
        and not isinstance(labels, MultiIndex)
        and is_hashable(key, allow_slice=False)
        and key in labels
    )


def is_nested_tuple(tup, labels) -> bool:
    """
    Returns
    -------
    bool
    """
    # check for a compatible nested tuple and multiindexes among the axes
    if not isinstance(tup, tuple):
        return False

    for k in tup:
        if is_list_like(k) or isinstance(k, slice):
            return isinstance(labels, MultiIndex)

    return False


def is_label_like(key) -> bool:
    """
    Returns
    -------
    bool
    """
    # select a label or row
    return (
        not isinstance(key, slice)
        and not is_list_like_indexer(key)
        and key is not Ellipsis
    )


def need_slice(obj: slice) -> bool:
    """
    Returns
    -------
    bool
    """
    return (
        obj.start is not None
        or obj.stop is not None
        or (obj.step is not None and obj.step != 1)
    )


def check_dict_or_set_indexers(key) -> None:
    """
    Check if the indexer is or contains a dict or set, which is no longer allowed.
    """
    if isinstance(key, set) or (
        isinstance(key, tuple) and any(isinstance(x, set) for x in key)
    ):
        raise TypeError(
            "Passing a set as an indexer is not supported. Use a list instead."
        )

    if isinstance(key, dict) or (
        isinstance(key, tuple) and any(isinstance(x, dict) for x in key)
    ):
        raise TypeError(
            "Passing a dict as an indexer is not supported. Use a list instead."
        )


def _can_hold_row_dtype(dtype: DtypeObj, row_dtype: DtypeObj) -> bool:
    """
    Does a value inferred as row_dtype land in a dtype column as it would
    have if inferred on its own?
    """
    if dtype == row_dtype:
        return True
    # np.can_cast to object is always True, but an object column keeps the
    #  converted value, see test_12499_object_column
    return (
        isinstance(dtype, np.dtype)
        and dtype != object
        and isinstance(row_dtype, np.dtype)
        and np.can_cast(row_dtype, dtype)
    )


def _expansion_can_hold(orig: ExtensionArray, new_arr) -> bool:
    """
    Can new_arr's values be set losslessly into an array of orig's dtype?

    Decides whether a dtype change during setitem-with-expansion gets the
    GH#62369 deprecation warning.
    """
    dtype = orig.dtype
    np_dtype = dtype.numpy_dtype if isinstance(dtype, NumpyEADtype) else dtype
    if (
        isinstance(np_dtype, np.dtype)
        and np_dtype.kind in "iu"
        and isinstance(new_arr, np.ndarray)
        and new_arr.dtype.kind == "f"
        and not floats_fit_integer_dtype(new_arr, np_dtype)
    ):
        # GH#66394 can_hold_element's round-trip check cannot see an
        #  out-of-range float->int cast, since e.g. 2**63 and 2**63 - 1 are
        #  the same float64, so it would report the value as holdable.
        return False

    if isinstance(dtype, NumpyEADtype):
        # can_hold_element treats NumpyExtensionArray as a generic
        #  ExtensionArray; unwrap so the underlying numpy dtype is checked.
        return can_hold_element(np.asarray(orig), new_arr)
    if isinstance(dtype, (PeriodDtype, IntervalDtype, DatetimeTZDtype, np.dtype)) or (
        dtype == "string"
    ):
        # the dtypes for which can_hold_element does a real setitem-validation
        #  check, as opposed to unconditionally returning True
        return can_hold_element(orig, new_arr)

    # Generic ExtensionArray (masked, Categorical, ArrowDtype, ...): check
    #  whether the values round-trip losslessly at the original dtype.
    try:
        with warnings.catch_warnings():
            # this is an internal probe whose result we compare below, so
            #  constructor warnings (e.g. Categorical's on out-of-category
            #  values) are spurious
            warnings.simplefilter("ignore")
            converted = pd_array(new_arr, dtype=dtype)
    except Exception:
        # EA constructors raise assorted exception types for un-holdable
        #  values (e.g. pyarrow.lib.ArrowInvalid, decimal.InvalidOperation);
        #  any failure means the original dtype cannot hold the new values.
        return False
    return array_equivalent(
        np.asarray(converted, dtype=object), np.asarray(new_arr, dtype=object)
    )


def maybe_warn_multiindex_expansion(index: Index, key, target: str, hint: str) -> None:
    """
    GH#17024 warn when expanding a MultiIndex axis with a key that is not a
    full-length tuple.  Depending on the path, such keys currently either
    flatten the MultiIndex to an Index of tuples or get padded with "".
    """
    if isinstance(index, MultiIndex) and not (
        isinstance(key, tuple) and len(key) == index.nlevels
    ):
        warnings.warn(
            f"Setting a new {target} with a MultiIndex using a key that is "
            "not a full-length tuple is deprecated and will raise in a "
            f"future version. {hint}",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )


def _as_float64(arr: ArrayLike) -> np.ndarray:
    """
    Numpy float64 representation of a numeric array, with NA as NaN.
    """
    if isinstance(arr, np.ndarray):
        return arr.astype(np.float64, copy=False)
    return arr.to_numpy(dtype=np.float64, na_value=np.nan)


def infer_and_maybe_downcast(
    orig: ExtensionArray,
    new_arr,
    *,
    warn_if_cast: bool = True,
) -> ArrayLike:
    new_arr = orig._cast_pointwise_result(new_arr)

    dtype = orig.dtype
    if isinstance(dtype, NumpyEADtype):
        # error: Incompatible types in assignment (expression has
        # type "dtype[Any]", variable has type "ExtensionDtype")
        # [assignment]
        dtype = dtype.numpy_dtype  # type: ignore[assignment]

    # _cast_pointwise_result may return NumpyExtensionArray; unwrap so
    # maybe_downcast_to_dtype sees a plain np.ndarray it can downcast.
    arr_type = None
    if isinstance(new_arr.dtype, NumpyEADtype):
        arr_type = type(new_arr)
        new_arr = new_arr._ndarray

    if is_np_dtype(new_arr.dtype, "f") and is_np_dtype(dtype, "iu"):
        new_arr = maybe_downcast_to_dtype(new_arr, dtype)
    elif (
        isinstance(dtype, ExtensionDtype)
        and dtype.kind in "iu"
        and new_arr.dtype.kind == "f"
    ):
        try:
            floats = _as_float64(new_arr)
            # GH#66394 an out-of-range float->int cast saturates or wraps
            #  instead of raising, which the roundtrip check below cannot
            #  detect, since e.g. 2**63 and 2**63 - 1 are the same float64.
            if isinstance(dtype, (ArrowDtype, BaseMaskedDtype)):
                np_dtype = dtype.numpy_dtype
            elif isinstance(dtype, SparseDtype):
                np_dtype = dtype.subtype
            else:
                # a third-party ExtensionDtype we have no bounds for
                np_dtype = None
            if np_dtype is None or floats_fit_integer_dtype(
                floats[~np.isnan(floats)], np_dtype
            ):
                converted = new_arr.astype(orig.dtype)
                # Only accept the conversion if no values were truncated.  The
                #  comparison is done in numpy float space because pyarrow
                #  refuses its own int64->double cast above 2**53, even for
                #  values that survive it intact.
                if array_equivalent(_as_float64(converted), floats):
                    new_arr = converted
        except (ValueError, TypeError):
            pass
    elif dtype.kind in "mM" and new_arr.dtype != dtype:
        # GH#66402 inference re-derives the unit from the scalars, which for a
        #  freshly-constructed Timestamp/Timedelta is us.  Restore the original
        #  resolution when every value still fits in it.
        wrapped = ensure_wrapped_if_datetimelike(new_arr)
        try:
            converted = wrapped.as_unit(orig.unit, round_ok=False)  # type: ignore[attr-defined]
        except (AttributeError, ValueError, TypeError):
            pass
        else:
            # Guards against e.g. a tz-naive/tz-aware mismatch, where the units
            #  line up but the dtypes are still not interchangeable.
            if converted.dtype == dtype:
                new_arr = converted

    # The inferred result is returned unchanged, matching the historical
    #  behavior.  We only warn when setitem-with-expansion lands on a dtype the
    #  original cannot hold, which a future version will disallow.  warn_if_cast
    #  is False for the intermediate inference inside _setitem_with_indexer_missing
    #  and the frame.py concat path; those warn later from the post-expansion pass.
    if new_arr.dtype != dtype and warn_if_cast:
        # PDEP6 exception: int/uint -> float when result contains NaN
        pdep6_allowed = (
            is_np_dtype(dtype, "iu")
            and is_np_dtype(new_arr.dtype, "f")
            and isna(new_arr).any()
        )
        if not pdep6_allowed and not _expansion_can_hold(orig, new_arr):
            warnings.warn(
                f"Setting an item of incompatible dtype is deprecated "
                f"and will raise an error in a future version of pandas. "
                f"The existing dtype {dtype} cannot hold the value being "
                f"set, so the result has dtype {new_arr.dtype}. Cast the "
                f"object to {new_arr.dtype} before this operation to "
                f"retain the current behavior.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )

    if arr_type is not None:
        new_arr = arr_type(new_arr)
    return new_arr
