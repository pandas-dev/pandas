from __future__ import annotations

import itertools
from typing import (
    TYPE_CHECKING,
    cast,
    overload,
)
import warnings

import numpy as np

from pandas._config.config import _global_config as config

from pandas._libs import lib
from pandas._libs.internals import BlockPlacement
from pandas.errors import (
    Pandas4Warning,
    PerformanceWarning,
)
from pandas.util._decorators import cache_readonly
from pandas.util._exceptions import find_stack_level

from pandas.core.dtypes.cast import (
    find_common_type,
    maybe_promote,
)
from pandas.core.dtypes.common import ensure_platform_int
from pandas.core.dtypes.concat import concat_compat
from pandas.core.dtypes.dtypes import ExtensionDtype
from pandas.core.dtypes.missing import (
    isna,
    notna,
)

import pandas.core.algorithms as algos
from pandas.core.algorithms import (
    factorize,
    unique,
)
from pandas.core.arrays.categorical import factorize_from_iterable
from pandas.core.construction import ensure_wrapped_if_datetimelike
from pandas.core.frame import DataFrame
from pandas.core.indexes.api import (
    Index,
    MultiIndex,
    default_index,
)
from pandas.core.internals.blocks import new_block_2d
from pandas.core.internals.construction import arrays_to_mgr
from pandas.core.internals.managers import BlockManager
from pandas.core.series import Series
from pandas.core.sorting import (
    compress_group_index,
    get_group_index,
)

if TYPE_CHECKING:
    from pandas._typing import (
        ArrayLike,
        IndexLabel,
        npt,
    )

    from pandas.core.arrays import ExtensionArray


def _code_combination_info(
    codes: list[npt.NDArray[np.signedinteger]], sizes: tuple[int, ...], sort: bool
) -> tuple[npt.NDArray[np.intp], int, npt.NDArray[np.intp]]:
    """
    Factorize the combinations of codes across levels.

    Like :func:`factorize` with ``use_na_sentinel=False`` applied to the tuples
    of codes, but returning the position of an occurrence of each combination
    instead of the unique combinations.

    Parameters
    ----------
    codes : list of np.ndarray
        Codes of MultiIndex levels, all of the same length; -1 for NA.
    sizes : tuple of int
        For each level, the number of unique values it has, i.e. one more
        than the largest possible code.
    sort : bool
        If True, number the combinations lexicographically by code, with NA
        before every other value of its level. If False, number them in order
        of first appearance.

    Returns
    -------
    ids : np.ndarray[intp]
        For each entry, the number of its combination.
    ncombinations : int
        Number of distinct combinations.
    representative : np.ndarray[intp]
        For each combination, the position of an occurrence of it.
    """
    n = len(codes[0])
    flat_ids = get_group_index(codes, sizes, sort=True, xnull=False)
    if sort and n and flat_ids.max() < 4 * n:
        # Dense ids: numbering via bincount avoids a hash table.
        used = np.bincount(flat_ids) > 0
        number = np.cumsum(used, dtype=np.intp) - 1
        ids = number[flat_ids]
        ncombinations = int(number[-1]) + 1
    else:
        comp_ids, obs_ids = compress_group_index(flat_ids, sort=sort)
        ids = ensure_platform_int(comp_ids)
        ncombinations = len(obs_ids)
    representative = np.empty(ncombinations, dtype=np.intp)
    representative[ids] = np.arange(n, dtype=np.intp)
    return ids, ncombinations, representative


class _Unstacker:
    """
    Helper class to unstack data / pivot with multi-level index.

    Parameters
    ----------
    index : MultiIndex
    levels : list of int
        Level numbers to unstack, in the order they appear in the result
        columns. At least one level of ``index`` must remain.
    sort : bool, default True
        If True, order the result rows and columns lexicographically by the
        codes of the levels, with NA first. If False, order them by first
        appearance in ``index``.

    Examples
    --------
    >>> index = pd.MultiIndex.from_tuples(
    ...     [("one", "a"), ("one", "b"), ("two", "a"), ("two", "b")]
    ... )
    >>> s = pd.Series(np.arange(1, 5, dtype=np.int64), index=index)
    >>> s
    one  a    1
         b    2
    two  a    3
         b    4
    dtype: int64

    >>> s.unstack(level=-1)
         a  b
    one  1  2
    two  3  4

    >>> s.unstack(level=0)
       one  two
    a    1    3
    b    2    4
    """

    def __init__(self, index: MultiIndex, levels: list[int], sort: bool = True) -> None:
        self.index = index
        self.clocs = levels
        self.rlocs = [i for i in range(index.nlevels) if i not in levels]

        sizes = [len(lev) for lev in index.levels]
        self.row_ids, ngroups, self._row_representative = _code_combination_info(
            [index.codes[i] for i in self.rlocs],
            tuple(sizes[i] for i in self.rlocs),
            sort,
        )
        self.col_ids, width, col_representative = _code_combination_info(
            [index.codes[i] for i in self.clocs],
            tuple(sizes[i] for i in self.clocs),
            sort,
        )
        self._col_levels = [index.levels[i] for i in self.clocs]
        # For each column of the result, the codes in _col_levels of its labels.
        self._col_label_codes = [index.codes[i][col_representative] for i in self.clocs]
        if not sort and len(self.clocs) == 1:
            # Order the level by first appearance, with unused values last, so
            # that the columns are lexsorted.
            for i, (level, codes) in enumerate(
                zip(self._col_levels, self._col_label_codes, strict=True)
            ):
                used = unique(codes[codes != -1])
                is_unused = np.ones(len(level), dtype=bool)
                is_unused[used] = False
                order = np.concatenate([used, np.flatnonzero(is_unused)])
                # Indexing with -1 (NA) reads the extra last entry, which stays -1.
                new_codes = np.full(len(level) + 1, -1, dtype=np.intp)
                new_codes[order] = np.arange(len(level))
                self._col_levels[i] = level.take(order)
                self._col_label_codes[i] = new_codes[codes]
        self.full_shape = ngroups, width

        if config["mode"]["performance_warnings"]:
            # GH#20601/GH#26314: warn when the result would have more cells than
            # int32 can index.
            num_cells = ngroups * width
            if num_cells > np.iinfo(np.int32).max:
                warnings.warn(
                    f"The following operation may generate {num_cells} cells "
                    f"in the resulting pandas object.",
                    PerformanceWarning,
                    stacklevel=find_stack_level(),
                )

        self._make_selectors()

    def _make_selectors(self) -> None:
        """
        Locate each entry of the index in the result and check for duplicates.
        """
        length, width = self.full_shape
        # For each entry, its position in the result raveled column by column, as
        # in a Block.
        self._block_order = self.col_ids * length + self.row_ids  # pyrefly: ignore[implicitly-defined-attribute]
        # Its position in the result raveled row by row, the order of a reshape.
        result_order = self.row_ids * width + self.col_ids
        # Whether the entries are already in the order of the result.
        self._is_presorted = bool((result_order[1:] > result_order[:-1]).all())  # pyrefly: ignore[implicitly-defined-attribute]

        n = len(self.index)
        if not self._is_presorted:
            # Entries in strictly increasing result order cannot repeat; otherwise
            # count the result cells actually filled.
            filled = np.zeros(length * width, dtype=bool)
            filled[self._block_order] = True
            if np.count_nonzero(filled) < n:
                raise ValueError("Index contains duplicate entries, cannot reshape")
        self._has_missing = n < length * width  # pyrefly: ignore[implicitly-defined-attribute]

    @cache_readonly
    def source_positions(self) -> npt.NDArray[np.intp]:
        """
        Position in self.index of the entry for each result cell, -1 if missing.

        Has shape (width, length), the layout of a Block of the result.
        """
        length, width = self.full_shape
        out = np.full(width * length, -1, dtype=np.intp)
        out[self._block_order] = np.arange(len(self.index), dtype=np.intp)
        return out.reshape(width, length)

    @cache_readonly
    def needs_masking(self) -> npt.NDArray[np.bool_]:
        """Whether each column of the result has a missing cell."""
        if not self._has_missing:
            return np.zeros(self.full_shape[1], dtype=bool)
        return (self.source_positions == -1).any(axis=1)  # pyrefly: ignore[no-any-return-explicit]

    @cache_readonly
    def _is_reshape_only(self) -> bool:
        """Whether unstacking only needs to reshape the values."""
        # Note: index.is_monotonic_increasing would be wrong here: it reflects
        # tuple values, which can be monotonic while the codes are not (GH#65107).
        return not self._has_missing and self._is_presorted and len(self.index) > 0

    def unstack_block_values(self, values, fill_value=None):
        """
        Unstack the values of a Block.

        Takes shape (k, len(self.index)) to shape (k * width, length).
        """
        length, width = self.full_shape
        k = values.shape[0]

        if self._is_reshape_only:
            return (
                values.reshape(k, length, width)
                .swapaxes(1, 2)
                .reshape(k * width, length)
            )

        if not self._has_missing:
            indexer = self.source_positions.ravel()
            new_values = algos.take_nd(values, indexer, axis=1, allow_fill=False)
            return new_values.reshape(k * width, length)

        # Some cells have no entry: start from fill_value everywhere and write each
        # entry to its cell, which needs no work per missing cell beyond the fill.
        shape = (k, width * length)
        dtype = values.dtype
        if isinstance(dtype, ExtensionDtype) or dtype.kind in "mM":
            # GH#41875
            # Setting fill_value raises if this dtype cannot hold it, unlike the
            # other NumPy dtypes, which promote.
            values = ensure_wrapped_if_datetimelike(values)
            new_values = type(values)._empty(shape, dtype=dtype)
            new_values[:] = fill_value
            source, target = values._ndarray, new_values._ndarray
        else:
            new_dtype, fill_value = maybe_promote(dtype, fill_value)
            if new_dtype != dtype:
                if dtype.kind not in "iub" or not isna(fill_value):
                    warnings.warn(
                        # GH#12189, GH#53868
                        "Using a fill_value that cannot be held in the existing "
                        "dtype is deprecated and will raise in a future version.",
                        Pandas4Warning,
                        stacklevel=find_stack_level(),
                    )
            new_values = np.empty(shape, dtype=new_dtype)
            new_values.fill(fill_value)
            source, target = values, new_values

        for i in range(k):
            target[i, self._block_order] = source[i]
        return new_values.reshape(k * width, length)

    def get_new_columns(self, value_columns: Index | None) -> Index:
        """
        Columns of the result.

        Parameters
        ----------
        value_columns : Index or None
            Columns of the input. ``None`` means the input is a Series, so the
            result's columns have only the unstacked levels.

        Returns
        -------
        Index
            A column for each combination of values of the unstacked levels,
            repeated for each of ``value_columns`` when given.
        """
        index = self.index
        clocs = self.clocs
        if value_columns is None:
            if len(clocs) == 1:
                level, codes = self._col_levels[0], self._col_label_codes[0]
                return _take_with_na(level, codes).rename(index.names[clocs[0]])
            return MultiIndex(
                levels=self._col_levels,
                codes=self._col_label_codes,
                names=[index.names[i] for i in clocs],
                verify_integrity=False,
            )

        width = self.full_shape[1]
        propagator = np.repeat(np.arange(len(value_columns)), width)

        new_levels: list[Index]
        if isinstance(value_columns, MultiIndex):
            new_levels = list(value_columns.levels)
            new_names = list(value_columns.names)
            new_codes = [lab.take(propagator) for lab in value_columns.codes]
        else:
            new_levels = [value_columns]
            new_names = [value_columns.name]
            new_codes = [propagator]

        new_levels.extend(self._col_levels)
        new_names.extend(index.names[i] for i in clocs)
        new_codes.extend(
            np.tile(codes, len(value_columns)) for codes in self._col_label_codes
        )
        return MultiIndex(
            levels=new_levels, codes=new_codes, names=new_names, verify_integrity=False
        )

    @cache_readonly
    def new_index(self) -> MultiIndex | Index:
        # Does not depend on values or value_columns
        index = self.index
        rep = self._row_representative
        if len(self.rlocs) == 1:
            loc = self.rlocs[0]
            return _take_with_na(index.levels[loc], index.codes[loc][rep]).rename(
                index.names[loc]
            )
        return MultiIndex(
            levels=[index.levels[i] for i in self.rlocs],
            codes=[index.codes[i][rep] for i in self.rlocs],
            names=[index.names[i] for i in self.rlocs],
            verify_integrity=False,
        ).remove_unused_levels()


def _take_with_na(level: Index, codes: npt.NDArray[np.intp]) -> Index:
    """Take codes from level, with NA for -1."""
    if lib.has_sentinel(codes, -1):
        level = level.insert(len(level), level._na_value)
    return level.take(codes)


@overload
def unstack(
    obj: Series, level: IndexLabel, fill_value=..., sort: bool = ...
) -> DataFrame: ...


@overload
def unstack(
    obj: Series | DataFrame, level: IndexLabel, fill_value=..., sort: bool = ...
) -> Series | DataFrame: ...


def unstack(
    obj: Series | DataFrame, level: IndexLabel, fill_value=None, sort: bool = True
) -> Series | DataFrame:
    index = obj.index
    # GH 19966 Make sure if MultiIndexed index has tuple name, they will be
    # recognised as a whole
    if isinstance(level, list) or (
        isinstance(level, tuple) and level not in index.names
    ):
        if len(level) == 0:
            return obj
        level_list = list(level)
    else:
        level_list = [level]
    levels = [index._get_level_number(lev) for lev in level_list]
    if len(set(levels)) != len(levels):
        raise ValueError("Cannot unstack the same level more than once")

    if not isinstance(index, MultiIndex):
        if isinstance(obj, DataFrame):
            return obj.T.stack()
        # GH 36113
        # Give nicer error messages when unstack a Series whose
        # Index is not a MultiIndex.
        raise ValueError(
            f"index must be a MultiIndex to unstack, {type(index)} was passed"
        )

    if len(set(levels)) == index.nlevels:
        # Nothing is left to label the rows.
        if isinstance(obj, Series):
            raise ValueError(
                "Cannot unstack all levels of the index of a Series; at least "
                "one level must remain"
            )
        obj = obj.set_axis(index._reorder_ilevels(levels), axis=0)
        return stack_v3(obj.T, list(range(index.nlevels)))

    unstacker = _Unstacker(index, levels, sort=sort)
    if isinstance(obj, Series):
        mgr = obj.to_frame()._mgr.unstack(unstacker, fill_value=fill_value)
        mgr.set_axis(0, unstacker.get_new_columns(None))
        return obj._constructor_expanddim_from_mgr(mgr, axes=mgr.axes)
    mgr = obj._mgr.unstack(unstacker, fill_value=fill_value)
    return obj._constructor_from_mgr(mgr, axes=mgr.axes)


def stack(
    frame: DataFrame, level=-1, dropna: bool = True, sort: bool = True
) -> Series | DataFrame:
    """
    Convert DataFrame to Series with multi-level Index. Columns become the
    second level of the resulting hierarchical index

    Returns
    -------
    stacked : Series or DataFrame
    """

    def stack_factorize(index):
        if index.is_unique:
            return index, np.arange(len(index))
        codes, categories = factorize_from_iterable(index)
        return categories, codes

    N, K = frame.shape

    # Will also convert negative level numbers and check if out of bounds.
    level_num = frame.columns._get_level_number(level)

    if isinstance(frame.columns, MultiIndex):
        return _stack_multi_columns(
            frame, level_num=level_num, dropna=dropna, sort=sort
        )
    elif isinstance(frame.index, MultiIndex):
        new_levels = list(frame.index.levels)
        new_codes = [lab.repeat(K) for lab in frame.index.codes]

        clev, clab = stack_factorize(frame.columns)
        new_levels.append(clev)
        new_codes.append(np.tile(clab, N).ravel())

        new_names = list(frame.index.names)
        new_names.append(frame.columns.name)
        new_index = MultiIndex(
            levels=new_levels, codes=new_codes, names=new_names, verify_integrity=False
        )
    else:
        levels, (ilab, clab) = zip(
            *map(stack_factorize, (frame.index, frame.columns)), strict=True
        )
        codes = ilab.repeat(K), np.tile(clab, N).ravel()
        new_index = MultiIndex(
            levels=levels,
            codes=codes,
            names=[frame.index.name, frame.columns.name],
            verify_integrity=False,
        )

    new_values: ArrayLike
    if not frame.empty and frame._is_homogeneous_type:
        # For homogeneous EAs, frame._values will coerce to object. So
        # we concatenate instead.
        dtypes = list(frame.dtypes._values)
        dtype = dtypes[0]

        if isinstance(dtype, ExtensionDtype):
            arr = dtype.construct_array_type()
            new_values = arr._concat_same_type(
                [col._values for _, col in frame.items()]  # pyrefly: ignore[bad-argument-type]
            )
            new_values = _reorder_for_extension_array_stack(new_values, N, K)
        else:
            # homogeneous, non-EA
            new_values = frame._values.ravel()

    else:
        # non-homogeneous
        new_values = frame._values.ravel()

    if dropna:
        mask = notna(new_values)
        new_values = new_values[mask]
        new_index = new_index[mask]

    return frame._constructor_sliced(new_values, index=new_index)


def stack_multiple(frame: DataFrame, level, dropna: bool = True, sort: bool = True):
    # If all passed levels match up to column names, no
    # ambiguity about what to do
    if all(lev in frame.columns.names for lev in level):
        result = frame
        for lev in level:
            # error: Incompatible types in assignment (expression has type
            # "Series | DataFrame", variable has type "DataFrame")
            result = stack(result, lev, dropna=dropna, sort=sort)  # type: ignore[assignment]  # pyrefly: ignore[bad-argument-type]

    # Otherwise, level numbers may change as each successive level is stacked
    elif all(isinstance(lev, int) for lev in level):
        # As each stack is done, the level numbers decrease, so we need
        #  to account for that when level is a sequence of ints
        result = frame
        # _get_level_number() checks level numbers are in range and converts
        # negative numbers to positive
        level = [frame.columns._get_level_number(lev) for lev in level]

        while level:
            lev = level.pop(0)
            # error: Incompatible types in assignment (expression has type
            # "Series | DataFrame", variable has type "DataFrame")
            result = stack(result, lev, dropna=dropna, sort=sort)  # type: ignore[assignment]  # pyrefly: ignore[bad-argument-type]
            # Decrement all level numbers greater than current, as these
            # have now shifted down by one
            level = [v if v <= lev else v - 1 for v in level]

    else:
        raise ValueError(
            "level should contain all level names or all level "
            "numbers, not a mixture of the two."
        )

    return result


def _stack_multi_column_index(columns: MultiIndex) -> MultiIndex | Index:
    """Creates a MultiIndex from the first N-1 levels of this MultiIndex."""
    if len(columns.levels) <= 2:
        return columns.levels[0]._rename(name=columns.names[0])  # pyrefly: ignore[no-any-return-explicit]

    levs = (
        [lev[c] if c >= 0 else None for c in codes]
        for lev, codes in zip(columns.levels[:-1], columns.codes[:-1], strict=True)
    )

    # Remove duplicate tuples in the MultiIndex.
    tuples = zip(*levs, strict=True)
    unique_tuples = (key for key, _ in itertools.groupby(tuples))
    new_levs = zip(*unique_tuples, strict=True)

    # The dtype of each level must be explicitly set to avoid inferring the wrong type.
    # See GH-36991.
    return MultiIndex.from_arrays(
        [
            # Not all indices can accept None values.
            Index(new_lev, dtype=lev.dtype) if None not in new_lev else new_lev
            for new_lev, lev in zip(new_levs, columns.levels[:-1], strict=True)
        ],
        names=columns.names[:-1],
    )


def _stack_multi_columns(
    frame: DataFrame, level_num: int = -1, dropna: bool = True, sort: bool = True
) -> DataFrame:
    def _convert_level_number(level_num: int, columns: Index):
        """
        Logic for converting the level number to something we can safely pass
        to swaplevel.

        If `level_num` matches a column name return the name from
        position `level_num`, otherwise return `level_num`.
        """
        if level_num in columns.names:
            return columns.names[level_num]

        return level_num

    this = frame.copy(deep=False)
    mi_cols = this.columns  # cast(MultiIndex, this.columns)
    assert isinstance(mi_cols, MultiIndex)  # caller is responsible

    # this makes life much simpler
    if level_num != mi_cols.nlevels - 1:
        # roll levels to put selected level at end
        roll_columns = mi_cols
        for i in range(level_num, mi_cols.nlevels - 1):
            # Need to check if the ints conflict with level names
            lev1 = _convert_level_number(i, roll_columns)
            lev2 = _convert_level_number(i + 1, roll_columns)
            roll_columns = roll_columns.swaplevel(lev1, lev2)
        this.columns = mi_cols = roll_columns

    if not mi_cols._is_lexsorted() and sort:
        # Workaround the edge case where 0 is one of the column names,
        # which interferes with trying to sort based on the first
        # level
        level_to_sort = _convert_level_number(0, mi_cols)
        this = this.sort_index(level=level_to_sort, axis=1)
        mi_cols = this.columns

    mi_cols = cast("MultiIndex", mi_cols)
    new_columns = _stack_multi_column_index(mi_cols)

    # time to ravel the values
    new_data = {}
    level_vals = mi_cols.levels[-1]
    level_codes = unique(mi_cols.codes[-1])
    if sort:
        level_codes = np.sort(level_codes)
    level_vals_nan = level_vals.insert(len(level_vals), None)

    level_vals_used = np.take(level_vals_nan, level_codes)
    levsize = len(level_codes)
    drop_cols = []
    for key in new_columns:
        try:
            loc = this.columns.get_loc(key)
        except KeyError:
            drop_cols.append(key)
            continue

        # can make more efficient?
        # we almost always return a slice
        # but if unsorted can get a boolean
        # indexer
        if not isinstance(loc, slice):
            slice_len = len(loc)  # type: ignore[arg-type]  # pyrefly: ignore[bad-argument-type]
        else:
            slice_len = loc.stop - loc.start

        if slice_len != levsize:
            chunk = this.loc[:, this.columns[loc]]
            chunk.columns = level_vals_nan.take(chunk.columns.codes[-1])
            value_slice = chunk.reindex(columns=level_vals_used).values
        else:
            subset = this.iloc[:, loc]
            dtype = find_common_type(subset.dtypes.tolist())
            if isinstance(dtype, ExtensionDtype):
                # TODO(EA2D): won't need special case, can go through .values
                #  paths below (might change to ._values)
                value_slice = dtype.construct_array_type()._concat_same_type(
                    [x._values.astype(dtype, copy=False) for _, x in subset.items()]
                )
                N, K = subset.shape
                idx = np.arange(N * K).reshape(K, N).T.reshape(-1)
                value_slice = value_slice.take(idx)
            else:
                value_slice = subset.values

        if value_slice.ndim > 1:
            # i.e. not extension
            value_slice = value_slice.ravel()

        new_data[key] = value_slice

    if len(drop_cols) > 0:
        new_columns = new_columns.difference(drop_cols)

    N = len(this)

    if isinstance(this.index, MultiIndex):
        new_levels = list(this.index.levels)
        new_names = list(this.index.names)
        new_codes = [lab.repeat(levsize) for lab in this.index.codes]
    else:
        old_codes, old_levels = factorize_from_iterable(this.index)
        new_levels = [old_levels]
        new_codes = [old_codes.repeat(levsize)]
        new_names = [this.index.name]  # something better?

    new_levels.append(level_vals)
    new_codes.append(np.tile(level_codes, N))
    new_names.append(frame.columns.names[level_num])

    new_index = MultiIndex(
        levels=new_levels, codes=new_codes, names=new_names, verify_integrity=False
    )

    result = frame._constructor(new_data, index=new_index, columns=new_columns)

    if frame.columns.nlevels > 1:
        desired_columns = frame.columns._drop_level_numbers([level_num]).unique()
        if not result.columns.equals(desired_columns):
            result = result[desired_columns]

    # more efficient way to go about this? can do the whole masking biz but
    # will only save a small amount of time...
    if dropna:
        result = result.dropna(axis=0, how="all")

    return result  # pyrefly: ignore[bad-return]


def _reorder_for_extension_array_stack(
    arr: ExtensionArray, n_rows: int, n_columns: int
) -> ExtensionArray:
    """
    Re-orders the values when stacking multiple extension-arrays.

    The indirect stacking method used for EAs requires a followup
    take to get the order correct.

    Parameters
    ----------
    arr : ExtensionArray
    n_rows, n_columns : int
        The number of rows and columns in the original DataFrame.

    Returns
    -------
    taken : ExtensionArray
        The original `arr` with elements re-ordered appropriately

    Examples
    --------
    >>> arr = np.array(["a", "b", "c", "d", "e", "f"])
    >>> _reorder_for_extension_array_stack(arr, 2, 3)
    array(['a', 'c', 'e', 'b', 'd', 'f'], dtype='<U1')

    >>> _reorder_for_extension_array_stack(arr, 3, 2)
    array(['a', 'd', 'b', 'e', 'c', 'f'], dtype='<U1')
    """
    # final take to get the order correct.
    # idx is an indexer like
    # [c0r0, c1r0, c2r0, ...,
    #  c0r1, c1r1, c2r1, ...]
    idx = np.arange(n_rows * n_columns).reshape(n_columns, n_rows).T.reshape(-1)
    return arr.take(idx)


def stack_v3(frame: DataFrame, level: list[int]) -> Series | DataFrame:
    if frame.columns.nunique() != len(frame.columns):
        raise ValueError("Columns with duplicate values are not supported in stack")
    if len(set(level)) != len(level):
        raise ValueError(
            f"level should not contain duplicate values, got level numbers {level}"
        )
    if not len(level):
        return frame
    columns = frame.columns
    set_levels = set(level)
    stack_cols = columns._drop_level_numbers(
        [k for k in range(columns.nlevels - 1, -1, -1) if k not in set_levels]
    )
    stack_uniques = stack_cols.unique()
    n_stack = len(stack_uniques)

    # Columns of the result; None when all levels are stacked and the result
    # is a Series.
    result_columns: Index | None
    if len(level) == columns.nlevels:
        result_columns = None
        result_column_codes = np.zeros(len(columns), dtype=np.intp)
        n_result_columns = 1
    else:
        remaining = columns._drop_level_numbers(sorted(level, reverse=True))
        result_columns = remaining.unique()
        result_column_codes = result_columns.get_indexer(remaining)
        n_result_columns = len(result_columns)

    # positions[s, j] is the position in frame.columns of the column holding
    # stacked value s of result column j, or -1 if frame has no such column.
    positions = np.full((n_stack, n_result_columns), -1, dtype=np.intp)
    positions[stack_uniques.get_indexer(stack_cols), result_column_codes] = np.arange(
        len(columns), dtype=np.intp
    )

    # Row r * n_stack + s of the result is row r of frame with stacked value s.
    len_df = len(frame)
    index_levels: list[Index | np.ndarray]
    if isinstance(frame.index, MultiIndex):
        index_levels = list(frame.index.levels)
        index_codes = [np.repeat(codes, n_stack) for codes in frame.index.codes]
    else:
        codes, uniques = factorize(frame.index)
        index_levels = [uniques]
        index_codes = [np.repeat(codes, n_stack)]

    ordered_stack_uniques: Index
    column_levels: list[Index | np.ndarray]
    if len(level) > 1:
        # Arrange levels in the order requested, e.g. level=[2, 0, 1]
        assert isinstance(stack_uniques, MultiIndex)
        ordered_stack_uniques = stack_uniques._reorder_ilevels(np.argsort(level))
        column_levels = list(ordered_stack_uniques.levels)
        column_codes = list(ordered_stack_uniques.codes)
    else:
        codes, uniques = factorize(stack_uniques)
        column_levels = [uniques]
        column_codes = [codes]
        ordered_stack_uniques = stack_uniques
    new_index = MultiIndex(
        levels=index_levels + column_levels,
        codes=index_codes + [np.tile(codes, len_df) for codes in column_codes],
        names=frame.index.names + list(ordered_stack_uniques.names),
        verify_integrity=False,
    )

    mgr_columns = default_index(n_result_columns)
    mgr = _stack_take(frame, positions, mgr_columns, new_index)
    if result_columns is None:
        result = frame._constructor_sliced_from_mgr(mgr.iget(0), axes=[new_index])
        result.name = None
        return result
    mgr.set_axis(0, result_columns)
    return frame._constructor_from_mgr(mgr, axes=mgr.axes)


def _stack_take(
    frame: DataFrame,
    positions: npt.NDArray[np.intp],
    columns: Index,
    index: MultiIndex,
) -> BlockManager:
    """
    Gather the values of the stacked frame.

    Parameters
    ----------
    frame : DataFrame
        DataFrame that is to be stacked.
    positions : np.ndarray[intp] of shape (n_stack, n_result_columns)
        positions[s, j] is the position in frame.columns of the column feeding
        stacked value s of result column j, or -1 where that is missing.
    columns : Index
        Columns of the returned BlockManager.
    index : MultiIndex
        Index of the returned BlockManager, of length len(frame) * n_stack.

    Returns
    -------
    BlockManager
        Row ``r * n_stack + s`` of column j holds row r of the frame column
        ``positions[s, j]``.
    """
    n_stack, n_result_columns = positions.shape
    len_df = len(frame)
    mgr = frame._mgr
    # With no rows, no value is missing even where a combination is.
    missing = (positions == -1).any(axis=0) & (len_df > 0)

    if len(frame.columns) == 0:
        # Nothing to take from; the result has no rows.
        empty = frame._values
        assert isinstance(empty, np.ndarray)
        arrays: list[ArrayLike] = [
            np.empty(0, dtype=empty.dtype) for _ in range(n_result_columns)
        ]
        return arrays_to_mgr(arrays, columns, index, verify_integrity=False)

    blk = mgr.blocks[0]
    if mgr.is_single_block and isinstance(blk.values, np.ndarray):
        # Take the rows of the block for each (j, s) pair, then interleave the
        # rows of the frame with the stacked values via a transpose. Only the
        # result columns with missing values need allow_fill, which may
        # change the dtype, so they get a block of their own.
        values = blk.values
        # Convert positions in frame.columns to rows of the block, keeping -1
        blk_positions = np.where(positions == -1, -1, mgr.blklocs[positions])
        blocks = []
        for allow_fill in (False, True):
            locs = np.flatnonzero(missing == allow_fill)
            if not len(locs):
                continue
            indexer = blk_positions[:, locs].T.ravel()
            if not allow_fill and lib.is_range_indexer(indexer, len(values)):
                taken = values
            else:
                taken = algos.take_nd(values, indexer, axis=0, allow_fill=allow_fill)
            new_values = (
                taken.reshape(len(locs), n_stack, len_df)
                .transpose(0, 2, 1)
                .reshape(len(locs), len_df * n_stack)
            )
            refs = blk.refs if np.may_share_memory(new_values, values) else None
            blocks.append(
                new_block_2d(new_values, placement=BlockPlacement(locs), refs=refs)
            )
        return BlockManager(tuple(blocks), [columns, index], verify_integrity=False)

    # Result column j takes from the concatenation of the frame columns feeding
    # it, so that missing combinations do not affect its dtype. Row
    # r * n_stack + s comes from row r of the column for stacked value s, or
    # is missing when frame has no such column.
    rows = np.arange(len_df, dtype=np.intp)[:, None]
    interleave = (rows + len_df * np.arange(n_stack, dtype=np.intp)).ravel()
    arrays = []
    for j in range(n_result_columns):
        locs = positions[:, j]
        present = locs != -1
        stacked = concat_compat(
            [frame._ixs(loc, axis=1)._values for loc in locs[present]]
        )
        if missing[j]:
            offsets = (np.cumsum(present) - 1) * len_df
            indexer = np.where(present, offsets + rows, -1).ravel()
        else:
            indexer = interleave
        arrays.append(algos.take_nd(stacked, indexer, allow_fill=bool(missing[j])))
    return arrays_to_mgr(arrays, columns, index, verify_integrity=False)
