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
import pandas._libs.reshape as libreshape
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
from pandas.core.dtypes.common import (
    ensure_platform_int,
    is_1d_only_ea_dtype,
    is_integer,
    needs_i8_conversion,
)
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
from pandas.core.arrays._mixins import NDArrayBackedExtensionArray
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
    decons_obs_group_ids,
    get_group_index,
    get_group_index_sorter,
)

if TYPE_CHECKING:
    from pandas._typing import (
        ArrayLike,
        Level,
        npt,
    )

    from pandas.core.arrays import ExtensionArray
    from pandas.core.indexes.frozen import FrozenList


class _Unstacker:
    """
    Helper class to unstack data / pivot with multi-level index

    Parameters
    ----------
    index : MultiIndex
    level : int or str, default last level
        Level to "unstack". Accepts a name for the level.
    fill_value : scalar, optional
        Default value to fill in missing values if subgroups do not have the
        same set of labels. By default, missing values will be replaced with
        the default fill value for that data type, NaN for float, NaT for
        datetimelike, etc. For integer types, by default data will converted to
        float and missing values will be set to NaN.
    constructor : object
        Pandas ``DataFrame`` or subclass used to create unstacked
        response.  If None, DataFrame will be used.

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

    Returns
    -------
    unstacked : DataFrame
    """

    def __init__(
        self, index: MultiIndex, level: Level, constructor, sort: bool = True
    ) -> None:
        self.constructor = constructor
        self.sort = sort

        self.index = index.remove_unused_levels()

        self.level = self.index._get_level_number(level)

        # `nan` values have code `-1`, when sorting, we lift to assign them
        # at index 0
        self.has_nan = -1 in self.index.codes[self.level]
        should_lift = self.has_nan and self.sort
        self.lift = 1 if should_lift else 0

        # Note: the "pop" below alters these in-place.
        self.new_index_levels = list(self.index.levels)
        self.new_index_names = list(self.index.names)

        self.removed_name = self.new_index_names.pop(self.level)
        self.removed_level = self.new_index_levels.pop(self.level)
        self.removed_level_full = index.levels[self.level]
        self.unique_nan_index: int = -1
        self._level_code_map: npt.NDArray[np.intp] | None = None
        if not self.sort:
            unique_codes: np.ndarray = unique(self.index.codes[self.level])
            if self.has_nan:
                # drop nan codes, because they are not represented in level
                nan_mask = unique_codes == -1

                unique_codes = unique_codes[~nan_mask]
                self.unique_nan_index = np.flatnonzero(nan_mask)[0]

            self.removed_level = self.removed_level.take(unique_codes)
            self.removed_level_full = self.removed_level_full.take(unique_codes)
        elif any(lev.hasnans for lev in self.index.levels):
            # remove_unused_levels returns the index unpruned when a level holds
            #  NaN as a value (GH#37510) -- and only then -- so the unstacked
            #  level can keep a value no row uses, which would get a column of
            #  its own below.
            level_codes = self.index.codes[self.level]
            used = np.zeros(len(self.removed_level), dtype=bool)
            used[level_codes[level_codes != -1]] = True
            if not used.all():
                self.removed_level = self.removed_level[used]
                self._level_code_map = np.cumsum(used, dtype=np.intp) - 1

        if config["mode"]["performance_warnings"]:
            # GH#20601: warn when the mask built in _make_selectors would have
            #  more cells than int32 can index. GH#26314: warn, don't raise.
            # num_rows, num_columns are that mask's full_shape (GH#10582).
            num_rows = self._comp_index_and_ngroups[1]
            num_columns = self.index.levshape[self.level] + self.has_nan
            num_cells = num_rows * num_columns
            if num_cells > np.iinfo(np.int32).max:
                warnings.warn(
                    f"The following operation may generate {num_cells} cells "
                    f"in the resulting pandas object.",
                    PerformanceWarning,
                    stacklevel=find_stack_level(),
                )

        self._make_selectors()

    @cache_readonly
    def _comp_index_and_ngroups(self) -> tuple[npt.NDArray[np.intp], int]:
        """
        For each entry of self.index, the row of the result it belongs to.

        With sort=True the rows are numbered lexicographically; with sort=False
        they are numbered by first appearance. Either way the number is the
        position the row occupies in the result, which the rest of the class
        relies on: the values land in row `comp_index` (see _make_selectors) and
        `compressor` reads the labels back out in that same order.
        """
        level_num = self.level
        levs = self.index.levels
        codes = self.index.codes
        remaining_labels = list(codes[:level_num] + codes[level_num + 1 :])
        remaining_levels = levs[:level_num] + levs[level_num + 1 :]
        sizes = tuple(len(lev) for lev in remaining_levels)

        ids = get_group_index(remaining_labels, sizes, sort=True, xnull=False)
        comp_index, obs_ids = compress_group_index(ids, sort=self.sort)
        return ensure_platform_int(comp_index), len(obs_ids)

    @cache_readonly
    def _unstacked_level_codes(self) -> np.ndarray:
        """
        For each entry of self.index, the column of the result it belongs to.

        Note this is not a position within self.removed_level: with sort=False
        NaN gets a column of its own but is absent from removed_level.
        """
        level_codes = self.index.codes[self.level]
        if self.sort:
            # -1 for NaN; self.lift shifts those into position 0.
            if self._level_code_map is None:
                return level_codes
            # renumber past the dropped entries, keeping -1 for NaN
            return np.where(level_codes == -1, -1, self._level_code_map[level_codes])
        # removed_level is in order of first appearance, and so is this, with
        #  NaN numbered wherever it first appeared (see unique_nan_index).
        return factorize(level_codes)[0]

    @cache_readonly
    def _indexer(self) -> npt.NDArray[np.intp]:
        # libreshape.unstack walks the values in the order they occupy in the
        #  result, so sort the rows by (result row, result column).
        comp_index, ngroups = self._comp_index_and_ngroups
        stride = len(self.removed_level) + self.has_nan
        keys = [comp_index, self._unstacked_level_codes]

        # xnull=False shifts a -1 code to 0, which is where _make_selectors puts
        #  it too via self.lift, so the two orderings stay in step.
        ids = get_group_index(keys, (ngroups, stride), sort=True, xnull=False)
        comp_ids, obs_ids = compress_group_index(ids, sort=True)
        return get_group_index_sorter(ensure_platform_int(comp_ids), len(obs_ids))

    @cache_readonly
    def _indexer_is_identity(self) -> bool:
        # Note: index.is_monotonic_increasing would be wrong here: it reflects
        #  tuple values, which can be monotonic while the codes are not (GH#65107).
        return lib.is_range_indexer(self._indexer, len(self.index))

    def _make_sorted_values(self, values: np.ndarray) -> np.ndarray:
        if self._indexer_is_identity:
            return values
        sorted_values = algos.take_nd(values, self._indexer, axis=0, allow_fill=False)
        return sorted_values

    def _make_selectors(self) -> None:
        comp_index, ngroups = self._comp_index_and_ngroups

        stride = len(self.removed_level) + self.has_nan
        self.full_shape = ngroups, stride

        # make the mask
        selector = self._unstacked_level_codes + stride * comp_index + self.lift
        mask = np.zeros(np.prod(self.full_shape), dtype=bool)
        mask.put(selector, True)

        if mask.sum() < len(self.index):
            raise ValueError("Index contains duplicate entries, cannot reshape")

        self.mask = mask
        # For each row of the result, the position of an entry of self.index
        #  belonging to it. All such entries agree on the remaining levels, so
        #  which one we keep does not matter.
        compressor = np.empty(ngroups, dtype=np.intp)
        compressor[comp_index] = np.arange(len(comp_index))
        self.compressor = compressor

    @cache_readonly
    def mask_all(self) -> bool:
        return bool(self.mask.all())

    @cache_readonly
    def arange_result(self) -> npt.NDArray[np.intp]:
        # We cache this for reuse in ExtensionBlock._unstack
        dummy_arr = np.arange(len(self.index), dtype=np.intp)
        return self.get_new_values(dummy_arr, fill_value=-1)

    def get_result(self, obj, value_columns, fill_value) -> DataFrame:
        values = obj._values
        if values.ndim == 1:
            values = values[:, np.newaxis]

        if value_columns is None and values.shape[1] != 1:  # pragma: no cover
            raise ValueError("must pass column labels for multi-column data")

        new_values = self.get_new_values(values, fill_value)
        columns = self.get_new_columns(value_columns)
        index = self.new_index

        result = self.constructor(
            new_values, index=index, columns=columns, dtype=new_values.dtype, copy=False
        )
        if isinstance(values, np.ndarray):
            base, new_base = values.base, new_values.base
        elif isinstance(values, NDArrayBackedExtensionArray):
            base, new_base = values._ndarray.base, new_values._ndarray.base
        else:
            base, new_base = 1, 2  # type: ignore[assignment]
        if base is new_base:
            # We can only get here if one of the dimensions is size 1
            result._mgr.add_references(obj._mgr)
        return result

    def get_new_values(self, values, fill_value=None):
        if values.ndim == 1:
            values = values[:, np.newaxis]

        sorted_values = self._make_sorted_values(values)

        # place the values
        length, width = self.full_shape
        stride = values.shape[1]
        result_width = width * stride
        result_shape = (length, result_width)
        mask = self.mask
        mask_all = self.mask_all

        # we can simply reshape if we don't have a mask
        if mask_all and len(values):
            # sorted_values matches values when _indexer_is_identity,
            #  i.e. when the codes-based sort indexer is a no-op.
            #  _make_sorted_values short-circuits that case and returns
            #  values directly.
            new_values = (
                sorted_values.reshape(length, width, stride)
                .swapaxes(1, 2)
                .reshape(result_shape)
            )
            return new_values

        dtype = values.dtype

        if isinstance(dtype, ExtensionDtype):
            # GH#41875
            # We are assuming that fill_value can be held by this dtype,
            #  unlike the non-EA case that promotes.
            cls = dtype.construct_array_type()
            new_values = cls._empty(result_shape, dtype=dtype)
            if not mask_all:
                new_values[:] = fill_value
        else:
            if not mask_all:
                old_dtype = dtype
                dtype, fill_value = maybe_promote(dtype, fill_value)
                if old_dtype != dtype:
                    if old_dtype.kind not in "iub":
                        warnings.warn(
                            # GH#12189, GH#53868
                            "Using a fill_value that cannot be held in the existing "
                            "dtype is deprecated and will raise in a future version.",
                            Pandas4Warning,
                            stacklevel=find_stack_level(),
                        )
                    elif not isna(fill_value):
                        warnings.warn(
                            # GH#12189, GH#53868
                            "Using a fill_value that cannot be held in the existing "
                            "dtype is deprecated and will raise in a future version.",
                            Pandas4Warning,
                            stacklevel=find_stack_level(),
                        )
            new_values = np.empty(result_shape, dtype=dtype)
            if not mask_all:
                new_values.fill(fill_value)

        name = dtype.name

        # we need to convert to a basic dtype
        # and possibly coerce an input to our output dtype
        # e.g. ints -> floats
        if needs_i8_conversion(values.dtype):
            sorted_values = sorted_values.view("i8")
            new_values = new_values.view("i8")
        else:
            sorted_values = sorted_values.astype(name, copy=False)

        # fill in our values
        libreshape.unstack(
            sorted_values,
            mask.view("u1"),
            stride,
            length,
            width,
            new_values,
        )

        # reconstruct dtype if needed
        if needs_i8_conversion(values.dtype):
            # view as datetime64 so we can wrap in DatetimeArray and use
            #  DTA's view method
            new_values = new_values.view("M8[ns]")
            new_values = ensure_wrapped_if_datetimelike(new_values)
            new_values = new_values.view(values.dtype)

        return new_values

    def get_new_columns(self, value_columns: Index | None):
        if value_columns is None:
            if not self.has_nan:
                return self.removed_level._rename(name=self.removed_name)

            nan_index = 0 if self.sort else self.unique_nan_index
            lev = self.removed_level.insert(
                nan_index, item=self.removed_level._na_value
            )
            return lev.rename(self.removed_name)

        stride = len(self.removed_level) + self.has_nan
        width = len(value_columns)
        propagator = np.repeat(np.arange(width), stride)

        new_levels: FrozenList | list[Index]

        if isinstance(value_columns, MultiIndex):
            new_levels = value_columns.levels + (self.removed_level_full,)  # pyright: ignore[reportOperatorIssue] # noqa: RUF005
            new_names = value_columns.names + (self.removed_name,)  # noqa: RUF005

            new_codes = [lab.take(propagator) for lab in value_columns.codes]
        else:
            new_levels = [
                value_columns,
                self.removed_level_full,
            ]
            new_names = [value_columns.name, self.removed_name]
            new_codes = [propagator]

        repeater = self._repeater

        # The entire level is then just a repetition of the single chunk:
        new_codes.append(np.tile(repeater, width))
        return MultiIndex(
            levels=new_levels, codes=new_codes, names=new_names, verify_integrity=False
        )

    @cache_readonly
    def _repeater(self) -> np.ndarray:
        # The two indices differ only if the unstacked level had unused items:
        if len(self.removed_level_full) != len(self.removed_level):
            # In this case, we remap the new codes to the original level:
            repeater = self.removed_level_full.get_indexer(self.removed_level)
            if self.has_nan:
                # insert nan index at first position
                repeater = np.insert(repeater, 0, -1)
        else:
            # Otherwise, we just use each level item exactly once:
            stride = len(self.removed_level) + self.has_nan
            repeater = np.arange(stride) - self.lift
            if self.has_nan and not self.sort:
                assert self.unique_nan_index > -1, (
                    "`unique_nan_index` not properly initialized"
                )
                # assign -1 where should be nan according to the unique values.
                repeater[self.unique_nan_index] = -1
                # compensate for the removed index level
                repeater[self.unique_nan_index + 1 :] -= 1

        return repeater

    @cache_readonly
    def new_index(self) -> MultiIndex | Index:
        # Does not depend on values or value_columns
        level_num = self.level
        codes = self.index.codes
        labels = codes[:level_num] + codes[level_num + 1 :]
        result_codes = [lab.take(self.compressor) for lab in labels]

        # construct the new index
        if len(self.new_index_levels) == 1:
            level, level_codes = self.new_index_levels[0], result_codes[0]
            if lib.has_sentinel(level_codes, -1):
                level = level.insert(len(level), level._na_value)
            return level.take(level_codes).rename(self.new_index_names[0])

        return MultiIndex(
            levels=self.new_index_levels,
            codes=result_codes,
            names=self.new_index_names,
            verify_integrity=False,
        )


def _unstack_multiple(
    data: Series | DataFrame, clocs, fill_value=None, sort: bool = True
):
    if len(clocs) == 0:
        return data

    # NOTE: This doesn't deal with hierarchical columns yet

    index = data.index
    index = cast("MultiIndex", index)  # caller is responsible for checking

    # GH 19966 Make sure if MultiIndexed index has tuple name, they will be
    # recognised as a whole
    if clocs in index.names:
        clocs = [clocs]
    clocs = [index._get_level_number(i) for i in clocs]

    rlocs = [i for i in range(index.nlevels) if i not in clocs]

    clevels = [index.levels[i] for i in clocs]
    ccodes = [index.codes[i] for i in clocs]
    cnames = [index.names[i] for i in clocs]
    rlevels = [index.levels[i] for i in rlocs]
    rcodes = [index.codes[i] for i in rlocs]
    rnames = [index.names[i] for i in rlocs]

    shape = tuple(len(x) for x in clevels)
    group_index = get_group_index(ccodes, shape, sort=False, xnull=False)

    comp_ids, obs_ids = compress_group_index(group_index, sort=False)
    recons_codes = decons_obs_group_ids(comp_ids, obs_ids, shape, ccodes, xnull=False)

    if not rlocs:
        # Everything is in clocs, so the dummy df has a regular index
        dummy_index = Index(obs_ids, name="__placeholder__", copy=False)
    else:
        dummy_index = MultiIndex(
            levels=[*rlevels, obs_ids],
            codes=[*rcodes, comp_ids],
            names=[*rnames, "__placeholder__"],
            verify_integrity=False,
        )

    if isinstance(data, Series):
        dummy = data.copy(deep=False)
        dummy.index = dummy_index

        unstacked = dummy.unstack("__placeholder__", fill_value=fill_value, sort=sort)
        new_levels = clevels
        new_names = cnames
        new_codes = recons_codes
    else:
        if isinstance(data.columns, MultiIndex):
            result = data
            while clocs:
                val = clocs.pop(0)
                # error: Incompatible types in assignment (expression has type
                # "DataFrame | Series", variable has type "DataFrame")
                result = result.unstack(  # type: ignore[assignment]
                    val, fill_value=fill_value, sort=sort
                )
                clocs = [v if v < val else v - 1 for v in clocs]

            return result

        # GH#42579 deep=False to avoid consolidating
        dummy_df = data.copy(deep=False)
        dummy_df.index = dummy_index

        # error: Incompatible types in assignment (expression has type "DataFrame |
        # Series", variable has type "DataFrame")
        unstacked = dummy_df.unstack(  # type: ignore[assignment]
            "__placeholder__", fill_value=fill_value, sort=sort
        )
        if isinstance(unstacked, Series):
            unstcols = unstacked.index
        else:
            unstcols = unstacked.columns
        assert isinstance(unstcols, MultiIndex)  # for mypy
        new_levels = [unstcols.levels[0], *clevels]
        new_names = [data.columns.name, *cnames]

        new_codes = [unstcols.codes[0]]
        new_codes.extend(rec.take(unstcols.codes[-1]) for rec in recons_codes)

    new_columns = MultiIndex(
        levels=new_levels, codes=new_codes, names=new_names, verify_integrity=False
    )

    if isinstance(unstacked, Series):
        unstacked.index = new_columns
    else:
        unstacked.columns = new_columns

    return unstacked


@overload
def unstack(obj: Series, level, fill_value=..., sort: bool = ...) -> DataFrame: ...


@overload
def unstack(
    obj: Series | DataFrame, level, fill_value=..., sort: bool = ...
) -> Series | DataFrame: ...


def unstack(
    obj: Series | DataFrame, level, fill_value=None, sort: bool = True
) -> Series | DataFrame:
    if isinstance(level, (tuple, list)):
        if len(level) != 1:
            # _unstack_multiple only handles MultiIndexes,
            # and isn't needed for a single level
            return _unstack_multiple(obj, level, fill_value=fill_value, sort=sort)
        else:
            level = level[0]

    if not is_integer(level) and not level == "__placeholder__":
        # check if level is valid in case of regular index
        obj.index._get_level_number(level)

    if isinstance(obj, DataFrame):
        if isinstance(obj.index, MultiIndex):
            return _unstack_frame(obj, level, fill_value=fill_value, sort=sort)
        else:
            return obj.T.stack()
    elif not isinstance(obj.index, MultiIndex):
        # GH 36113
        # Give nicer error messages when unstack a Series whose
        # Index is not a MultiIndex.
        raise ValueError(
            f"index must be a MultiIndex to unstack, {type(obj.index)} was passed"
        )
    else:
        if is_1d_only_ea_dtype(obj.dtype):
            return _unstack_extension_series(obj, level, fill_value, sort=sort)
        unstacker = _Unstacker(
            obj.index, level=level, constructor=obj._constructor_expanddim, sort=sort
        )
        return unstacker.get_result(obj, value_columns=None, fill_value=fill_value)


def _unstack_frame(
    obj: DataFrame, level, fill_value=None, sort: bool = True
) -> DataFrame:
    assert isinstance(obj.index, MultiIndex)  # checked by caller
    unstacker = _Unstacker(
        obj.index, level=level, constructor=obj._constructor, sort=sort
    )

    if not obj._can_fast_transpose:
        mgr = obj._mgr.unstack(unstacker, fill_value=fill_value)
        return obj._constructor_from_mgr(mgr, axes=mgr.axes)
    else:
        return unstacker.get_result(
            obj, value_columns=obj.columns, fill_value=fill_value
        )


def _unstack_extension_series(
    series: Series, level, fill_value, sort: bool
) -> DataFrame:
    """
    Unstack an ExtensionArray-backed Series.

    The ExtensionDtype is preserved.

    Parameters
    ----------
    series : Series
        A Series with an ExtensionArray for values
    level : Any
        The level name or number.
    fill_value : Any
        The user-level (not physical storage) fill value to use for
        missing values introduced by the reshape. Passed to
        ``series.values.take``.
    sort : bool
        Whether to sort the resulting MuliIndex levels

    Returns
    -------
    DataFrame
        Each column of the DataFrame will have the same dtype as
        the input Series.
    """
    # Defer to the logic in ExtensionBlock._unstack
    df = series.to_frame()
    result = df.unstack(level=level, fill_value=fill_value, sort=sort)

    # equiv: result.droplevel(level=0, axis=1)
    #  but this avoids an extra copy
    result.columns = result.columns._drop_level_numbers([0])
    # error: Incompatible return value type (got "DataFrame | Series", expected
    # "DataFrame")
    return result  # type: ignore[return-value]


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
                [col._values for _, col in frame.items()]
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
            result = stack(result, lev, dropna=dropna, sort=sort)  # type: ignore[assignment]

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
            result = stack(result, lev, dropna=dropna, sort=sort)  # type: ignore[assignment]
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
        return columns.levels[0]._rename(name=columns.names[0])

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
            slice_len = len(loc)  # type: ignore[arg-type]  # pyright: ignore[reportArgumentType]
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

    return result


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
