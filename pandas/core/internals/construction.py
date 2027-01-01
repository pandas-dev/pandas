"""
Functions for preparing various inputs passed to the DataFrame or Series
constructors before passing them to a BlockManager.
"""

from __future__ import annotations

from collections import (
    abc,
    defaultdict,
)
from typing import (
    TYPE_CHECKING,
    Any,
)
import warnings

import numpy as np
from numpy import ma

from pandas._config import using_string_dtype

from pandas._libs import lib
from pandas.compat import is_dict_or_frozendict
from pandas.errors import Pandas4Warning
from pandas.util._exceptions import find_stack_level

from pandas.core.dtypes.astype import (
    astype_array,
    astype_is_view,
)
from pandas.core.dtypes.cast import (
    construct_1d_arraylike_from_scalar,
    construct_1d_object_array_from_listlike,
    construct_2d_arraylike_from_scalar,
    dict_compat,
    find_common_type,
    infer_dtype_from_scalar,
    maybe_cast_to_datetime,
)
from pandas.core.dtypes.common import (
    is_1d_only_ea_dtype,
    is_integer_dtype,
    is_list_like,
    is_named_tuple,
    is_object_dtype,
    is_scalar,
)
from pandas.core.dtypes.concat import concat_compat
from pandas.core.dtypes.dtypes import (
    BaseMaskedDtype,
    ExtensionDtype,
)
from pandas.core.dtypes.generic import (
    ABCDataFrame,
    ABCSeries,
)
from pandas.core.dtypes.missing import isna

from pandas.core import (
    algorithms,
    common as com,
)
from pandas.core.arrays import (
    BaseMaskedArray,
    ExtensionArray,
)
from pandas.core.arrays._mixins import NDArrayBackedExtensionArray
from pandas.core.arrays.string_ import StringDtype
from pandas.core.construction import (
    array as pd_array,
    extract_array,
    range_to_ndarray,
    sanitize_array,
    warn_compound_dtype,
)
from pandas.core.indexes.api import (
    DatetimeIndex,
    Index,
    MultiIndex,
    TimedeltaIndex,
    default_index,
    ensure_index,
    get_objs_combined_axis,
    maybe_sequence_to_range,
    union_indexes,
)
from pandas.core.internals.blocks import (
    BlockPlacement,
    ensure_block_shape,
    new_block,
    new_block_2d,
)
from pandas.core.internals.managers import (
    BlockManager,
    create_block_manager_from_blocks,
    create_block_manager_from_column_arrays,
)

if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Hashable,
        Iterator,
        Mapping,
        Sequence,
    )

    from pandas._libs.internals import BlockValuesRefs
    from pandas._typing import (
        ArrayLike,
        DtypeBackend,
        DtypeObj,
        Manager,
        npt,
    )

    from pandas.core.internals.blocks import Block
    from pandas.core.internals.managers import BlockManager
# ---------------------------------------------------------------------
# BlockManager Interface


def arrays_to_mgr(
    arrays,
    columns: Index,
    index,
    *,
    dtype: DtypeObj | Mapping[Hashable, DtypeObj | None] | None = None,
    verify_integrity: bool = True,
    consolidate: bool = True,
) -> BlockManager:
    """
    Segregate Series based on type and coerce into matrices.

    Needs to handle a lot of exceptional cases.
    """
    columns = ensure_index(columns)
    if len(columns) != len(arrays):
        raise ValueError("len(arrays) must match len(columns)")

    if verify_integrity:
        # figure out the index, if necessary
        if index is None:
            index = _extract_index(arrays)
        else:
            index = ensure_index(index)

        # when consolidating, also copy inputs it won't, see _homogenize
        arrays, refs = _homogenize(
            arrays, index, _resolve_dtypes(dtype, columns), copy=consolidate
        )
        # _homogenize ensures
        #  - all(len(x) == len(index) for x in arrays)
        #  - all(x.ndim == 1 for x in arrays)
        #  - all(isinstance(x, (np.ndarray, ExtensionArray)) for x in arrays)
        #  - all(type(x) is not NumpyExtensionArray for x in arrays)

    else:
        index = ensure_index(index)
        arrays = [extract_array(x, extract_numpy=True) for x in arrays]
        # with _from_arrays, the passed arrays should never be Series objects
        refs = [None] * len(arrays)

        # Reached via DataFrame._from_arrays; we do minimal validation here
        for arr in arrays:
            if (
                not isinstance(arr, (np.ndarray, ExtensionArray))
                or arr.ndim != 1
                or len(arr) != len(index)
            ):
                raise ValueError(
                    "Arrays must be 1-dimensional np.ndarray or ExtensionArray "
                    "with length matching len(index)"
                )

    # from BlockManager perspective
    axes = [columns, index]

    return create_block_manager_from_column_arrays(
        arrays, axes, consolidate=consolidate, refs=refs
    )


def rec_array_to_mgr(
    data: np.rec.recarray | np.ndarray,
    index,
    columns,
    dtype: DtypeObj | Mapping[Hashable, DtypeObj | None] | None,
    copy: bool,
) -> Manager:
    """
    Extract from a masked rec array and create the manager.
    """
    # essentially process a record array then fill it
    fdata = ma.getdata(data)
    if index is None:
        index = default_index(len(fdata))
    else:
        index = ensure_index(index)

    if columns is not None:
        columns = ensure_index(columns)
    arrays, arr_columns = to_arrays(fdata, columns)

    # create the manager

    arrays, arr_columns = reorder_arrays(arrays, arr_columns, columns, len(index))
    if columns is None:
        columns = arr_columns

    mgr = arrays_to_mgr(arrays, columns, index, dtype=dtype)

    if copy:
        mgr = mgr.copy(deep=True)
    return mgr


# ---------------------------------------------------------------------
# DataFrame Constructor Interface


def _views_as_ea(arr, dtype: DtypeObj | None) -> bool:
    """
    Would casting ``arr`` to the extension ``dtype`` view its data?
    """
    return (
        isinstance(dtype, ExtensionDtype)
        and isinstance(arr, (np.ndarray, ABCSeries, ExtensionArray))
        and astype_is_view(arr.dtype, dtype)
    )


def ndarray_to_mgr(
    values,
    index,
    columns,
    dtype: DtypeObj | Mapping[Hashable, DtypeObj | None] | None,
    copy: bool,
) -> Manager:
    # used in DataFrame.__init__
    # input must be an ndarray, list, Series, Index, ExtensionArray
    infer_object = not isinstance(values, (ABCSeries, Index, ExtensionArray))
    dtype_map = None
    if isinstance(dtype, abc.Mapping):
        # GH#71142 build as for dtype=None, then cast the mapped columns
        dtype_map, dtype = dtype, None

    if isinstance(values, ABCSeries):
        if columns is None:
            if values.name is not None:
                columns = Index([values.name])
        if index is None:
            index = values.index
        else:
            values = values.reindex(index)

        # zero len case (GH #2234)
        if not len(values) and columns is not None and len(columns):
            values = np.empty((0, 1), dtype=object)

    vdtype = getattr(values, "dtype", None)
    refs = None
    if is_1d_only_ea_dtype(vdtype) or is_1d_only_ea_dtype(dtype):
        # GH#19157

        if isinstance(values, (np.ndarray, ExtensionArray)) and values.ndim > 1:
            # GH#12513 an EA dtype passed with a 2D array, split into
            #  multiple EAs that view the values
            # error: No overload variant of "__getitem__" of "ExtensionArray"
            # matches argument type "Tuple[slice, int]"
            values = [
                values[:, n]  # type: ignore[call-overload]
                for n in range(values.shape[1])
            ]
        else:
            values = [values]

        # Copy 1d-only EAs and arrays the cast would view
        if copy:
            values = [
                (x.copy(deep=True) if isinstance(x, Index) else x.copy())
                if (
                    isinstance(x, (ExtensionArray, Index, ABCSeries))
                    and is_1d_only_ea_dtype(x.dtype)
                )
                or _views_as_ea(x, dtype)
                else x
                for x in values
            ]

        if columns is None:
            columns = Index(range(len(values)))
        else:
            columns = ensure_index(columns)

        return arrays_to_mgr(
            values,
            columns,
            index,
            dtype=dtype if dtype_map is None else dtype_map,
            consolidate=copy,
        )

    if isinstance(values, (ABCSeries, Index)):
        if not copy and (dtype is None or astype_is_view(values.dtype, dtype)):
            refs = values._references

    if isinstance(vdtype, ExtensionDtype):
        # i.e. Datetime64TZ, PeriodDtype; cases with is_1d_only_ea_dtype(vdtype)
        #  are already caught above
        values = extract_array(values, extract_numpy=True)
        if copy:
            values = values.copy()
        if values.ndim == 1:
            values = values.reshape(-1, 1)

    elif isinstance(values, (ABCSeries, Index)):
        if copy:
            values = values._values.copy()
        else:
            values = values._values

        values = _ensure_2d(values)

    elif isinstance(values, (np.ndarray, ExtensionArray)):
        # drop subclass info
        if copy and (dtype is None or astype_is_view(values.dtype, dtype)):
            # only force a copy now if copy=True was requested
            # and a subsequent `astype` will not already result in a copy
            values = np.array(values, copy=True, order="F")
        else:
            values = np.asarray(values)
        values = _ensure_2d(values)

    else:
        # by definition an array here
        # the dtypes will be coerced to a single dtype
        values = _prep_ndarraylike(values, copy=copy, dtype=dtype)

    if dtype is not None and values.dtype != dtype:
        # GH#40110 see similar check inside sanitize_array
        values = sanitize_array(
            values,
            None,
            dtype=dtype,
            copy=copy,
            allow_2d=True,
        )
    elif isinstance(values, np.ndarray) and values.dtype.names is not None:
        # GH#49388 e.g. a list of 0-dim structured arrays
        warn_compound_dtype()

    # _prep_ndarraylike ensures that values.ndim == 2 at this point
    index, columns = _get_axes(
        values.shape[0], values.shape[1], index=index, columns=columns
    )

    _check_values_indices_shape_match(values, index, columns)

    values = values.T

    # if we don't have a dtype specified, then try to convert objects
    # on the entire block; this is to convert if we have datetimelike's
    # embedded in an object type
    if dtype is None and infer_object and is_object_dtype(values.dtype):
        obj_columns = list(values)
        maybe_datetime = [
            lib.maybe_convert_objects(
                x,
                # Here we do not convert numeric dtypes, as if we wanted that,
                #  numpy would have done it for us.
                convert_numeric=False,
                convert_non_numeric=True,
                convert_to_nullable_dtype=False,
                dtype_if_all_nat=np.dtype("M8[s]"),
            )
            for x in obj_columns
        ]
        # don't convert (and copy) the objects if no type inference occurs
        if any(x is not y for x, y in zip(obj_columns, maybe_datetime, strict=True)):
            block_values = [
                new_block_2d(ensure_block_shape(dval, 2), placement=BlockPlacement(n))
                for n, dval in enumerate(maybe_datetime)
            ]
        else:
            bp = BlockPlacement(slice(len(columns)))
            nb = new_block_2d(values, placement=bp, refs=refs)
            block_values = [nb]
    elif dtype is None and values.dtype.kind == "U" and using_string_dtype():
        dtype = StringDtype(na_value=np.nan)

        obj_columns = list(values)
        block_values = [
            new_block(
                dtype.construct_array_type()._from_sequence(data, dtype=dtype),
                BlockPlacement(slice(i, i + 1)),
                ndim=2,
            )
            for i, data in enumerate(obj_columns)
        ]

    else:
        bp = BlockPlacement(slice(len(columns)))
        nb = new_block_2d(values, placement=bp, refs=refs)
        block_values = [nb]

    if len(columns) == 0:
        # TODO: check len(values) == 0?
        block_values = []

    if dtype_map is not None:
        block_values = _cast_from_values(
            block_values, values, _resolve_dtypes(dtype_map, columns), refs
        )

    return create_block_manager_from_blocks(
        block_values, [columns, index], verify_integrity=False
    )


def _cast_from_values(
    blocks: list[Block],
    values: ArrayLike,
    col_dtypes: list[DtypeObj | None],
    refs: BlockValuesRefs | None,
) -> list[Block]:
    """
    Cast each column with a dtype in ``col_dtypes`` from ``values`` (one row per
    column), as ``dtype=col_dtype`` would, rather than from the inferred block.

    ``values`` is already a copy if the caller passed ``copy=True``.
    """
    new_blocks: list[Block] = []
    for blk in blocks:
        for col_dtype, sub in _split_by_dtype(blk, col_dtypes):
            if col_dtype is None or values.dtype == col_dtype == sub.dtype:
                new_blocks.append(sub)
            elif is_1d_only_ea_dtype(col_dtype):
                for loc in sub.mgr_locs:
                    arr = sanitize_array(values[loc], None, dtype=col_dtype, copy=False)
                    new_blocks.append(
                        new_block(
                            arr,
                            BlockPlacement(slice(loc, loc + 1)),
                            ndim=2,
                            refs=refs if _may_share_memory(arr, values) else None,
                        )
                    )
            else:
                arr = sanitize_array(
                    values[sub.mgr_locs.indexer],
                    None,
                    dtype=col_dtype,
                    copy=False,
                    allow_2d=True,
                )
                new_blocks.append(
                    new_block_2d(
                        arr,
                        sub.mgr_locs,
                        refs=refs if _may_share_memory(arr, values) else None,
                    )
                )
    return new_blocks


def _may_share_memory(arr: ArrayLike, values: ArrayLike) -> bool:
    """
    Could ``arr`` view ``values``? True when this cannot be determined.
    """
    # not astype_is_view: sanitize_array views int64 as datetime64, astype copies
    left, right = map(_backing_ndarray, (arr, values))
    if not isinstance(left, np.ndarray) or not isinstance(right, np.ndarray):
        return True
    return np.may_share_memory(left, right)


def _backing_ndarray(obj: ArrayLike) -> ArrayLike:
    if isinstance(obj, NDArrayBackedExtensionArray):
        return obj._ndarray
    elif isinstance(obj, BaseMaskedArray):
        return obj._data
    return obj


def astype_columns(
    mgr: BlockManager, dtype: Mapping[Hashable, DtypeObj | None]
) -> BlockManager:
    """
    Cast each column of ``mgr`` to its dtype in ``dtype``, as ``mgr.astype`` would.
    """
    col_dtypes = _resolve_dtypes(dtype, mgr.items)
    new_blocks: list[Block] = []
    for blk in mgr.blocks:
        for col_dtype, sub in _split_by_dtype(blk, col_dtypes):
            if col_dtype is None or sub.dtype == col_dtype:
                new_blocks.append(sub)
            elif is_1d_only_ea_dtype(col_dtype) and sub.values.ndim == 2:
                new_blocks.extend(
                    col_blk.astype(col_dtype, squeeze=True) for col_blk in sub._split()
                )
            else:
                new_blocks.append(sub.astype(col_dtype))
    return type(mgr)(tuple(new_blocks), mgr.axes, verify_integrity=False)


def _split_by_dtype(
    blk: Block, col_dtypes: list[DtypeObj | None]
) -> Iterator[tuple[DtypeObj | None, Block]]:
    """
    Split ``blk`` into one block per distinct ``col_dtypes`` entry of its columns.

    Used instead of a per-column ``iset``, which is quadratic in wide frames.
    """
    blk_locs_by_dtype: defaultdict[DtypeObj | None, list[int]] = defaultdict(list)
    for blk_loc, mgr_loc in enumerate(blk.mgr_locs):
        blk_locs_by_dtype[col_dtypes[mgr_loc]].append(blk_loc)
    if len(blk_locs_by_dtype) == 1:
        yield next(iter(blk_locs_by_dtype)), blk
        return
    for col_dtype, blk_locs in blk_locs_by_dtype.items():
        locs = np.array(blk_locs, dtype=np.intp)
        new_mgr_locs = BlockPlacement(blk.mgr_locs.as_array[locs])
        indexer = lib.maybe_indices_to_slice(locs, len(blk.mgr_locs))
        if isinstance(indexer, slice):
            # a view, keeping the block's refs
            yield col_dtype, blk.getitem_block_columns(indexer, new_mgr_locs)
        else:
            yield col_dtype, blk.take_nd(locs, axis=0, new_mgr_locs=new_mgr_locs)


def scalar_to_mgr(
    value,
    index: Index,
    columns: Index,
    dtype: Mapping[Hashable, DtypeObj | None],
    copy: bool,
) -> Manager:
    """
    Broadcast a scalar to each column, as DataFrame(value, dtype=col_dtype) would.
    """
    arrays: list[ArrayLike] = []
    for col_dtype in _resolve_dtypes(dtype, columns):
        if col_dtype is None:
            col_dtype, _ = infer_dtype_from_scalar(value)
        if isinstance(col_dtype, ExtensionDtype):
            arr = construct_1d_arraylike_from_scalar(value, len(index), col_dtype)
        else:
            arr = construct_2d_arraylike_from_scalar(
                value, len(index), 1, col_dtype, copy
            )[:, 0]
        arrays.append(arr)
    return arrays_to_mgr(arrays, columns, index, verify_integrity=False)


def _resolve_dtypes(
    dtype: DtypeObj | Mapping[Hashable, DtypeObj | None] | None, columns: Index
) -> list[DtypeObj | None]:
    """
    Get each column's dtype, looking it up by label when ``dtype`` is a mapping.
    """
    if not isinstance(dtype, abc.Mapping):
        return [dtype] * len(columns)
    default = None
    if isinstance(dtype, defaultdict) and dtype.default_factory is not None:
        default = dtype.default_factory()
    return [dtype.get(col, default) for col in columns]


def _check_values_indices_shape_match(
    values: np.ndarray, index: Index, columns: Index
) -> None:
    """
    Check that the shape implied by our axes matches the actual shape of the
    data.
    """
    if values.shape[1] != len(columns) or values.shape[0] != len(index):
        # Could let this raise in Block constructor, but we get a more
        #  helpful exception message this way.
        if values.shape[0] == 0 < len(index):
            raise ValueError("Empty data passed with indices specified.")

        passed = values.shape
        implied = (len(index), len(columns))
        raise ValueError(f"Shape of passed values is {passed}, indices imply {implied}")


def dict_to_mgr(
    data: Mapping[Hashable, Any],
    index,
    columns,
    *,
    dtype: DtypeObj | Mapping[Hashable, DtypeObj | None] | None = None,
    copy: bool = True,
) -> Manager:
    """
    Segregate Series based on type and coerce into matrices.
    Needs to handle a lot of exceptional cases.

    Used in DataFrame.__init__
    """
    arrays: Sequence[Any]
    has_empty_list = False

    if columns is not None:
        columns = ensure_index(columns)
        col_dtypes = _resolve_dtypes(dtype, columns)
        arrays = [
            # e.g. test_dataframe_from_dict_of_series
            np.nan
            if col_dtype is None or isinstance(col_dtype, np.dtype)
            else col_dtype.na_value
            for col_dtype in col_dtypes
        ]
        midxs = set()
        data_keys = ensure_index(data.keys())  # type: ignore[arg-type]
        data_values = list(data.values())

        for i, column in enumerate(columns):
            try:
                idx = data_keys.get_loc(column)
            except KeyError:
                midxs.add(i)
                continue
            array = data_values[idx]
            arrays[i] = array
            if type(array) is list and not array:
                has_empty_list = True
            if is_scalar(array) and isna(array):
                midxs.add(i)

        if index is None:
            # GH10856
            # raise ValueError if only scalars in dict
            if midxs:
                index = _extract_index(
                    [array for i, array in enumerate(arrays) if i not in midxs]
                )
            else:
                index = _extract_index(arrays)
        else:
            index = ensure_index(index)

        for i in midxs:
            col_dtype = col_dtypes[i]
            # no obvious "empty" int column
            if not is_integer_dtype(col_dtype):
                # GH#1783
                arr = construct_1d_arraylike_from_scalar(
                    arrays[i],
                    len(index),
                    col_dtype if col_dtype is not None else np.dtype("object"),
                )
                arrays[i] = arr

    else:
        keys = maybe_sequence_to_range(list(data.keys()))
        columns = Index(keys) if keys else default_index(0)
        arrays = []
        for k in keys:
            val = data[k]
            if type(val) is list and not val:
                has_empty_list = True
            arrays.append(com.maybe_iterable_to_list(val))

    if copy:
        # We only need to copy arrays that will not get consolidated, i.e.
        #  only EA arrays and arrays an EA would view
        arr_dtypes = _resolve_dtypes(dtype, columns)
        arrays = [
            (
                x.copy()
                if isinstance(x, ExtensionArray) or _views_as_ea(x, arr_dtype)
                else (
                    x.copy(deep=True)
                    if (
                        isinstance(x, Index)
                        or (
                            isinstance(x, ABCSeries)
                            and isinstance(x.dtype, ExtensionDtype)
                        )
                    )
                    else x
                )
            )
            for x, arr_dtype in zip(arrays, arr_dtypes, strict=True)
        ]

    mgr = arrays_to_mgr(arrays, columns, index, dtype=dtype, consolidate=copy)
    # A later iterable may populate an earlier empty list before arrays_to_mgr runs.
    if dtype is None and has_empty_list and len(mgr.axes[1]) == 0:
        warnings.warn(
            "Dtype inference when constructing a DataFrame from a dict "
            "containing empty lists without specifying a dtype is "
            "deprecated and will change from float64 to object in a "
            "future version. Pass dtype='float64' to apply float64 to the "
            "whole DataFrame, or pass a typed array such as "
            "{'a': np.array([], dtype='float64')} to preserve the dtypes "
            "of other columns.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
    return mgr


def nested_data_to_arrays(
    data: Sequence[Any],
    columns: Index | None,
    index: Index | None,
    dtype: DtypeObj | Mapping[Hashable, DtypeObj | None] | None,
) -> tuple[list[ArrayLike], Index, Index]:
    """
    Convert a single sequence of arrays to multiple arrays.
    """
    # By the time we get here we have already checked treat_as_nested(data)

    if is_named_tuple(data[0]) and columns is None:
        columns = ensure_index(data[0]._fields)

    arrays, columns = to_arrays(data, columns, dtype=dtype)
    columns = ensure_index(columns)

    if index is None:
        if isinstance(data[0], ABCSeries):
            index = _get_names_from_index(data)
        else:
            index = default_index(len(data))

    return arrays, columns, index


def treat_as_nested(data) -> bool:
    """
    Check if we should use nested_data_to_arrays.
    """
    return (
        len(data) > 0
        and is_list_like(data[0])
        and getattr(data[0], "ndim", 1) == 1
        and not (isinstance(data, ExtensionArray) and data.ndim == 2)
    )


# ---------------------------------------------------------------------


def _prep_ndarraylike(
    values, copy: bool = True, dtype: DtypeObj | None = None
) -> np.ndarray:
    # values is specifically _not_ ndarray, EA, Index, or Series
    # We only get here with `not treat_as_nested(values)`

    if len(values) == 0:
        # TODO: check for length-zero range, in which case return int64 dtype?
        # TODO: reuse anything in try_cast?
        return np.empty((0, 0), dtype=object)
    elif isinstance(values, range):
        arr = range_to_ndarray(values)
        return arr[..., np.newaxis]

    def convert(v):
        if not is_list_like(v) or isinstance(v, ABCDataFrame):
            return v

        v = extract_array(v, extract_numpy=True)
        if isinstance(v, (list, tuple, range)):
            v = construct_1d_object_array_from_listlike(v)
        if (
            isinstance(v, np.ndarray)
            and v.dtype == object
            # GH#59380: when the caller explicitly asked for object dtype,
            # skip maybe_convert_objects so e.g. IntEnum members (or the
            # original Python scalars in a mixed list) are not cast.
            and dtype != np.dtype("object")
        ):
            v = lib.maybe_convert_objects(v)
        # We don't do maybe_infer_objects here bc we will end up doing
        #  it column-by-column in ndarray_to_mgr
        return v

    # we could have a 1-dim or 2-dim list here
    # this is equiv of np.asarray, but does object conversion
    # and platform dtype preservation
    # does not convert e.g. [1, "a", True] to ["1", "a", "True"] like
    #  np.asarray would
    if is_list_like(values[0]):
        values = np.array([convert(v) for v in values])
    elif isinstance(values[0], np.ndarray) and values[0].ndim == 0:
        # GH#21861 see test_constructor_list_of_lists
        values = np.array([convert(v) for v in values])
    else:
        values = convert(values)

    return _ensure_2d(values)


def _ensure_2d(values: np.ndarray) -> np.ndarray:
    """
    Reshape 1D values, raise on anything else other than 2D.
    """
    if values.ndim == 1:
        values = values.reshape((values.shape[0], 1))
    elif values.ndim != 2:
        raise ValueError(f"Must pass 2-d input. shape={values.shape}")
    return values


def _homogenize(
    data, index: Index, dtypes: list[DtypeObj | None], copy: bool
) -> tuple[list[ArrayLike], list[Any]]:
    oindex = None
    homogenized = []
    # if the original array-like in `data` is a Series, keep track of this Series' refs
    refs: list[Any] = []

    for val, val_dtype in zip(data, dtypes, strict=True):
        if isinstance(val, (ABCSeries, Index)):
            if val_dtype is not None:
                val = val.astype(val_dtype)
            if isinstance(val, ABCSeries) and val.index._id is not index._id:
                # Forces alignment. No need to copy data since we
                # are putting it into an ndarray later
                val = val.reindex(index)
            refs.append(val._references)
            val = val._values
        else:
            if is_dict_or_frozendict(val):
                # GH#41785 this _should_ be equivalent to (but faster than)
                #  val = Series(val, index=index)._values
                if oindex is None:
                    oindex = index.astype("O")

                if isinstance(index, (DatetimeIndex, TimedeltaIndex)):
                    # see test_constructor_dict_datetime64_index
                    val = dict_compat(val)
                else:
                    # see test_constructor_subclass_dict
                    val = dict(val)

                if not isinstance(index, MultiIndex) and index.hasnans:
                    # GH#63889 Check if dict has missing value keys that need special
                    # handling (i.e. None/np.nan/pd.NA might no longer be matched
                    # when using fast_multiget with processed object index values)
                    from pandas import Series

                    val = Series(val).reindex(index)._values
                else:
                    # Fast path: use lib.fast_multiget for dicts without missing keys
                    val = lib.fast_multiget(val, oindex._values, default=np.nan)  # type: ignore[arg-type]

            arr = sanitize_array(val, index, dtype=val_dtype, copy=False)
            if (
                copy
                and val_dtype is None
                and isinstance(val, np.ndarray)
                and isinstance(arr, NDArrayBackedExtensionArray)
                and np.may_share_memory(arr._ndarray, val)
            ):
                # consolidating copies the input if it stays a numpy array, but
                #  inference can wrap it, e.g. object strings as python-storage str
                arr = arr.copy()
            val = arr
            com.require_length_match(val, index)
            refs.append(None)

        homogenized.append(val)

    return homogenized, refs


def _extract_index(data) -> Index:
    """
    Try to infer an Index from the passed data, raise ValueError on failure.
    """
    index: Index
    if len(data) == 0:
        return default_index(0)

    raw_lengths = set()
    indexes: list[list[Hashable] | Index] = []

    have_raw_arrays = False
    have_series = False
    have_dicts = False

    for val in data:
        if isinstance(val, ABCSeries):
            have_series = True
            indexes.append(val.index)
        elif is_dict_or_frozendict(val):
            have_dicts = True
            indexes.append(list(val.keys()))
        elif is_list_like(val) and getattr(val, "ndim", 1) == 1:
            have_raw_arrays = True
            raw_lengths.add(len(val))
        elif isinstance(val, np.ndarray) and val.ndim > 1:
            raise ValueError("Per-column arrays must each be 1-dimensional")

    if not indexes and not raw_lengths:
        raise ValueError("If using all scalar values, you must pass an index")

    if have_series:
        index, _ = union_indexes(indexes)
    elif have_dicts:
        index, _ = union_indexes(indexes, sort=False)

    if have_raw_arrays:
        if len(raw_lengths) > 1:
            raise ValueError("All arrays must be of the same length")

        if have_dicts:
            raise ValueError(
                "Mixing dicts with non-Series may lead to ambiguous ordering."
            )
        raw_length = raw_lengths.pop()
        if have_series:
            if raw_length != len(index):
                msg = (
                    f"array length {raw_length} does not match index "
                    f"length {len(index)}"
                )
                raise ValueError(msg)
        else:
            index = default_index(raw_length)

    return ensure_index(index)


def reorder_arrays(
    arrays: list[ArrayLike], arr_columns: Index, columns: Index | None, length: int
) -> tuple[list[ArrayLike], Index]:
    """
    Preemptively (cheaply) reindex arrays with new columns.
    """
    # reorder according to the columns
    if columns is not None:
        if not columns.equals(arr_columns):
            # if they are equal, there is nothing to do
            new_arrays: list[ArrayLike] = []
            indexer = arr_columns.get_indexer(columns)
            for i, k in enumerate(indexer):
                if k == -1:
                    # by convention default is all-NaN object dtype
                    arr = np.empty(length, dtype=object)
                    arr.fill(np.nan)
                else:
                    arr = arrays[k]
                new_arrays.append(arr)

            arrays = new_arrays
            arr_columns = columns

    return arrays, arr_columns


def _get_names_from_index(data) -> Index:
    has_some_name = any(getattr(s, "name", None) is not None for s in data)
    if not has_some_name:
        return default_index(len(data))

    index: list[Hashable] = list(range(len(data)))
    count = 0
    for i, s in enumerate(data):
        n = getattr(s, "name", None)
        if n is not None:
            index[i] = n
        else:
            index[i] = f"Unnamed {count}"
            count += 1

    return Index(index)


def _get_axes(
    N: int, K: int, index: Index | None, columns: Index | None
) -> tuple[Index, Index]:
    # helper to create the axes as indexes
    # return axes or defaults

    if index is None:
        index = default_index(N)
    else:
        index = ensure_index(index)

    if columns is None:
        columns = default_index(K)
    else:
        columns = ensure_index(columns)
    return index, columns


def dataclasses_to_dicts(data):
    """
    Converts a list of dataclass instances to a list of dictionaries.

    Parameters
    ----------
    data : List[Type[dataclass]]

    Returns
    --------
    list_dict : List[dict]

    Examples
    --------
    >>> from dataclasses import dataclass
    >>> @dataclass
    ... class Point:
    ...     x: int
    ...     y: int

    >>> dataclasses_to_dicts([Point(1, 2), Point(2, 3)])
    [{'x': 1, 'y': 2}, {'x': 2, 'y': 3}]

    """
    from dataclasses import asdict

    return list(map(asdict, data))


# ---------------------------------------------------------------------
# Conversion of Inputs to Arrays


def to_arrays(
    data,
    columns: Index | None,
    dtype: DtypeObj | Mapping[Hashable, DtypeObj | None] | None = None,
) -> tuple[list[ArrayLike], Index]:
    """
    Return list of arrays, columns.

    Returns
    -------
    list[ArrayLike]
        These will become columns in a DataFrame.
    Index
        This will become frame.columns.

    Notes
    -----
    Ensures that len(result_arrays) == len(result_index).
    """

    if not len(data):
        if isinstance(data, np.ndarray):
            if data.dtype.names is not None:
                # i.e. numpy structured array
                columns = ensure_index(data.dtype.names)
                arrays = [data[name] for name in columns]

                if len(data) == 0:
                    # GH#42456 the indexing above results in list of 2D ndarrays
                    # TODO: is that an issue with numpy?
                    for i, arr in enumerate(arrays):
                        if arr.ndim == 2:
                            arrays[i] = arr[:, 0]

                return arrays, columns
            elif data.ndim == 2:
                # GH#22025 - empty 2D ndarray
                arrays = [data[:, idx] for idx in range(data.shape[1])]
                if columns is None:
                    columns = default_index(data.shape[1])
                return arrays, columns
        return [], ensure_index([])

    elif isinstance(data, np.ndarray) and data.dtype.names is not None:
        # e.g. recarray
        if columns is None:
            columns = Index(data.dtype.names)
        arrays = [data[k] for k in columns]
        return arrays, columns

    elif isinstance(data, np.ndarray) and data.ndim == 2:
        # Plain 2D ndarray: slice columns directly instead of falling through
        # to the "last ditch" path that converts each row to a tuple.
        arrays = [data[:, idx] for idx in range(data.shape[1])]
        if columns is None:
            columns = default_index(data.shape[1])
        return arrays, columns

    if isinstance(data[0], (list, tuple)):
        arr = _list_to_arrays(data)
    elif isinstance(data[0], abc.Mapping):
        arr, columns = _list_of_dict_to_arrays(data, columns)
    elif isinstance(data[0], ABCSeries):
        return _list_of_series_to_arrays(data, columns, dtype)
    else:
        # a str first row is split without warning, e.g. from_records(["ab", "cd"])
        has_str_rows = not is_scalar(data[0]) and _warn_if_str_rows(
            set(map(type, data))
        )
        if is_list_like(data[0]):
            _validate_scalar_rows(data)

        # last ditch effort
        # GH#23985, GH#49593: if all rows are arrays with a uniform
        # dtype, construct columns directly to preserve that dtype
        # (e.g. timedelta64, pyarrow, Int64, Categorical). Only take this
        # path for non-ragged rows; ragged rows fall through to the
        # object/pad path below so they are padded to max width with NaN.
        row_dtypes = {row.dtype for row in data if hasattr(row, "dtype")}
        if (
            len(row_dtypes) == 1
            and all(hasattr(row, "dtype") for row in data)
            and len({len(row) for row in data}) == 1
        ):
            common_dtype = row_dtypes.pop()
            ncols = len(data[0])
            constructor: Callable[..., ArrayLike]
            if isinstance(common_dtype, np.dtype) and common_dtype.kind == "V":
                # GH#49388 avoid pd.array's void-dtype warning; for structured
                #  rows sanitize_array warns instead
                constructor = np.array
            else:
                constructor = pd_array
            arrays = [
                constructor([row[col_idx] for row in data], dtype=common_dtype)
                for col_idx in range(ncols)
            ]
            columns = _validate_or_indexify_columns(arrays, columns)
            return arrays, columns

        data = [tuple(x) for x in data]
        arr = _list_to_arrays(data, check_ragged=not has_str_rows)

    content, columns = _finalize_columns_and_data(arr, columns, dtype)
    return content, columns


def _list_to_arrays(
    data: list[tuple[Any, ...] | list[Any]], check_ragged: bool = True
) -> np.ndarray:
    # Returned np.ndarray has ndim = 2
    # Note: we already check len(data) > 0 before getting hre

    # GH#65751 shorter sequences get padded with NaN out to the longest one,
    #  which is deprecated.  A null scalar counts as length 1, mirroring the
    #  handling in lib.to_object_array_tuples.
    row_types = set(map(type, data))
    if all(issubclass(typ, (list, tuple)) for typ in row_types):
        lengths = set(map(len, data))
    else:
        if _warn_if_str_rows(row_types):
            check_ragged = False
        null_rows = _validate_scalar_rows(data)
        lengths = {
            1 if is_null else len(row)
            for row, is_null in zip(data, null_rows, strict=True)
        }
    if check_ragged and len(lengths) > 1:
        warnings.warn(
            "Constructing a DataFrame from a list of sequences with mismatched "
            "lengths is deprecated and will raise in a future version. The "
            "shorter sequences are currently padded with NaN; make all "
            "sequences the same length before constructing instead.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )

    if isinstance(data[0], tuple):
        content = lib.to_object_array_tuples(data)
    else:
        # list of lists
        content = lib.to_object_array(data)
    return content


def _validate_scalar_rows(data: list[Any]) -> list[bool]:
    # GH#29213 a non-iterable row would otherwise fail later with an opaque error;
    #  a null row after a tuple row is padded by lib.to_object_array_tuples.
    #  Returns whether each row is such a null row.
    allow_null = isinstance(data[0], tuple)
    null_rows = []
    for i, row in enumerate(data):
        is_null = allow_null and is_scalar(row) and isna(row)
        null_rows.append(is_null)
        if is_null:
            continue
        try:
            iter(row)
        except TypeError as err:
            raise TypeError(
                "When the first row is list-like, every row must be list-like, "
                f"but the row at position {i} has type {type(row).__name__}. To "
                "store list-likes as values of a single column, construct a "
                "Series and call to_frame() instead."
            ) from err
    return null_rows


def _warn_if_str_rows(row_types: set[type]) -> bool:
    # GH#50461 called when the first row is list-like. Returns whether a str or
    #  bytes row was found, in which case the caller skips the mismatched-lengths
    #  warning since this deprecation already covers the call.
    if not any(issubclass(typ, (str, bytes)) for typ in row_types):
        return False
    warnings.warn(
        "Constructing a DataFrame with a str or bytes row after a list-like row "
        "is deprecated and will raise in a future version. Such rows are "
        "currently split into their elements; pass list(row) to split explicitly.",
        Pandas4Warning,
        stacklevel=find_stack_level(),
    )
    return True


def _list_of_series_to_arrays(
    data: list[Any],
    columns: Index | None,
    dtype: DtypeObj | Mapping[Hashable, DtypeObj | None] | None,
) -> tuple[list[ArrayLike], Index]:
    if columns is None:
        # We know pass_data is non-empty because data[0] is a Series
        pass_data = [x for x in data if isinstance(x, (ABCSeries, ABCDataFrame))]
        columns, _ = get_objs_combined_axis(pass_data, sort=False)

    indexer_cache: dict[int, np.ndarray] = {}

    values_list = []
    indexers = []
    for s in data:
        index = getattr(s, "index", None)
        if index is None:
            index = default_index(len(s))

        if id(index) in indexer_cache:
            indexer = indexer_cache[id(index)]
        else:
            indexer = indexer_cache[id(index)] = index.get_indexer(columns)

        values_list.append(extract_array(s, extract_numpy=True))
        indexers.append(indexer)

    common_dtype = find_common_type([values.dtype for values in values_list])
    if (dtype is None or isinstance(dtype, abc.Mapping)) and isinstance(
        common_dtype, ExtensionDtype
    ):
        # GH#56231 keep an EA common dtype, which np.vstack would lose.
        #  Cast before the take so missing keys don't upcast int rows to float.
        #  With a dtype, keep the constructor's casting (EA.astype can be lossy)
        aligned_values = [
            algorithms.take_nd(astype_array(values, common_dtype), indexer)
            for values, indexer in zip(values_list, indexers, strict=True)
        ]
        flat = concat_compat(aligned_values)
        nrows, ncols = len(aligned_values), len(columns)
        # one take rather than one per column, which is slow for wide input
        indexer = np.arange(nrows * ncols).reshape(nrows, ncols).T.ravel()
        taken = flat.take(indexer)
        arrays: list[ArrayLike] = [
            taken[i * nrows : (i + 1) * nrows] for i in range(ncols)
        ]
        if isinstance(dtype, abc.Mapping):
            # GH#71142 convert the listed columns from their numpy values, not
            #  with EA.astype
            for i, col_dtype in enumerate(_resolve_dtypes(dtype, columns)):
                if col_dtype is not None:
                    arrays[i] = np.asarray(arrays[i])
        return arrays, columns

    content = np.vstack(
        [
            algorithms.take_nd(values, indexer)
            for values, indexer in zip(values_list, indexers, strict=True)
        ]
    )
    return _finalize_columns_and_data(content, columns, dtype)


def _list_of_dict_to_arrays(
    data: list[Mapping[Hashable, Any]],
    columns: Index | None,
) -> tuple[np.ndarray, Index]:
    """
    Convert list of dicts to numpy arrays

    if `columns` is not passed, column names are inferred from the records
    - for OrderedDict and dicts, the column names match
      the key insertion-order from the first record to the last.
    - For other kinds of dict-likes, the keys are lexically sorted.

    Parameters
    ----------
    data : iterable
        collection of records (OrderedDict, dict)
    columns: iterables or None

    Returns
    -------
    content : np.ndarray[object, ndim=2]
    columns : Index
    """
    # assure that they are of the base dict class and not of derived
    # classes
    data = [d if type(d) is dict else dict(d) for d in data]

    if columns is None:
        gen = (list(x.keys()) for x in data)
        sort = not any(isinstance(d, dict) for d in data)
        pre_cols = lib.fast_unique_multiple_list_gen(gen, sort=sort)
        # GH#18484 the deprecation covers passed columns, not record keys
        columns = ensure_index(pre_cols, tupleize_list=False)

        # use pre_cols to preserve exact values that were present as dict keys
        # (e.g. otherwise missing values might be coerced to the canonical repr)
        content = lib.dicts_to_array(data, pre_cols)
    else:
        content = lib.dicts_to_array(data, list(columns))

    return content, columns


def _finalize_columns_and_data(
    content: np.ndarray,  # ndim == 2
    columns: Index | None,
    dtype: DtypeObj | Mapping[Hashable, DtypeObj | None] | None,
) -> tuple[list[ArrayLike], Index]:
    """
    Ensure we have valid columns, cast object dtypes if possible.
    """
    contents = list(content.T)

    try:
        columns = _validate_or_indexify_columns(contents, columns)
    except AssertionError as err:
        # GH#26429 do not raise user-facing AssertionError
        raise ValueError(err) from err

    if contents and contents[0].dtype == np.object_:
        contents = convert_object_array(contents, dtype=_resolve_dtypes(dtype, columns))

    return contents, columns


def _validate_or_indexify_columns(
    content: list[np.ndarray], columns: Index | None
) -> Index:
    """
    If columns is None, make numbers as column names; Otherwise, validate that
    columns have valid length.

    Parameters
    ----------
    content : list of np.ndarrays
    columns : Index or None

    Returns
    -------
    Index
        If columns is None, assign positional column index value as columns.

    Raises
    ------
    AssertionError
        When the number of columns does not match the number of arrays in
        content.
    """
    if columns is None:
        columns = default_index(len(content))
    elif len(columns) != len(content):  # pragma: no cover
        # caller's responsibility to check for this...
        raise AssertionError(
            f"{len(columns)} columns passed, passed data had {len(content)} columns"
        )
    return columns


def convert_object_array(
    content: list[npt.NDArray[np.object_]],
    dtype: DtypeObj | list[DtypeObj | None] | None,
    dtype_backend: DtypeBackend | lib.NoDefault = lib.no_default,
    coerce_float: bool = False,
) -> list[ArrayLike]:
    """
    Internal function to convert object array.

    Parameters
    ----------
    content: List[np.ndarray]
    dtype: np.dtype or ExtensionDtype, or a list with one per array in content
    dtype_backend: Controls if nullable/pyarrow dtypes are returned.
    coerce_float: Cast floats that are integers to int.

    Returns
    -------
    List[ArrayLike]
    """
    # provide soft conversion of object dtypes

    def convert(arr, dtype):
        if dtype != np.dtype("O"):
            # e.g. if dtype is UInt32 then we want to cast Nones to NA instead of
            #  NaN in maybe_convert_objects.
            to_nullable = dtype_backend is not lib.no_default or isinstance(
                dtype, BaseMaskedDtype
            )
            arr = lib.maybe_convert_objects(
                arr,
                try_float=coerce_float,
                convert_to_nullable_dtype=to_nullable,
            )
            # Notes on cases that get here 2023-02-15
            # 1) we DO get here when arr is all Timestamps and dtype=None
            # 2) disabling this doesn't break the world, so this must be
            #    getting caught at a higher level
            # 3) passing convert_non_numeric to maybe_convert_objects get this right
            # 4) convert_non_numeric?

            if dtype is None:
                if arr.dtype == np.dtype("O"):
                    # i.e. maybe_convert_objects didn't convert
                    convert_to_nullable_dtype = dtype_backend is not lib.no_default
                    arr = lib.maybe_convert_objects(
                        arr,
                        # Here we do not convert numeric dtypes, as if we wanted that,
                        #  numpy would have done it for us.
                        convert_numeric=False,
                        convert_non_numeric=True,
                        convert_to_nullable_dtype=convert_to_nullable_dtype,
                        dtype_if_all_nat=np.dtype("M8[s]"),
                    )
                    if convert_to_nullable_dtype and arr.dtype == np.dtype("O"):
                        new_dtype = StringDtype()
                        arr_cls = new_dtype.construct_array_type()
                        arr = arr_cls._from_sequence(arr, dtype=new_dtype)
                elif dtype_backend is not lib.no_default and isinstance(
                    arr, np.ndarray
                ):
                    if arr.dtype.kind in "iufb":
                        arr = pd_array(arr, copy=False)

            elif isinstance(dtype, ExtensionDtype):
                # TODO: test(s) that get here
                # TODO: try to de-duplicate this convert function with
                #  core.construction functions
                cls = dtype.construct_array_type()
                arr = cls._from_sequence(arr, dtype=dtype, copy=False)
            elif dtype.kind in "mM":
                # This restriction is harmless bc these are the only cases
                #  where maybe_cast_to_datetime is not a no-op.
                # Here we know:
                #  1) dtype.kind in "mM" and
                #  2) arr is either object or numeric dtype
                arr = maybe_cast_to_datetime(arr, dtype)

        return arr

    dtypes = dtype if isinstance(dtype, list) else [dtype] * len(content)
    arrays = [
        convert(arr, arr_dtype) for arr, arr_dtype in zip(content, dtypes, strict=True)
    ]

    return arrays
