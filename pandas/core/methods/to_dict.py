from __future__ import annotations

from typing import (
    TYPE_CHECKING,
    Any,
    Literal,
    overload,
)
import warnings

import numpy as np

from pandas._config import using_python_scalars

from pandas._libs import (
    lib,
    missing as libmissing,
)
from pandas.util._exceptions import find_stack_level

from pandas.core.dtypes.cast import maybe_box_native
from pandas.core.dtypes.dtypes import (
    BaseMaskedDtype,
    CategoricalDtype,
    ExtensionDtype,
)

from pandas.core import common as com

if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Generator,
        Hashable,
    )

    from pandas._typing import MutableMappingT

    from pandas import (
        DataFrame,
        Series,
    )


def na_to_none(value: Any) -> Any:
    """
    Convert ``NA`` to ``None`` and return any other value unchanged.

    Used by ``to_dict`` under ``future.python_scalars`` for an ExtensionArray
    whose dtype has kind ``"O"``. Such data can store arbitrary objects, e.g.
    NumPy scalars in a Categorical with object categories, which are returned
    as stored, while ``NA`` is the array's missing value indicator for e.g.
    ``StringDtype``.

    Parameters
    ----------
    value : object

    Returns
    -------
    object
    """
    return None if value is libmissing.NA else value


def create_data_for_split(
    df: DataFrame,
    are_all_object_dtype_cols: bool,
    object_dtype_indices: list[int],
    box: Callable[[Any], Any],
) -> Generator[list[Any]]:
    """
    Simple helper method to create data for to ``to_dict(orient="split")``
    to create the main output data
    """
    if are_all_object_dtype_cols:
        for tup in df.itertuples(index=False, name=None):
            yield list(map(box, tup))
    else:
        for tup in df.itertuples(index=False, name=None):
            data = list(tup)
            if object_dtype_indices:
                # If we have object_dtype_cols, apply maybe_box_naive after
                # for perf
                for i in object_dtype_indices:
                    data[i] = box(data[i])
            yield data


@overload
def to_dict(
    df: DataFrame,
    orient: Literal["dict", "list", "series", "split", "tight", "index"] = ...,
    *,
    into: type[MutableMappingT] | MutableMappingT,
    index: bool = ...,
) -> MutableMappingT: ...


@overload
def to_dict(
    df: DataFrame,
    orient: Literal["records"],
    *,
    into: type[MutableMappingT] | MutableMappingT,
    index: bool = ...,
) -> list[MutableMappingT]: ...


@overload
def to_dict(
    df: DataFrame,
    orient: Literal["dict", "list", "series", "split", "tight", "index"] = ...,
    *,
    into: type[dict[Hashable, Any]] = ...,
    index: bool = ...,
) -> dict[Hashable, Any]: ...


@overload
def to_dict(
    df: DataFrame,
    orient: Literal["records"],
    *,
    into: type[dict[Hashable, Any]] = ...,
    index: bool = ...,
) -> list[dict[Hashable, Any]]: ...


# error: Incompatible default for argument "into" (default has type "type[dict
# [Any, Any]]", argument has type "type[MutableMappingT] | MutableMappingT")
def to_dict(
    df: DataFrame,
    orient: Literal[
        "dict", "list", "series", "split", "tight", "records", "index"
    ] = "dict",
    *,
    into: type[MutableMappingT] | MutableMappingT = dict,  # type: ignore[assignment]
    index: bool = True,
) -> MutableMappingT | list[MutableMappingT]:
    """
    Convert the DataFrame to a dictionary.

    The type of the key-value pairs can be customized with the parameters
    (see below).

    Parameters
    ----------
    orient : str {'dict', 'list', 'series', 'split', 'tight', 'records', 'index'}
        Determines the type of the values of the dictionary.

        - 'dict' (default) : dict like {column -> {index -> value}}
        - 'list' : dict like {column -> [values]}
        - 'series' : dict like {column -> Series(values)}
        - 'split' : dict like
          {'index' -> [index], 'columns' -> [columns], 'data' -> [values]}
        - 'tight' : dict like
          {'index' -> [index], 'columns' -> [columns], 'data' -> [values],
          'index_names' -> [index.names], 'column_names' -> [column.names]}
        - 'records' : list like
          [{column -> value}, ... , {column -> value}]
        - 'index' : dict like {index -> {column -> value}}

    into : class, default dict
        The collections.abc.MutableMapping subclass used for all Mappings
        in the return value.  Can be the actual class or an empty
        instance of the mapping type you want.  If you want a
        collections.defaultdict, you must pass it initialized.

    index : bool, default True
        Whether to include the index item (and index_names item if `orient`
        is 'tight') in the returned dictionary. Can only be ``False``
        when `orient` is 'split' or 'tight'.

        .. versionadded:: 2.0.0

    Returns
    -------
    dict, list or collections.abc.Mapping
        Return a collections.abc.MutableMapping object representing the
        DataFrame. The resulting transformation depends on the `orient` parameter.
    """
    if orient != "tight" and not df.columns.is_unique:
        warnings.warn(
            "DataFrame columns are not unique, some columns will be omitted.",
            UserWarning,
            stacklevel=find_stack_level(),
        )
    # GH16122
    into_c = com.standardize_mapping(into)

    #  error: Incompatible types in assignment (expression has type "str",
    # variable has type "Literal['dict', 'list', 'series', 'split', 'tight',
    # 'records', 'index']")
    orient = orient.lower()  # type: ignore[assignment]

    if not index and orient not in ["split", "tight"]:
        raise ValueError(
            "'index=False' is only valid when 'orient' is 'split' or 'tight'"
        )

    if orient == "series":
        # GH46470 Return quickly if orient series to avoid creating dtype objects
        return into_c((k, v) for k, v in df.items())

    if orient == "dict":
        return into_c((k, v.to_dict(into=into)) for k, v in df.items())

    python_scalars = using_python_scalars()
    # Under future.python_scalars, values stored in object dtype are returned
    # unchanged, so those columns are not boxed.
    box_native_indices = [
        i
        for i, col_dtype in enumerate(df.dtypes.values)
        if (col_dtype == np.dtype(object) and not python_scalars)
        or isinstance(col_dtype, ExtensionDtype)
    ]

    are_all_object_dtype_cols = len(box_native_indices) == len(df.dtypes)

    # Under future.python_scalars, itertuples only gives NumPy scalars for
    # columns whose dtype has kind "O", where they are stored values.
    box = na_to_none if python_scalars else maybe_box_native

    if orient == "list":
        object_dtype_indices_as_set: set[int] = set(box_native_indices)
        box_na_values = (
            lib.no_default
            if not isinstance(col_dtype, BaseMaskedDtype)
            else libmissing.NA
            for col_dtype in df.dtypes.values
        )

        def column_values(i: int, box_na_value: Any, ser: Series) -> list[Any]:
            if python_scalars and ser.dtype == np.dtype(object):
                return ser._values.tolist()
            if python_scalars and ser.dtype.kind == "O":
                # to_numpy on a Categorical with e.g. integer categories gives
                # NumPy scalars, where iterating it gives Python scalars
                values = (
                    ser if isinstance(ser.dtype, CategoricalDtype) else ser.to_numpy()
                )
                return list(map(na_to_none, values))
            if i in object_dtype_indices_as_set:
                return list(map(maybe_box_native, ser.to_numpy(na_value=box_na_value)))
            return list(map(maybe_box_native, ser.to_numpy()))

        return into_c(
            (k, column_values(i, box_na_value, v))
            for i, (box_na_value, (k, v)) in enumerate(
                zip(box_na_values, df.items(), strict=True)
            )
        )

    elif orient == "split":
        data = list(
            create_data_for_split(
                df, are_all_object_dtype_cols, box_native_indices, box
            )
        )

        return into_c(
            ((("index", df.index.tolist()),) if index else ())
            + (
                ("columns", df.columns.tolist()),
                ("data", data),
            )
        )

    elif orient == "tight":
        if python_scalars:
            data = list(
                create_data_for_split(
                    df, are_all_object_dtype_cols, box_native_indices, box
                )
            )
        else:
            data = [
                list(map(maybe_box_native, t))
                for t in df.itertuples(index=False, name=None)
            ]
        return into_c(
            ((("index", df.index.tolist()),) if index else ())
            + (
                ("columns", df.columns.tolist()),
                ("data", data),
            )
            + ((("index_names", list(df.index.names)),) if index else ())
            + (("column_names", list(df.columns.names)),)
        )

    elif orient == "records":
        columns = df.columns.tolist()
        if are_all_object_dtype_cols:
            return [
                into_c(zip(columns, map(box, row), strict=True))
                for row in df.itertuples(index=False, name=None)
            ]
        else:
            data = [
                into_c(zip(columns, t, strict=True))
                for t in df.itertuples(index=False, name=None)
            ]
            if box_native_indices:
                object_dtype_indices_as_set = set(box_native_indices)
                object_dtype_cols = {
                    col
                    for i, col in enumerate(df.columns)
                    if i in object_dtype_indices_as_set
                }
                for row in data:
                    for col in object_dtype_cols:
                        row[col] = box(row[col])
            return data  # type: ignore[return-value]

    elif orient == "index":
        if not df.index.is_unique:
            raise ValueError("DataFrame index must be unique for orient='index'.")
        columns = df.columns.tolist()
        if are_all_object_dtype_cols:
            return into_c(
                (
                    t[0],
                    into_c(zip(df.columns, map(box, t[1:]), strict=True)),
                )
                for t in df.itertuples(name=None)
            )
        elif box_native_indices:
            object_dtype_indices_as_set = set(box_native_indices)
            return into_c(
                (
                    t[0],
                    into_c(
                        (
                            column,
                            box(v) if i in object_dtype_indices_as_set else v,
                        )
                        for i, (column, v) in enumerate(
                            zip(columns, t[1:], strict=True)
                        )
                    ),
                )
                for t in df.itertuples(name=None)
            )
        else:
            return into_c(
                (t[0], into_c(zip(columns, t[1:], strict=True)))
                for t in df.itertuples(name=None)
            )

    else:
        raise ValueError(f"orient '{orient}' not understood")
