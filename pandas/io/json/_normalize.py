# ---------------------------------------------------------------------
# JSON normalization routines
from __future__ import annotations

from collections import (
    abc,
    defaultdict,
)
import copy
from typing import (
    TYPE_CHECKING,
    Any,
    overload,
)

import numpy as np

from pandas._libs.writers import convert_json_to_lines
from pandas.util._decorators import set_module

from pandas.core.dtypes.common import is_scalar

import pandas as pd
from pandas import (
    DataFrame,
    Series,
)

if TYPE_CHECKING:
    from collections.abc import (
        Hashable,
        Iterable,
    )

    from pandas._typing import (
        Dtype,
        DtypeArg,
        IgnoreRaise,
        Scalar,
    )

    from pandas import Index


def convert_to_line_delimits(s: str) -> str:
    """
    Helper function that converts JSON lists to line delimited JSON.
    """
    # Determine we have a JSON list to turn to lines otherwise just return the
    # json object, only lists can
    if not s[0] == "[" and s[-1] == "]":
        return s
    s = s[1:-1]

    return convert_json_to_lines(s)


@overload
def nested_to_record(
    ds: dict[Any, Any],
    prefix: str = ...,
    sep: str = ...,
    level: int = ...,
    max_level: int | None = ...,
) -> dict[str, Any]: ...


@overload
def nested_to_record(
    ds: list[dict[Any, Any]],
    prefix: str = ...,
    sep: str = ...,
    level: int = ...,
    max_level: int | None = ...,
) -> list[dict[str, Any]]: ...


def nested_to_record(
    ds: dict[Any, Any] | list[dict[Any, Any]],
    prefix: str = "",
    sep: str = ".",
    level: int = 0,
    max_level: int | None = None,
) -> dict[str, Any] | list[dict[str, Any]]:
    """
    A simplified json_normalize

    Converts a nested dict into a flat dict ("record"), unlike json_normalize,
    it does not attempt to extract a subset of the data.

    Parameters
    ----------
    ds : dict or list of dicts
    prefix: the prefix, optional, default: ""
    sep : str, default '.'
        Nested records will generate names separated by sep,
        e.g., for sep='.', { 'foo' : { 'bar' : 0 } } -> foo.bar
    level: int, optional, default: 0
        The number of levels in the json string.

    max_level: int, optional, default: None
        The max depth to normalize.

    Returns
    -------
    d - dict or list of dicts, matching `ds`

    Examples
    --------
    >>> nested_to_record(
    ...     dict(flat1=1, dict1=dict(c=1, d=2), nested=dict(e=dict(c=1, d=2), d=2))
    ... )
    {\
'flat1': 1, \
'dict1.c': 1, \
'dict1.d': 2, \
'nested.e.c': 1, \
'nested.e.d': 2, \
'nested.d': 2\
}
    """
    singleton = False
    if isinstance(ds, dict):
        ds = [ds]
        singleton = True
    new_ds = []
    for d in ds:
        new_d = copy.deepcopy(d)
        # Pop every entry to rename before writing any new name, so a new name can
        # never overwrite or be looked up as a key that is still to be processed.
        renamed: list[tuple[str, Any, bool]] = []
        for k, v in list(new_d.items()):
            # flatten if type is dict and
            # current dict level  < maximum level provided and
            # only dicts gets recurse-flattened
            # only at level>1 do we rename the rest of the keys
            flatten = isinstance(v, dict) and (max_level is None or level < max_level)
            if level == 0 and not flatten:
                continue  # so we skip copying for top level, common case

            # each key gets renamed with prefix
            key = k if isinstance(k, str) else str(k)
            newkey = key if level == 0 else prefix + sep + key
            renamed.append((newkey, new_d.pop(k), flatten))
        for newkey, v, flatten in renamed:
            if flatten:
                new_d.update(nested_to_record(v, newkey, sep, level + 1, max_level))
            else:
                new_d[newkey] = v
        new_ds.append(new_d)

    if singleton:
        return new_ds[0]
    return new_ds


def _normalize_json(
    data: Any,
    key_string: str,
    normalized_dict: dict[str, Any],
    separator: str,
) -> dict[str, Any]:
    """
    Main recursive function
    Designed for the most basic use case of pd.json_normalize(data)
    intended as a performance improvement, see #15621

    Parameters
    ----------
    data : Any
        Type dependent on types contained within nested Json
    key_string : str
        New key (with separator(s) in) for data
    normalized_dict : dict
        The new normalized/flattened Json dict
    separator : str, default '.'
        Nested records will generate names separated by sep,
        e.g., for sep='.', { 'foo' : { 'bar' : 0 } } -> foo.bar
    """
    if isinstance(data, dict):
        for key, value in data.items():
            new_key = f"{key_string}{separator}{key}"

            if not key_string:
                new_key = new_key.removeprefix(separator)

            _normalize_json(
                data=value,
                key_string=new_key,
                normalized_dict=normalized_dict,
                separator=separator,
            )
    else:
        normalized_dict[key_string] = data
    return normalized_dict


def _normalize_json_ordered(data: dict[str, Any], separator: str) -> dict[str, Any]:
    """
    Order the top level keys and then recursively go to depth

    Parameters
    ----------
    data : dict or list of dicts
    separator : str, default '.'
        Nested records will generate names separated by sep,
        e.g., for sep='.', { 'foo' : { 'bar' : 0 } } -> foo.bar

    Returns
    -------
    dict or list of dicts, matching `normalized_json_object`
    """
    top_dict_ = {k: v for k, v in data.items() if not isinstance(v, dict)}
    nested_dict_ = _normalize_json(
        data={k: v for k, v in data.items() if isinstance(v, dict)},
        key_string="",
        normalized_dict={},
        separator=separator,
    )
    return {**top_dict_, **nested_dict_}


def _simple_json_normalize(
    ds: dict[Any, Any] | list[dict[Any, Any]],
    sep: str = ".",
) -> dict[str, Any] | list[dict[str, Any]] | Any:
    """
    An optimized basic json_normalize

    Converts a nested dict into a flat dict ("record"), unlike
    json_normalize and nested_to_record it doesn't do anything clever.
    But for the most basic use cases it enhances performance.
    E.g. pd.json_normalize(data)

    Parameters
    ----------
    ds : dict or list of dicts
    sep : str, default '.'
        Nested records will generate names separated by sep,
        e.g., for sep='.', { 'foo' : { 'bar' : 0 } } -> foo.bar

    Returns
    -------
    frame : DataFrame
    d - dict or list of dicts, matching `normalized_json_object`

    Examples
    --------
    >>> _simple_json_normalize(
    ...     {
    ...         "flat1": 1,
    ...         "dict1": {"c": 1, "d": 2},
    ...         "nested": {"e": {"c": 1, "d": 2}, "d": 2},
    ...     }
    ... )
    {\
'flat1': 1, \
'dict1.c': 1, \
'dict1.d': 2, \
'nested.e.c': 1, \
'nested.e.d': 2, \
'nested.d': 2\
}

    """
    normalized_json_object = {}
    # expect a dictionary, as most jsons are. However, lists are perfectly valid
    if isinstance(ds, dict):
        normalized_json_object = _normalize_json_ordered(data=ds, separator=sep)
    elif isinstance(ds, list):
        normalized_json_list = [_simple_json_normalize(row, sep=sep) for row in ds]
        return normalized_json_list
    return normalized_json_object


def _validate_meta(meta: str | list[str | list[str]] | None) -> None:
    """
    Validate that meta parameter contains only strings or lists of strings.
    Parameters
    ----------
    meta : str or list of str or list of list of str or None
        The meta parameter to validate.
    Raises
    ------
    TypeError
        If meta contains elements that are not strings or lists of strings.
    """
    if meta is None:
        return
    if isinstance(meta, str):
        return
    for item in meta:
        if isinstance(item, list):
            for subitem in item:
                if not isinstance(subitem, str):
                    raise TypeError(
                        "All elements in nested meta paths must be strings. "
                        f"Found {type(subitem).__name__}: {subitem!r}"
                    )
        elif not isinstance(item, str):
            raise TypeError(
                "All elements in 'meta' must be strings or lists of strings. "
                f"Found {type(item).__name__}: {item!r}"
            )


def _meta_level(meta_path: list[str], record_path: list[str]) -> int:
    """
    Level of the ``record_path`` walk whose objects hold ``meta_path[level:]``.

    This is where ``meta_path`` leaves ``record_path``, capped at the last level of
    the shorter path. An empty ``meta_path`` gets -1, so it is never read and the
    lookup in ``seen_meta`` raises ``KeyError``.
    """
    level = -1
    for meta_field, record_field in zip(meta_path, record_path, strict=False):
        level += 1
        # meta must be str (see _validate_meta), so match other keys by their str form
        if meta_field != str(record_field):
            break
    return level


def _records_to_frame(
    records: dict[str, Any] | list[Any],
    index: Index | None,
    dtype: DtypeArg | None,
    record_prefix: str | None,
) -> DataFrame:
    """
    Construct the record columns of ``json_normalize``'s result.

    Columns given a dtype are built from the raw values rather than cast
    after inference, which would round ints with missing values through
    float64 (GH#33414).
    """
    if dtype is None or isinstance(dtype, abc.Mapping):
        result = DataFrame(records, index=index)
    else:
        result = DataFrame(records, index=index, dtype=object)
    if record_prefix is not None:
        result = result.rename(columns=lambda x: f"{record_prefix}{x}")
    if dtype is None:
        return result

    raw = None if isinstance(dtype, abc.Mapping) else result
    for loc, col in enumerate(result.columns):
        col_dtype = _get_col_dtype(dtype, col)
        if col_dtype is None:
            continue
        if raw is None:
            raw = DataFrame(records, dtype=object)
        values = raw.iloc[:, loc]._values
        # a Series, so that setting it does not re-infer object as str
        col_values = Series(values, index=result.index, dtype=col_dtype, copy=False)
        result.isetitem(loc, col_values)
    return result


def _get_col_dtype(dtype: DtypeArg | None, col: Hashable) -> Dtype | None:
    if not isinstance(dtype, abc.Mapping):
        return dtype
    if col in dtype:
        return dtype[col]
    if isinstance(dtype, defaultdict) and dtype.default_factory is not None:
        # like read_csv; default_factory() rather than dtype[col], which inserts
        return dtype.default_factory()
    return None


@set_module("pandas")
def json_normalize(
    data: dict[Any, Any] | list[dict[Any, Any]] | Series,
    record_path: str | list[str] | None = None,
    meta: str | list[str | list[str]] | None = None,
    meta_prefix: str | None = None,
    record_prefix: str | None = None,
    errors: IgnoreRaise = "raise",
    sep: str = ".",
    max_level: int | None = None,
    dtype: DtypeArg | None = None,
) -> DataFrame:
    """
    Normalize semi-structured JSON data into a flat table.

    This method is designed to transform semi-structured JSON data, such as nested
    dictionaries or lists, into a flat table. This is particularly useful when
    handling JSON-like data structures that contain deeply nested fields.

    Parameters
    ----------
    data : dict, list of dicts, or Series of dicts
        Unserialized JSON objects.
    record_path : str or list of str, default None
        Path in each object to list of records. If not passed, data will be
        assumed to be an array of records.
    meta : list of paths (str or list of str), default None
        Fields to use as metadata for each record in resulting table. Each path
        starts at the top level of ``data`` and may leave ``record_path`` at any
        level.
    meta_prefix : str, default None
        If not None, prefix meta fields with this string.
    record_prefix : str, default None
        If not None, prefix record fields with this string.
    errors : {'raise', 'ignore'}, default 'raise'
        Configures error handling.

        * 'ignore' : will ignore KeyError if keys listed in meta are not
          always present.
        * 'raise' : will raise KeyError if keys listed in meta are not
          always present.
    sep : str, default '.'
        Nested records will generate names separated by sep.
        e.g., for sep='.', {'foo': {'bar': 0}} -> foo.bar.
    max_level : int, default None
        Max number of levels(depth of dict) to normalize.
        if None, normalizes all levels.
    dtype : dtype or dict of {Hashable: dtype}, default None
        Data type for the columns of the result, either for all columns or,
        as a dict, for the columns named by its keys (after any prefix is
        applied). Keys that do not match a column are ignored; the default
        of a ``defaultdict`` applies to the columns it does not list.

        .. versionadded:: 3.2.0

    Returns
    -------
    DataFrame
        The normalized data, represented as a pandas DataFrame.

    See Also
    --------
    DataFrame : Two-dimensional, size-mutable, potentially heterogeneous tabular data.
    Series : One-dimensional ndarray with axis labels (including time series).

    Examples
    --------
    >>> data = [
    ...     {"id": 1, "name": {"first": "Coleen", "last": "Volk"}},
    ...     {"name": {"given": "Mark", "family": "Regner"}},
    ...     {"id": 2, "name": "Faye Raker"},
    ... ]
    >>> pd.json_normalize(data)
        id name.first name.last name.given name.family        name
    0  1.0     Coleen      Volk        NaN         NaN         NaN
    1  NaN        NaN       NaN       Mark      Regner         NaN
    2  2.0        NaN       NaN        NaN         NaN  Faye Raker

    Use ``dtype`` to keep the ``id`` column as integers.

    >>> pd.json_normalize(data, dtype={"id": "Int64"})
         id name.first name.last name.given name.family        name
    0     1     Coleen      Volk        NaN         NaN         NaN
    1  <NA>        NaN       NaN       Mark      Regner         NaN
    2     2        NaN       NaN        NaN         NaN  Faye Raker

    >>> data = [
    ...     {
    ...         "id": 1,
    ...         "name": "Cole Volk",
    ...         "fitness": {"height": 130, "weight": 60},
    ...     },
    ...     {"name": "Mark Reg", "fitness": {"height": 130, "weight": 60}},
    ...     {
    ...         "id": 2,
    ...         "name": "Faye Raker",
    ...         "fitness": {"height": 130, "weight": 60},
    ...     },
    ... ]
    >>> pd.json_normalize(data, max_level=0)
        id        name                        fitness
    0  1.0   Cole Volk  {'height': 130, 'weight': 60}
    1  NaN    Mark Reg  {'height': 130, 'weight': 60}
    2  2.0  Faye Raker  {'height': 130, 'weight': 60}

    Normalizes nested data up to level 1.

    >>> data = [
    ...     {
    ...         "id": 1,
    ...         "name": "Cole Volk",
    ...         "fitness": {"height": 130, "weight": 60},
    ...     },
    ...     {"name": "Mark Reg", "fitness": {"height": 130, "weight": 60}},
    ...     {
    ...         "id": 2,
    ...         "name": "Faye Raker",
    ...         "fitness": {"height": 130, "weight": 60},
    ...     },
    ... ]
    >>> pd.json_normalize(data, max_level=1)
        id        name  fitness.height  fitness.weight
    0  1.0   Cole Volk             130              60
    1  NaN    Mark Reg             130              60
    2  2.0  Faye Raker             130              60

    >>> data = [
    ...     {
    ...         "id": 1,
    ...         "name": "Cole Volk",
    ...         "fitness": {"height": 130, "weight": 60},
    ...     },
    ...     {"name": "Mark Reg", "fitness": {"height": 130, "weight": 60}},
    ...     {
    ...         "id": 2,
    ...         "name": "Faye Raker",
    ...         "fitness": {"height": 130, "weight": 60},
    ...     },
    ... ]
    >>> series = pd.Series(data, index=pd.Index(["a", "b", "c"]))
    >>> pd.json_normalize(series)
        id        name  fitness.height  fitness.weight
    a  1.0   Cole Volk             130              60
    b  NaN    Mark Reg             130              60
    c  2.0  Faye Raker             130              60

    >>> data = [
    ...     {
    ...         "state": "Florida",
    ...         "shortname": "FL",
    ...         "info": {"governor": "Rick Scott"},
    ...         "counties": [
    ...             {"name": "Dade", "population": 12345},
    ...             {"name": "Broward", "population": 40000},
    ...             {"name": "Palm Beach", "population": 60000},
    ...         ],
    ...     },
    ...     {
    ...         "state": "Ohio",
    ...         "shortname": "OH",
    ...         "info": {"governor": "John Kasich"},
    ...         "counties": [
    ...             {"name": "Summit", "population": 1234},
    ...             {"name": "Cuyahoga", "population": 1337},
    ...         ],
    ...     },
    ... ]
    >>> result = pd.json_normalize(
    ...     data, "counties", ["state", "shortname", ["info", "governor"]]
    ... )
    >>> result
             name  population    state shortname info.governor
    0        Dade       12345   Florida    FL    Rick Scott
    1     Broward       40000   Florida    FL    Rick Scott
    2  Palm Beach       60000   Florida    FL    Rick Scott
    3      Summit        1234   Ohio       OH    John Kasich
    4    Cuyahoga        1337   Ohio       OH    John Kasich

    >>> data = {"A": [1, 2]}
    >>> pd.json_normalize(data, "A", record_prefix="Prefix.")
        Prefix.0
    0          1
    1          2

    Returns normalized data with columns prefixed with the given string.

    >>> data = [
    ...     {
    ...         "state": "Florida",
    ...         "shortname": "FL",
    ...         "info": {"governor": "Rick Scott"},
    ...         "counties": [{"name": "Dade", "population": 12345}],
    ...     },
    ... ]
    >>> pd.json_normalize(
    ...     data,
    ...     "counties",
    ...     ["state", "shortname", ["info", "governor"]],
    ...     meta_prefix="meta.",
    ... )
       name  population meta.state meta.shortname meta.info.governor
    0  Dade       12345    Florida             FL         Rick Scott

    Meta fields are prefixed with the given string.
    """
    if not isinstance(errors, str) or errors not in ("raise", "ignore"):
        raise ValueError(f"errors must be 'raise' or 'ignore', got {errors!r}")
    _validate_meta(meta)

    def _pull_field(
        js: dict[str, Any], spec: list[str] | str, extract_record: bool = False
    ) -> Scalar | Iterable[Any]:
        """Internal function to pull field"""
        result = js
        try:
            if isinstance(spec, list):
                for field in spec:
                    if result is None:
                        raise KeyError(field)
                    result = result[field]
            else:
                result = result[spec]
        except KeyError as e:
            if extract_record:
                raise KeyError(
                    f"Key {e} not found. If specifying a record_path, all elements of "
                    f"data should have the path."
                ) from e
            if errors == "ignore":
                return np.nan
            else:
                raise KeyError(
                    f"Key {e} not found. To replace missing values of {e} with "
                    f"np.nan, pass in errors='ignore'"
                ) from e

        return result

    def _pull_records(js: dict[str, Any], spec: list[str] | str) -> list[Any]:
        """
        Internal function to pull field for records, and similar to
        _pull_field, but require to return list. And will raise error
        if has non iterable value.
        """
        result = _pull_field(js, spec, extract_record=True)

        # GH 31507 GH 30145, GH 26284 if result is not list, raise TypeError if not
        # null, otherwise return an empty list
        if not isinstance(result, list):
            if pd.isnull(result):
                result = []
            else:
                raise TypeError(
                    f"Path must contain list or null, "
                    f"but got {type(result).__name__} at {spec!r}"
                )
        return result

    if isinstance(data, Series):
        index = data.index
    else:
        index = None

    if isinstance(data, list) and not data:
        return DataFrame()
    elif isinstance(data, dict):
        # A bit of a hackjob
        data = [data]
    elif isinstance(data, abc.Iterable) and not isinstance(data, str):
        # GH35923 Fix pd.json_normalize to not skip the first element of a
        # generator input
        data = list(data)
        for i, item in enumerate(data):
            if isinstance(item, dict):
                continue
            if is_scalar(item) and pd.isna(item):
                data[i] = {}
            else:
                msg = (
                    "All items in data must be of type dict or NA-like, "
                    f"found {type(item).__name__}"
                )
                raise TypeError(msg)
    else:
        raise NotImplementedError

    # check to see if a simple recursive function is possible to
    # improve performance (see #15621) but only for cases such
    # as pd.Dataframe(data) or pd.Dataframe(data, sep)
    if (
        record_path is None
        and meta is None
        and meta_prefix is None
        and record_prefix is None
        and max_level is None
    ):
        return _records_to_frame(
            _simple_json_normalize(data, sep=sep), index, dtype, None
        )

    if record_path is None:
        if any([isinstance(x, dict) for x in y.values()] for y in data):
            # naive normalization, this is idempotent for flat records
            # and potentially will inflate the data considerably for
            # deeply nested structures:
            #  {VeryLong: { b: 1,c:2}} -> {VeryLong.b:1 ,VeryLong.c:@}
            #
            # TODO: handle record value which are lists, at least error
            #       reasonably
            data = nested_to_record(data, sep=sep, max_level=max_level)
        return _records_to_frame(data, index, dtype, record_prefix)
    elif not isinstance(record_path, list):
        record_path = [record_path]

    if meta is None:
        meta = []
    elif not isinstance(meta, list):
        meta = [meta]

    _meta = [m if isinstance(m, list) else [m] for m in meta]

    # Disastrously inefficient for now
    records: list[Any] = []
    lengths = []

    meta_vals = defaultdict(list)
    meta_keys = [sep.join(val) for val in _meta]
    meta_levels = [_meta_level(val, record_path) for val in _meta]

    def _recursive_extract(data, path, seen_meta, level: int = 0) -> None:
        if isinstance(data, dict):
            data = [data]
        elif is_scalar(data) and pd.isna(data):
            # GH#53719 a null partway along record_path holds no records,
            # like a null at its end (GH#30148)
            return
        if len(path) > 1:
            for obj in data:
                for val, key, meta_level in zip(
                    _meta, meta_keys, meta_levels, strict=True
                ):
                    if level == meta_level:
                        seen_meta[key] = _pull_field(obj, val[level:])

                _recursive_extract(obj[path[0]], path[1:], seen_meta, level=level + 1)
        else:
            for obj in data:
                recs = _pull_records(obj, path[0])
                recs = [
                    nested_to_record(r, sep=sep, max_level=max_level)
                    if isinstance(r, dict)
                    else r
                    for r in recs
                ]

                # For repeating the metadata later
                lengths.append(len(recs))
                for val, key, meta_level in zip(
                    _meta, meta_keys, meta_levels, strict=True
                ):
                    if level == meta_level:
                        meta_val = _pull_field(obj, val[level:])
                    else:
                        meta_val = seen_meta[key]
                    meta_vals[key].append(meta_val)
                records.extend(recs)

    _recursive_extract(data, record_path, {}, level=0)

    result = _records_to_frame(records, None, dtype, record_prefix)

    # Data types, a problem
    for k, v in meta_vals.items():
        if meta_prefix is not None:
            k = meta_prefix + k

        if k in result:
            raise ValueError(
                f"Conflicting metadata name {k}, need distinguishing prefix "
            )
        # GH 37782

        values = np.array(v, dtype=object)

        if values.ndim > 1:
            # GH 37782
            values = np.empty((len(v),), dtype=object)
            for i, val in enumerate(v):
                values[i] = val

        values = values.repeat(lengths)
        col_dtype = _get_col_dtype(dtype, k)
        if col_dtype is None:
            result[k] = values
        else:
            result[k] = Series(values, index=result.index, dtype=col_dtype, copy=False)
    if index is not None:
        result.index = index.repeat(lengths)
    return result
