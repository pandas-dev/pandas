"""
High level interface to PyTables for reading and writing pandas data structures
to disk
"""

from __future__ import annotations

from contextlib import suppress
import copy
from datetime import (
    date,
    tzinfo,
)
import itertools
import os
import re
from textwrap import dedent
from typing import (
    TYPE_CHECKING,
    Any,
    Final,
    Literal,
    Self,
    TypeAlias,
    cast,
    overload,
)
import warnings

import numpy as np

from pandas._config import (
    using_string_dtype,
)
import pandas._config.config as cf
from pandas._config.config import _global_config as config

from pandas._libs import (
    lib,
    writers as libwriters,
)
from pandas._libs.lib import is_string_array
from pandas._libs.tslibs import timezones
from pandas.compat import HAS_PYARROW
from pandas.compat._optional import import_optional_dependency
from pandas.compat.pickle_compat import patch_pickle
from pandas.errors import (
    AttributeConflictWarning,
    ClosedFileError,
    Pandas4Warning,
    PerformanceWarning,
    PossibleDataLossError,
)
from pandas.util._decorators import (
    cache_readonly,
    deprecate_first_arg_keyword,
    set_module,
)
from pandas.util._exceptions import find_stack_level

from pandas.core.dtypes.common import (
    ensure_object,
    is_bool_dtype,
    is_complex_dtype,
    is_list_like,
    is_string_dtype,
    needs_i8_conversion,
)
from pandas.core.dtypes.dtypes import (
    CategoricalDtype,
    DatetimeTZDtype,
    ExtensionDtype,
    PeriodDtype,
)
from pandas.core.dtypes.missing import array_equivalent

from pandas import (
    CategoricalIndex,
    DataFrame,
    DatetimeIndex,
    Index,
    MultiIndex,
    PeriodIndex,
    RangeIndex,
    Series,
    StringDtype,
    TimedeltaIndex,
    concat,
    isna,
)
from pandas.core.arrays import (
    Categorical,
    DatetimeArray,
    PeriodArray,
)
from pandas.core.arrays.datetimes import tz_to_dtype
from pandas.core.arrays.string_ import BaseStringArray
import pandas.core.common as com
from pandas.core.computation.pytables import (
    JointConditionBinOp,
    PyTablesExpr,
    maybe_expression,
)
from pandas.core.construction import (
    array as pd_array,
    extract_array,
)
from pandas.core.indexes.api import ensure_index

from pandas.io.common import (
    resolve_deprecated_errors,
    stringify_path,
)
from pandas.io.formats.printing import (
    adjoin,
    pprint_thing,
)

if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Hashable,
        Iterator,
    )
    from types import (
        ModuleType,
        TracebackType,
    )

    from tables import (
        Col,
        File,
        Node,
    )

    from pandas._typing import (
        AnyArrayLike,
        ArrayLike,
        AxisInt,
        DtypeArg,
        FilePath,
        TimeUnit,
        npt,
    )

    from pandas.core.internals import Block

    _WhereArg: TypeAlias = dict[Any, Any] | list[Any] | tuple[Any, ...] | str


# encoding
_default_encoding = "UTF-8"


def _ensure_encoding(encoding: str | None) -> str:
    # set the encoding if we need
    if encoding is None:
        encoding = _default_encoding

    return encoding


def _ensure_str(name):
    """
    Ensure that an index / column name is a str (python 3); otherwise they
    may be np.string dtype. Non-string dtypes are passed through unchanged.

    https://github.com/pandas-dev/pandas/issues/13492
    """
    if isinstance(name, str):
        name = str(name)  # pyrefly: ignore[unnecessary-type-conversion]
    return name


Term: TypeAlias = PyTablesExpr


def _ensure_term(where, scope_level: int):
    """
    Ensure that the where is a Term or a list of Term.

    This makes sure that we are capturing the scope of variables that are
    passed create the terms here with a frame_level=2 (we are 2 levels down)
    """
    # only consider list/tuple here as an ndarray is automatically a coordinate
    # list
    level = scope_level + 1
    if isinstance(where, (list, tuple)):
        where = [
            Term(term, scope_level=level) if maybe_expression(term) else term
            for term in where
            if term is not None
        ]
    elif maybe_expression(where):
        where = Term(where, scope_level=level)
    return where if where is None or len(where) else None


attribute_conflict_doc: Final = """
the [%s] attribute of the existing index is [%s] which conflicts with the new
[%s], resetting the attribute to None
"""

performance_doc: Final = """
your performance may suffer as PyTables will pickle object types that it cannot
map directly to c-types [inferred_type->%s,key->%s] [items->%s]
"""

# formats
_FORMAT_MAP = {"f": "fixed", "fixed": "fixed", "t": "table", "table": "table"}

# axes map
_AXES_MAP = {DataFrame: [0]}

# register our configuration options
dropna_doc: Final = """
: boolean
    drop ALL nan rows when appending to a table
"""
format_doc: Final = """
: format
    default format writing format, if None, then
    put will default to 'fixed' and append will default to 'table'
"""

with cf.config_prefix("io.hdf"):
    cf.register_option("dropna_table", False, dropna_doc, validator=cf.is_bool)
    cf.register_option(
        "default_format",
        None,
        format_doc,
        validator=cf.is_one_of_factory(["fixed", "table", None]),
    )

cf.deprecate_option(
    "io.hdf.dropna_table",
    Pandas4Warning,
    msg="io.hdf.dropna_table option is deprecated. Use DataFrame.dropna "
    "before writing instead.",
)

# oh the troubles to reduce import time
_table_mod: ModuleType | None = None
_table_file_open_policy_is_strict = False


_MISSING = object()


def _set_attr_if_changed(attrs, name: str, value) -> None:
    """
    setattr on a PyTables AttributeSet only if the on-disk value differs.

    Re-writing an HDF5 attribute to the same value is expensive — pytables
    deletes and re-creates it, hitting the disk per attribute. On wide-table
    appends this dominates runtime (GH#25839).
    """
    current = getattr(attrs, name, _MISSING)
    if current is _MISSING:
        setattr(attrs, name, value)
        return
    try:
        equal = bool(current == value)
    except (ValueError, TypeError):
        equal = False
    if not equal:
        setattr(attrs, name, value)


def _resolve_row_window(
    start: int | None, stop: int | None, nrows: int
) -> tuple[int, int]:
    """
    Resolve ``start``/``stop`` row bounds against a table holding ``nrows`` rows.

    Slice semantics count a negative bound back from the end of the table *and*
    clamp both bounds into ``[0, nrows]``, which is what a plain read does; the
    row-coordinate paths have to agree with it.
    """
    start, stop, _ = slice(start, stop).indices(nrows)
    return start, stop


def _tables():
    global _table_mod
    global _table_file_open_policy_is_strict
    if _table_mod is None:
        import tables

        _table_mod = tables

        # set the file open policy
        # return the file open policy; this changes as of pytables 3.1
        # depending on the HDF5 version
        with suppress(AttributeError):
            _table_file_open_policy_is_strict = (
                tables.file._FILE_OPEN_POLICY == "strict"
            )

    return _table_mod


# interface to/from ###


def _resolve_na_rep(
    na_rep: str | None, nan_rep: str | lib.NoDefault | None
) -> str | None:
    # GH#72544 nan_rep is the deprecated spelling of na_rep
    if nan_rep is lib.no_default:
        return na_rep
    if na_rep is not None:
        raise TypeError("Cannot pass both 'nan_rep' and 'na_rep'.")
    warnings.warn(
        "The 'nan_rep' keyword is deprecated and will be removed in a future "
        "version. Use 'na_rep' instead.",
        Pandas4Warning,
        stacklevel=find_stack_level(),
    )
    return nan_rep


def to_hdf(
    path_or_buf: FilePath | HDFStore,
    key: str,
    value: DataFrame | Series,
    mode: str = "a",
    complevel: int | None = None,
    complib: str | None = None,
    append: bool = False,
    format: str | None = None,
    index: bool = True,
    min_itemsize: int | dict[str, int] | None = None,
    na_rep: str | None = None,
    dropna: bool | lib.NoDefault | None = lib.no_default,
    data_columns: Literal[True] | list[str] | None = None,
    encoding_errors: str = "strict",
    encoding: str = "UTF-8",
    *,
    nan_rep: str | lib.NoDefault | None = lib.no_default,
) -> None:
    """store this object, close it if we opened it"""
    na_rep = _resolve_na_rep(na_rep, nan_rep)
    if append:
        f = lambda store: store.append(
            key,
            value,
            format=format,
            index=index,
            min_itemsize=min_itemsize,
            na_rep=na_rep,
            dropna=dropna,
            data_columns=data_columns,
            encoding_errors=encoding_errors,
            encoding=encoding,
        )
    else:
        # NB: dropna is not passed to `put`
        f = lambda store: store.put(
            key,
            value,
            format=format,
            index=index,
            min_itemsize=min_itemsize,
            na_rep=na_rep,
            data_columns=data_columns,
            encoding_errors=encoding_errors,
            encoding=encoding,
            dropna=dropna,
            track_times=False,
        )

    if isinstance(path_or_buf, HDFStore):
        f(path_or_buf)
    else:
        path_or_buf = stringify_path(path_or_buf)
        with HDFStore(
            path_or_buf, mode=mode, complevel=complevel, complib=complib
        ) as store:
            f(store)


@set_module("pandas")
@deprecate_first_arg_keyword(Pandas4Warning, "path_or_buf")
def read_hdf(
    source: FilePath | HDFStore,
    /,
    key=None,
    mode: str = "r",
    errors: str | lib.NoDefault = lib.no_default,
    where: str | list[Any] | None = None,
    start: int | None = None,
    stop: int | None = None,
    columns: list[str] | None = None,
    iterator: bool = False,
    chunksize: int | None = None,
    **kwargs,
):
    """
    Read from the store, close it if we opened it.

    Retrieve pandas object stored in file, optionally based on where
    criteria. This function requires the
    `PyTables <https://www.pytables.org/>`_ library.

    .. note::

       This function only reads HDF5 files written by pandas (via
       :meth:`DataFrame.to_hdf`, :meth:`Series.to_hdf`, or :class:`HDFStore`),
       which use a pandas-specific layout built on PyTables. Arbitrary HDF5
       files produced by other tools such as ``h5py`` or plain PyTables are
       not supported; use those libraries directly to read such files.

    .. warning::

       Pandas uses PyTables for reading and writing HDF5 files, which allows
       serializing object-dtype data with pickle when using the "fixed" format.
       Loading pickled data received from untrusted sources can be unsafe.

       See: https://docs.python.org/3/library/pickle.html for more.

    Parameters
    ----------
    source : str, path object, pandas.HDFStore
        Any valid string path is acceptable. Only supports the local file system,
        remote URLs and file-like objects are not supported.

        If you want to pass in a path object, pandas accepts any
        ``os.PathLike``.

        Alternatively, pandas accepts an open :class:`pandas.HDFStore` object.

        .. versionchanged:: 3.2.0

            Renamed from ``path_or_buf``. Passing it by keyword is deprecated.

    key : object, optional
        The group identifier in the store. Can be omitted if the HDF file
        contains a single pandas object.
    mode : {'r', 'r+', 'a'}, default 'r'
        Mode to use when opening the file. Ignored if ``source`` is a
        :class:`pandas.HDFStore`. Default is 'r'.
    errors : str, optional
        Ignored. Strings are decoded with the error handler that was used
        when the data was written.

        .. deprecated:: 3.2.0
           This keyword has no effect.
    where : list, optional
        A list of Term (or convertible) objects.
    start : int, optional
        Row number to start selection.
    stop : int, optional
        Row number to stop selection.
    columns : list, optional
        A list of columns names to return.
    iterator : bool, optional
        Return an iterator object.
    chunksize : int, optional
        Number of rows to include in an iteration when using an iterator.
    **kwargs
        Additional keyword arguments passed to HDFStore.

    Returns
    -------
    object
        The selected object. Return type depends on the object stored.

    See Also
    --------
    DataFrame.to_hdf : Write an HDF file from a DataFrame.
    HDFStore : Low-level access to HDF files.

    Notes
    -----
    When the data was written with ``encoding_errors="surrogatepass"``,
    ``pd.options.future.infer_string`` is true,
    and PyArrow is installed, if a UTF-16 surrogate is encountered when decoding
    to UTF-8, the resulting dtype will be
    ``pd.StringDtype(storage="python", na_value=np.nan)``.

    Examples
    --------
    >>> df = pd.DataFrame([[1, 1.0, "a"]], columns=["x", "y", "z"])  # doctest: +SKIP
    >>> df.to_hdf("./store.h5", key="data")  # doctest: +SKIP
    >>> reread = pd.read_hdf("./store.h5")  # doctest: +SKIP
    """
    if errors is not lib.no_default:
        warnings.warn(
            "The 'errors' keyword in read_hdf is deprecated and will be removed "
            "in a future version. It has no effect: strings are decoded with "
            "the error handler that was used when the data was written.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
    if mode not in ["r", "r+", "a"]:
        raise ValueError(
            f"mode {mode} is not allowed while performing a read. "
            f"Allowed modes are r, r+ and a."
        )
    # grab the scope; 2 skips the deprecate_first_arg_keyword wrapper (back to 1
    # once that deprecation is enforced)
    if where is not None:
        where = _ensure_term(where, scope_level=2)

    if isinstance(source, HDFStore):
        if not source.is_open:
            raise OSError("The HDFStore must be open for reading.")

        store = source
        auto_close = False
    else:
        source = stringify_path(source)
        if not isinstance(source, str):
            raise NotImplementedError(
                "Support for generic buffers has not been implemented."
            )
        try:
            exists = os.path.exists(source)

        # if filepath is too long
        except (TypeError, ValueError):
            exists = False

        if not exists:
            raise FileNotFoundError(f"File {source} does not exist")

        store = HDFStore(source, mode=mode, **kwargs)
        # can't auto open/close if we are using an iterator
        # so delegate to the iterator
        auto_close = True

    read_succeeded = False
    try:
        if key is None:
            groups = store.groups()
            if len(groups) == 0:
                raise ValueError(
                    "Dataset(s) incompatible with Pandas data types, "
                    "not table, or no datasets found in HDF5 file."
                )
            candidate_only_group = groups[0]

            # For the HDF file to have only one dataset, all other groups
            # should then be metadata groups for that candidate group. (This
            # assumes that the groups() method enumerates parent groups
            # before their children.)
            for group_to_check in groups[1:]:
                if not _is_metadata_of(group_to_check, candidate_only_group):
                    raise ValueError(
                        "key must be provided when HDF5 "
                        "file contains multiple datasets."
                    )
            key = candidate_only_group._v_pathname
        result = store.select(
            key,  # pyrefly: ignore[bad-argument-type]
            where=where,
            start=start,
            stop=stop,
            columns=columns,
            iterator=iterator,
            chunksize=chunksize,
            auto_close=auto_close,
        )
        read_succeeded = True
        return result
    finally:
        # If the read failed for any reason, close the store when we were the
        # ones who opened it, so the caller can reopen the file (GH#28430). On
        # success the store is left as-is: an iterator result needs it open.
        if not read_succeeded and not isinstance(source, HDFStore):
            with suppress(AttributeError):
                store.close()


def _is_metadata_of(group: Node, parent_group: Node) -> bool:
    """Check if a given group is a metadata group for a given parent_group."""
    if group._v_depth <= parent_group._v_depth:  # pyrefly: ignore[unsupported-operation]
        return False

    current = group
    while current._v_depth > 1:  # pyrefly: ignore[unsupported-operation]
        parent = current._v_parent
        if parent == parent_group and current._v_name == "meta":
            return True
        current = current._v_parent
    return False


@set_module("pandas")
class HDFStore:
    """
    Dict-like IO interface for storing pandas objects in PyTables.

    Either Fixed or Table format.

    .. note::

       ``HDFStore`` uses a pandas-specific layout on top of PyTables and is
       intended for round-tripping pandas objects. It cannot read arbitrary
       HDF5 files produced by other tools such as ``h5py`` or plain PyTables;
       use those libraries directly for general HDF5 interoperability.

    .. warning::

       Pandas uses PyTables for reading and writing HDF5 files, which allows
       serializing object-dtype data with pickle when using the "fixed" format.
       Loading pickled data received from untrusted sources can be unsafe.

       See: https://docs.python.org/3/library/pickle.html for more.

    Parameters
    ----------
    path : str
        File path to HDF5 file.
    mode : {'a', 'w', 'r', 'r+'}, default 'a'

        ``'r'``
            Read-only; no data can be modified.
        ``'w'``
            Write; a new file is created (an existing file with the same
            name would be deleted).
        ``'a'``
            Append; an existing file is opened for reading and writing,
            and if the file does not exist it is created.
        ``'r+'``
            It is similar to ``'a'``, but the file must already exist.
    complevel : int, 0-9, default None
        Specifies a compression level for data.
        A value of 0 or None disables compression.
    complib : {'zlib', 'lzo', 'bzip2', 'blosc'}, default 'zlib'
        Specifies the compression library to be used. This has no effect
        unless ``complevel`` is set to a value greater than 0; passing
        ``complib`` alone emits a ``UserWarning`` and produces an
        uncompressed store.
        These additional compressors for Blosc are supported
        (default if no compressor specified: 'blosc:blosclz'):
        {'blosc:blosclz', 'blosc:lz4', 'blosc:lz4hc', 'blosc:snappy',
         'blosc:zlib', 'blosc:zstd'}.
        Specifying a compression library which is not available issues
        a ValueError.
    fletcher32 : bool, default False
        If applying compression use the fletcher32 checksum.
    **kwargs
        These parameters will be passed to the PyTables open_file method.

    Examples
    --------
    >>> bar = pd.DataFrame(np.random.randn(10, 4))
    >>> store = pd.HDFStore("test.h5")
    >>> store["foo"] = bar  # write to HDF5
    >>> bar = store["foo"]  # retrieve
    >>> store.close()

    **Create or load HDF5 file in-memory**

    When passing the `driver` option to the PyTables open_file method through
    **kwargs, the HDF5 file is loaded or created in-memory and will only be
    written when closed:

    >>> bar = pd.DataFrame(np.random.randn(10, 4))
    >>> store = pd.HDFStore("test.h5", driver="H5FD_CORE")
    >>> store["foo"] = bar
    >>> store.close()  # only now, data is written to disk
    """

    _handle: File | None
    _mode: str

    def __init__(
        self,
        path,
        mode: str = "a",
        complevel: int | None = None,
        complib=None,
        fletcher32: bool = False,
        **kwargs,
    ) -> None:
        if "format" in kwargs:
            raise ValueError("format is not a defined argument for HDFStore")

        tables = import_optional_dependency("tables")

        if complib is not None and complib not in tables.filters.all_complibs:
            raise ValueError(
                f"complib only supports {tables.filters.all_complibs} compression."
            )

        if complib is None and complevel is not None:
            complib = tables.filters.default_complib

        if complib is not None and complevel is None:
            # GH#29310 complib without complevel does not compress, because
            # complevel defaults to 0. Warn rather than silently ignoring the
            # requested library.
            warnings.warn(
                f"complib={complib!r} was specified without complevel; no "
                "compression will be applied. Pass complevel (an int in 1-9) "
                "to enable compression.",
                UserWarning,
                stacklevel=find_stack_level(),
            )

        self._path = stringify_path(path)
        if mode is None:
            mode = "a"
        self._mode = mode
        self._handle = None
        self._complevel = complevel if complevel else 0
        self._complib = complib
        self._fletcher32 = fletcher32
        self._filters = None
        self.open(mode=mode, **kwargs)

    def __fspath__(self) -> str:
        return self._path  # pyrefly: ignore[no-any-return-implicit]

    @property
    def root(self):
        """return the root node"""
        self._check_if_open()
        assert self._handle is not None  # for mypy
        return self._handle.root

    @property
    def filename(self) -> str:
        return self._path  # pyrefly: ignore[no-any-return-implicit]

    def __getitem__(self, key: str):
        return self.get(key)

    def __setitem__(self, key: str, value) -> None:
        self.put(key, value, track_times=False)

    def __delitem__(self, key: str) -> int | None:
        return self.remove(key)

    def __getattr__(self, name: str):
        """allow attribute access to get stores"""
        try:
            return self.get(name)
        except (KeyError, ClosedFileError):
            pass
        raise AttributeError(
            f"'{type(self).__name__}' object has no attribute '{name}'"
        )

    def __contains__(self, key: str) -> bool:
        """
        check for existence of this key
        can match the exact pathname or the pathnm w/o the leading '/'
        """
        node = self.get_node(key)
        if node is not None:
            name = node._v_pathname
            if key in (name, name[1:]):  # pyrefly: ignore[unsupported-operation]
                return True
        return False

    def __len__(self) -> int:
        return len(self.groups())

    def __repr__(self) -> str:
        pstr = pprint_thing(self._path)
        return f"{type(self)}\nFile path: {pstr}\n"

    def __enter__(self) -> Self:
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: TracebackType | None,
    ) -> None:
        self.close()

    def keys(self, include: str = "pandas") -> list[str]:
        """
        Return a list of keys corresponding to objects stored in HDFStore.

        The keys are absolute path-names within the HDF5 file hierarchy.
        By default only pandas objects are returned, but native HDF5 table
        objects can be included as well.

        Parameters
        ----------

        include : str, default 'pandas'
                When kind equals 'pandas' return pandas objects.
                When kind equals 'native' return native HDF5 Table objects.

        Returns
        -------
        list
            List of ABSOLUTE path-names (e.g. have the leading '/').

        Raises
        ------
        raises ValueError if kind has an illegal value

        See Also
        --------
        HDFStore.info : Prints detailed information on the store.
        HDFStore.get_node : Returns the node with the key.
        HDFStore.get_storer : Returns the storer object for a key.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data", df)  # doctest: +SKIP
        >>> store.get("data")  # doctest: +SKIP
        >>> print(store.keys())  # doctest: +SKIP
        ['/data1', '/data2']
        >>> store.close()  # doctest: +SKIP
        """
        if include == "pandas":
            return [n._v_pathname for n in self.groups()]  # pyrefly: ignore[bad-return]

        elif include == "native":
            assert self._handle is not None  # mypy
            return [  # pyrefly: ignore[bad-return]
                n._v_pathname for n in self._handle.walk_nodes("/", classname="Table")
            ]
        raise ValueError(
            f"`include` should be either 'pandas' or 'native' but is '{include}'"
        )

    def __iter__(self) -> Iterator[str]:
        return iter(self.keys())

    def items(self) -> Iterator[tuple[str, Node]]:
        """
        iterate on key->group
        """
        for g in self.groups():
            yield g._v_pathname, g  # pyrefly: ignore[invalid-yield]

    def open(self, mode: str = "a", **kwargs) -> None:
        """
        Open the file in the specified mode

        Parameters
        ----------
        mode : {'a', 'w', 'r', 'r+'}, default 'a'
            See HDFStore docstring or tables.open_file for info about modes
        **kwargs
            These parameters will be passed to the PyTables open_file method.
        """
        tables = _tables()

        if self._mode != mode:
            # if we are changing a write mode to read, ok
            if self._mode in ["a", "w"] and mode in ["r", "r+"]:
                pass
            elif mode in ["w"]:
                # this would truncate, raise here
                if self.is_open:
                    raise PossibleDataLossError(
                        f"Re-opening the file [{self._path}] with mode [{self._mode}] "
                        "will delete the current file!"
                    )

            self._mode = mode

        # close and reopen the handle
        if self.is_open:
            self.close()

        if self._complevel and self._complevel > 0:
            self._filters = _tables().Filters(
                self._complevel,
                self._complib,  # pyrefly: ignore[bad-argument-type]
                fletcher32=self._fletcher32,
            )

        if _table_file_open_policy_is_strict and self.is_open:
            msg = (
                "Cannot open HDF5 file, which is already opened, "
                "even in read-only mode."
            )
            raise ValueError(msg)

        self._handle = tables.open_file(self._path, self._mode, **kwargs)  # pyrefly: ignore[bad-argument-type]

    def close(self) -> None:
        """
        Close the PyTables file handle
        """
        if self._handle is not None:
            self._handle.close()
        self._handle = None

    @property
    def is_open(self) -> bool:
        """
        Return a boolean indicating whether the file is open.

        ``HDFStore`` instances open the underlying PyTables file in their
        constructor, but the file can be closed and reopened on the same
        instance via :meth:`close` and :meth:`open`.

        See Also
        --------
        HDFStore.open : Open the underlying file in the specified mode.
        HDFStore.close : Close the underlying PyTables file handle.

        Examples
        --------
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.is_open  # doctest: +SKIP
        True
        >>> store.close()  # doctest: +SKIP
        >>> store.is_open  # doctest: +SKIP
        False
        """
        if self._handle is None:
            return False
        return bool(self._handle.isopen)

    def flush(self, fsync: bool = False) -> None:
        """
        Force all buffered modifications to be written to disk.

        Useful when sharing access between processes -- call ``flush`` (with
        ``fsync=True`` if needed) before releasing a write lock so that
        readers see the latest data.

        Parameters
        ----------
        fsync : bool, default False
            Call ``os.fsync()`` on the file handle to force writing to disk.

        See Also
        --------
        HDFStore.close : Close the underlying PyTables file handle.

        Notes
        -----
        Without ``fsync=True``, flushing may not guarantee that the OS writes
        to disk. With fsync, the operation will block until the OS claims the
        file has been written; however, other caching layers may still
        interfere.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data", df)  # doctest: +SKIP
        >>> store.flush(fsync=True)  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        if self._handle is not None:
            self._handle.flush()
            if fsync:
                with suppress(OSError):
                    os.fsync(self._handle.fileno())

    def get(self, key: str):
        """
        Retrieve pandas object stored in file.

        The object is read from the HDF5 file and returned as the
        same type that was stored (e.g., DataFrame, Series).

        Parameters
        ----------
        key : str
            Object to retrieve from file. Raises KeyError if not found.

        Returns
        -------
        object
            Same type as object stored in file.

        See Also
        --------
        HDFStore.get_node : Returns the node with the key.
        HDFStore.get_storer : Returns the storer object for a key.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data", df)  # doctest: +SKIP
        >>> store.get("data")  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        with patch_pickle():
            # GH#31167 Without this patch, pickle doesn't know how to unpickle
            #  old DateOffset objects now that they are cdef classes.
            group = self.get_node(key)
            if group is None:
                raise KeyError(f"No object named {key} in the file")
            return self._read_group(group)

    def select(
        self,
        key: str,
        where=None,
        start=None,
        stop=None,
        columns=None,
        iterator: bool = False,
        chunksize: int | None = None,
        auto_close: bool = False,
    ):
        """
        Retrieve pandas object stored in file, optionally based on where criteria.

        .. warning::

           Pandas uses PyTables for reading and writing HDF5 files, which allows
           serializing object-dtype data with pickle when using the "fixed" format.
           Loading pickled data received from untrusted sources can be unsafe.

           See: https://docs.python.org/3/library/pickle.html for more.

        Parameters
        ----------
        key : str
            Object being retrieved from file.
        where : list or None
            List of Term (or convertible) objects, optional.
        start : int or None
            Row number to start selection.
        stop : int, default None
            Row number to stop selection.
        columns : list or None
            A list of columns that if not None, will limit the return columns.
        iterator : bool or False
            Returns an iterator.
        chunksize : int or None
            Number or rows to include in iteration, return an iterator.
        auto_close : bool or False
            Should automatically close the store when finished.

        Returns
        -------
        object
            Retrieved object from file.

        See Also
        --------
        HDFStore.select_as_coordinates : Returns the selection as an index.
        HDFStore.select_column : Returns a single column from the table.
        HDFStore.select_as_multiple : Retrieves pandas objects from multiple tables.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data", df)  # doctest: +SKIP
        >>> store.get("data")  # doctest: +SKIP
        >>> print(store.keys())  # doctest: +SKIP
        ['/data1', '/data2']
        >>> store.select("/data1")  # doctest: +SKIP
           A  B
        0  1  2
        1  3  4
        >>> store.select("/data1", where="columns == A")  # doctest: +SKIP
           A
        0  1
        1  3
        >>> store.close()  # doctest: +SKIP
        """
        group = self.get_node(key)
        if group is None:
            raise KeyError(f"No object named {key} in the file")

        # create the storer and axes
        where = _ensure_term(where, scope_level=1)
        s = self._create_storer(group)
        s.infer_axes()

        # function to call on iteration
        def func(_start, _stop, _where):
            return s.read(start=_start, stop=_stop, where=_where, columns=columns)

        # create the iterator
        it = TableIterator(
            self,
            s,
            func,
            where=where,
            nrows=s.nrows,
            start=start,
            stop=stop,
            iterator=iterator,
            chunksize=chunksize,
            auto_close=auto_close,
        )

        return it.get_result()

    def select_as_coordinates(
        self,
        key: str,
        where=None,
        start: int | None = None,
        stop: int | None = None,
    ):
        """
        Return the selection as an Index.

        .. warning::

           Pandas uses PyTables for reading and writing HDF5 files, which allows
           serializing object-dtype data with pickle when using the "fixed" format.
           Loading pickled data received from untrusted sources can be unsafe.

           See: https://docs.python.org/3/library/pickle.html for more.

        Parameters
        ----------
        key : str
            Object being retrieved from file.
        where : list of Term (or convertible) objects, optional
            Conditions to apply to the selection. ``start`` and ``stop`` are
            applied to the table before ``where``.
        start : int, optional
            Row number to start selection.
        stop : int, optional
            Row number to stop selection.

        Returns
        -------
        Index
            Integer positions of the matching rows; can be passed as
            ``where`` to a subsequent ``select``.

        See Also
        --------
        HDFStore.select : Retrieve a stored object, optionally filtered by
            ``where``.
        HDFStore.select_as_multiple : Retrieve pandas objects from multiple
            tables.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.append(
        ...     "data", df, format="table", data_columns=["A"]
        ... )  # doctest: +SKIP
        >>> store.select_as_coordinates("data", "A>1")  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        where = _ensure_term(where, scope_level=1)
        tbl = self.get_storer(key)
        if not isinstance(tbl, Table):
            raise TypeError("can only read_coordinates with a table")
        return tbl.read_coordinates(where=where, start=start, stop=stop)

    def select_column(
        self,
        key: str,
        column: str,
        start: int | None = None,
        stop: int | None = None,
    ):
        """
        Return a single column from the table.

        This is generally only useful to select an indexable.

        .. warning::

           Pandas uses PyTables for reading and writing HDF5 files, which allows
           serializing object-dtype data with pickle when using the "fixed" format.
           Loading pickled data received from untrusted sources can be unsafe.

           See: https://docs.python.org/3/library/pickle.html for more.

        Parameters
        ----------
        key : str
            Object being retrieved from file.
        column : str
            The column of interest.
        start : int or None, default None
            Row number to start selection.
        stop : int or None, default None
            Row number to stop selection.

        Returns
        -------
        Series
            A ``Series`` of the column's values.

        Raises
        ------
        KeyError
            If the column is not found, or ``key`` is not a valid store.
        ValueError
            If the column cannot be extracted individually (not an
            indexable or a data column).

        See Also
        --------
        HDFStore.select : Retrieve a stored object, optionally filtered by
            ``where``.
        HDFStore.select_as_coordinates : Return the matching row coordinates
            as an Index.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.append(
        ...     "data", df, format="table", data_columns=["A"]
        ... )  # doctest: +SKIP
        >>> store.select_column("data", "A")  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        tbl = self.get_storer(key)
        if not isinstance(tbl, Table):
            raise TypeError("can only read_column with a table")
        return tbl.read_column(column=column, start=start, stop=stop)

    def select_as_multiple(
        self,
        keys,
        where=None,
        selector=None,
        columns=None,
        start=None,
        stop=None,
        iterator: bool = False,
        chunksize: int | None = None,
        auto_close: bool = False,
    ):
        """
        Retrieve pandas objects from multiple tables.

        .. warning::

           Pandas uses PyTables for reading and writing HDF5 files, which allows
           serializing object-dtype data with pickle when using the "fixed" format.
           Loading pickled data received from untrusted sources can be unsafe.

           See: https://docs.python.org/3/library/pickle.html for more.

        Parameters
        ----------
        keys : list of str
            Names of the tables to read.
        where : list, optional
            List of Term (or convertible) objects.
        selector : str, optional
            The table to apply the where criteria to. Defaults to ``keys[0]``.
        columns : list, optional
            Columns to return.
        start : int, optional
            Row number to start selection. Applied to each table before
            ``where`` is evaluated.
        stop : int, optional
            Row number to stop selection. Applied to each table before
            ``where`` is evaluated.
        iterator : bool, default False
            Return an iterator.
        chunksize : int, optional
            Number of rows to include in each iteration; implies
            ``iterator=True``.
        auto_close : bool, default False
            Should automatically close the store when finished.

        Returns
        -------
        DataFrame or TableIterator
            Concatenated result from the selected tables. A ``TableIterator``
            is returned instead when ``iterator=True`` or ``chunksize`` is
            given.

        Raises
        ------
        KeyError
            If ``keys`` or ``selector`` is not found, or ``keys`` is empty.
        TypeError
            If ``keys`` is not a list or tuple.
        ValueError
            If the tables do not all have the same number of rows.

        See Also
        --------
        HDFStore.append_to_multiple : Append to multiple tables, splitting a
            single object into a dict of column groups.
        HDFStore.select : Retrieve a single stored object.

        Examples
        --------
        >>> df1 = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> df2 = pd.DataFrame([[5, 6], [7, 8]], columns=["C", "D"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.append("t1", df1, format="table")  # doctest: +SKIP
        >>> store.append("t2", df2, format="table")  # doctest: +SKIP
        >>> store.select_as_multiple(["t1", "t2"])  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        # default to single select
        where = _ensure_term(where, scope_level=1)
        if isinstance(keys, (list, tuple)) and len(keys) == 1:
            keys = keys[0]
        if isinstance(keys, str):
            return self.select(
                key=keys,
                where=where,
                columns=columns,
                start=start,
                stop=stop,
                iterator=iterator,
                chunksize=chunksize,
                auto_close=auto_close,
            )

        if not isinstance(keys, (list, tuple)):
            raise TypeError("keys must be a list/tuple")

        if not len(keys):
            raise ValueError("keys must have a non-zero length")

        if selector is None:
            selector = keys[0]

        # collect the tables
        tbls = [self.get_storer(k) for k in keys]
        s = self.get_storer(selector)

        # validate rows
        nrows = None
        for t, k in itertools.chain([(s, selector)], zip(tbls, keys, strict=True)):
            if t is None:
                raise KeyError(f"Invalid table [{k}]")
            if not t.is_table:
                raise TypeError(
                    f"object [{t.pathname}] is not a table, and cannot be used in all "
                    "select as multiple"
                )

            if nrows is None:
                nrows = t.nrows
            elif t.nrows != nrows:
                raise ValueError("all tables must have exactly the same nrows!")

        # The isinstance checks here are redundant with the check above,
        #  but necessary for mypy; see GH#29757
        _tbls = [x for x in tbls if isinstance(x, Table)]

        # axis is the concentration axes
        axis = {t.non_index_axes[0][0] for t in _tbls}.pop()

        def func(_start, _stop, _where):
            # retrieve the objs, _where is always passed as a set of
            # coordinates here
            objs = [
                t.read(where=_where, columns=columns, start=_start, stop=_stop)
                for t in tbls
            ]

            # concat and return
            return concat(objs, axis=axis, verify_integrity=False)._consolidate()

        # create the iterator
        it = TableIterator(
            self,
            s,
            func,
            where=where,
            nrows=nrows,
            start=start,
            stop=stop,
            iterator=iterator,
            chunksize=chunksize,
            auto_close=auto_close,
        )

        return it.get_result(coordinates=True)

    def put(
        self,
        key: str,
        value: DataFrame | Series,
        format=None,
        index: bool = True,
        append: bool = False,
        complib=None,
        complevel: int | None = None,
        min_itemsize: int | dict[str, int] | None = None,
        na_rep: str | None = None,
        data_columns: Literal[True] | list[str] | None = None,
        encoding=None,
        errors: str | lib.NoDefault = lib.no_default,
        track_times: bool | lib.NoDefault = lib.no_default,
        dropna: bool | lib.NoDefault = lib.no_default,
        *,
        encoding_errors: str | lib.NoDefault = lib.no_default,
        nan_rep: str | lib.NoDefault | None = lib.no_default,
    ) -> None:
        """
        Store object in HDFStore.

        This method writes a pandas DataFrame or Series into an HDF5 file using
        either the fixed or table format. The `table` format allows additional
        operations like incremental appends and queries but may have performance
        trade-offs. The `fixed` format provides faster read/write operations but
        does not support appends or queries.

        Parameters
        ----------
        key : str
            Key of object to store in file.
        value : {Series, DataFrame}
            Value of object to store in file.
        format : 'fixed(f)|table(t)', default is 'fixed'
            Format to use when storing object in HDFStore. Value can be one of:

            ``'fixed'``
                Fixed format.  Fast writing/reading. Not-appendable, nor searchable.
            ``'table'``
                Table format.  Write as a PyTables Table structure which may perform
                worse but allow more flexible operations like searching / selecting
                subsets of the data.
        index : bool, default True
            Create PyTables indexes on the stored index and data columns to
            speed up queries (``format='table'`` only). The object's index is
            written regardless.
        append : bool, default False
            This will force Table format, append the input data to the existing.
        complib : {'zlib', 'lzo', 'bzip2', 'blosc'}, default None
            Compression library to use, only applied with ``format='table'``.
            None disables compression. See the ``complib`` parameter of
            :class:`HDFStore` for the full list of supported compressors.
        complevel : int, 0-9, default None
            Specifies a compression level for data.
            A value of 0 or None disables compression.
        min_itemsize : int, dict, or None
            Minimum number of bytes reserved for object columns.
            If int, all columns reserve 'min_itemsize' bytes per stored value.
            If dict, specific columns reserve 'min_itemsize' bytes per stored value.
            Strings are stored as encoded bytes. Since some characters require multiple
            bytes, required size may be larger than string length.
        na_rep : str, optional
            String used on disk to represent missing values in string columns
            (``format="table"`` only).
            By default a sentinel that collides with no value in the column is
            used, so a literal ``"nan"`` round-trips unchanged; when this is
            passed, a value equal to it is read back as a missing value.

            .. versionadded:: 3.2.0
        data_columns : list of columns or True, default None
            List of columns to create as data columns, or True to use all columns.
            See `querying HDFStore with data columns
            <https://pandas.pydata.org/docs/user_guide/io.html#query-via-data-columns>`__.
        encoding : str, default None
            Provide an encoding for strings.
        errors : str, default 'strict'
            The error handling scheme to use for encoding errors.
            The default is 'strict' meaning that encoding errors raise a
            UnicodeEncodeError.  Other possible values are 'ignore', 'replace' and
            'xmlcharrefreplace' as well as any other name registered with
            codecs.register_error that can handle UnicodeEncodeErrors.

            .. deprecated:: 3.2.0
               Use ``encoding_errors`` instead.
        track_times : bool, default True
            Parameter is propagated to 'create_table' method of 'PyTables'.
            If set to False it enables to have the same h5 files (same hashes)
            independent on creation time.

            .. deprecated:: 3.1.0
                The default value of ``track_times`` will change from ``True``
                to ``False`` in a future version. Pass ``track_times=False``
                explicitly to silence this warning and get deterministic
                HDF5 files.
        dropna : bool, default False, optional
            Remove missing values.

            .. deprecated:: 3.1.0
                The ``dropna`` keyword is deprecated and will be removed in a
                future version. Use :meth:`DataFrame.dropna` before writing
                instead.
        encoding_errors : str, default 'strict'
            The error handling scheme to use for encoding errors.
            See the errors argument for :func:`open` for a full list
            of options.

            .. versionadded:: 3.2.0
        nan_rep : str, optional
            Alias of ``na_rep``.

            .. deprecated:: 3.2.0
                Use ``na_rep`` instead.

        See Also
        --------
        HDFStore.info : Prints detailed information on the store.
        HDFStore.get_storer : Returns the storer object for a key.

        Notes
        -----
        Writing an empty ``DataFrame`` or ``Series`` with ``format='table'``
        or ``append=True`` is a no-op: nothing is written for ``key`` and a
        ``UserWarning`` is emitted. Use ``format='fixed'`` to store an empty
        object.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data", df)  # doctest: +SKIP
        """
        encoding_errors = resolve_deprecated_errors(
            errors, encoding_errors, "HDFStore.put"
        )
        na_rep = _resolve_na_rep(na_rep, nan_rep)
        if dropna is not lib.no_default:
            warnings.warn(
                "The 'dropna' keyword in HDFStore.put is deprecated and "
                "will be removed in a future version. Use DataFrame.dropna "
                "before writing instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )
        else:
            dropna = False
        if format is None:
            format = config["io"]["hdf"]["default_format"] or "fixed"
        format = self._validate_format(format)
        if track_times is lib.no_default:
            warnings.warn(
                "The default value of 'track_times' in HDFStore.put will "
                "change from True to False in a future version. Pass "
                "track_times=False explicitly to silence this warning and "
                "get deterministic HDF5 files.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )
            track_times = True
        self._write_to_group(
            key,
            value,
            format=format,
            index=index,
            append=append,
            complib=complib,
            complevel=complevel,
            min_itemsize=min_itemsize,
            nan_rep=na_rep,
            data_columns=data_columns,
            encoding=encoding,
            errors=encoding_errors,
            track_times=track_times,
            dropna=dropna,
        )

    def remove(self, key: str, where=None, start=None, stop=None) -> int | None:
        """
        Remove pandas object partially by specifying the where condition.

        If ``where`` is not provided, the entire object stored at ``key``
        (and any of its child nodes) is removed. When ``where`` is given,
        only matching rows are deleted, which requires the object to be in
        ``table`` format.

        Parameters
        ----------
        key : str
            Node to remove or delete rows from.
        where : list of Term (or convertible) objects, optional
            Conditions selecting which rows to remove.
        start : int, optional
            Row number to start selection.
        stop : int, optional
            Row number to stop selection.

        Returns
        -------
        int or None
            Number of rows removed (or ``None`` if the object is not a Table).

        Raises
        ------
        KeyError
            If ``key`` is not a valid store.

        See Also
        --------
        HDFStore.append : Append data to an existing table.
        HDFStore.put : Store an object in the file.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data", df)  # doctest: +SKIP
        >>> store.remove("data")  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        where = _ensure_term(where, scope_level=1)
        try:
            s = self.get_storer(key)
        except KeyError:
            # the key is not a valid store, re-raising KeyError
            raise
        except AssertionError:
            # surface any assertion errors for e.g. debugging
            raise
        except Exception as err:
            # In tests we get here with ClosedFileError, TypeError, and
            #  _table_mod.NoSuchNodeError.  TODO: Catch only these?

            if where is not None:
                raise ValueError(
                    "trying to remove a node with a non-None where clause!"
                ) from err

            # we are actually trying to remove a node (with children)
            node = self.get_node(key)
            if node is not None:
                node._f_remove(recursive=True)
                return None

        # remove the node
        if com.all_none(where, start, stop):
            s.group._f_remove(recursive=True)  # pyrefly: ignore[unbound-name]
            return None

        # delete from the table
        if not s.is_table:  # pyrefly: ignore[unbound-name]
            raise ValueError("can only remove with where on objects written as tables")
        return s.delete(where=where, start=start, stop=stop)

    def append(
        self,
        key: str,
        value: DataFrame | Series,
        format=None,
        axes=None,
        index: bool | list[str] = True,
        append: bool = True,
        complib=None,
        complevel: int | None = None,
        columns=None,
        min_itemsize: int | dict[str, int] | None = None,
        na_rep: str | None = None,
        chunksize: int | None = None,
        expectedrows=None,
        dropna: bool | lib.NoDefault | None = lib.no_default,
        data_columns: Literal[True] | list[str] | None = None,
        encoding=None,
        errors: str | lib.NoDefault = lib.no_default,
        *,
        encoding_errors: str | lib.NoDefault = lib.no_default,
        nan_rep: str | lib.NoDefault | None = lib.no_default,
    ) -> None:
        """
        Append to Table in file.

        Node must already exist and be Table format.

        Parameters
        ----------
        key : str
            Key of object to append.
        value : {Series, DataFrame}
            Value of object to append.
        format : 'table' is the default
            Format to use when storing object in HDFStore.  Value can be one of:

            ``'table'``
                Table format. Write as a PyTables Table structure which may perform
                worse but allow more flexible operations like searching / selecting
                subsets of the data.
        axes : list, default None
            Single-element list selecting the axis to store as the table's
            indexed (appendable) axis: ``[0]`` for the index (the default) or
            ``[1]`` for the columns. Ignored when appending to an existing
            table, which keeps the axes it was created with.
        index : bool or list of str, default True
            Create PyTables indexes on the table's indexed axis and data
            columns to speed up queries; a list indexes only the named
            columns. The object's index is written regardless.
        append : bool, default True
            Append the input data to the existing.
        complib : {'zlib', 'lzo', 'bzip2', 'blosc'}, default None
            Compression library to use; None disables compression. See the
            ``complib`` parameter of :class:`HDFStore` for the full list of
            supported compressors.
        complevel : int, 0-9, default None
            Specifies a compression level for data.
            A value of 0 or None disables compression.
        columns : default None
            This parameter is currently not accepted, try data_columns.
        min_itemsize : int, dict, or None
            Minimum number of bytes reserved for object columns.
            If int, all columns reserve 'min_itemsize' bytes per stored value.
            If dict, specific columns reserve 'min_itemsize' bytes per stored value.
            Strings are stored as encoded bytes. Since some characters require multiple
            bytes, required size may be larger than string length.
        na_rep : str, optional
            String used on disk to represent missing values in string columns.
            By default a sentinel that collides with no value in the column is
            used, so a literal ``"nan"`` round-trips unchanged; when this is
            passed, a value equal to it is read back as a missing value.
            Only used when the table is created; ignored on later appends,
            which reuse whatever the table already stores.

            .. versionadded:: 3.2.0
        chunksize : int, default 100000
            Number of rows to write in each chunk.
        expectedrows : int
            Expected TOTAL row size of this table.
        dropna : bool, default False, optional
            Do not write an ALL nan row to the store settable
            by the option 'io.hdf.dropna_table'.

            .. deprecated:: 3.1.0
                The ``dropna`` keyword is deprecated and will be removed in a
                future version. Use :meth:`DataFrame.dropna` before writing
                instead.

        data_columns : list of columns, or True, default None
            List of columns to create as indexed data columns for on-disk
            queries, or True to use all columns. By default only the axes
            of the object are indexed. See `querying HDFStore with data columns
            <https://pandas.pydata.org/docs/user_guide/io.html#query-via-data-columns>`__.
        encoding : default None
            Provide an encoding for str.
        errors : str, default 'strict'
            The error handling scheme to use for encoding errors.
            The default is 'strict' meaning that encoding errors raise a
            UnicodeEncodeError.  Other possible values are 'ignore', 'replace' and
            'xmlcharrefreplace' as well as any other name registered with
            codecs.register_error that can handle UnicodeEncodeErrors.

            .. deprecated:: 3.2.0
               Use ``encoding_errors`` instead.
        encoding_errors : str, default 'strict'
            The error handling scheme to use for encoding errors.
            See the errors argument for :func:`open` for a full list
            of options.

            .. versionadded:: 3.2.0
        nan_rep : str, optional
            Alias of ``na_rep``.

            .. deprecated:: 3.2.0
                Use ``na_rep`` instead.

        See Also
        --------
        HDFStore.append_to_multiple : Append to multiple tables.

        Notes
        -----
        Does *not* check if data being appended overlaps with existing
        data in the table, so be careful

        Appending an empty ``DataFrame`` or ``Series`` is a no-op: nothing is
        written for ``key`` and a ``UserWarning`` is emitted.

        Examples
        --------
        >>> df1 = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data", df1, format="table")  # doctest: +SKIP
        >>> df2 = pd.DataFrame([[5, 6], [7, 8]], columns=["A", "B"])
        >>> store.append("data", df2)  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
           A  B
        0  1  2
        1  3  4
        0  5  6
        1  7  8
        """
        if columns is not None:
            raise TypeError(
                "columns is not a supported keyword in append, try data_columns"
            )
        encoding_errors = resolve_deprecated_errors(
            errors, encoding_errors, "HDFStore.append"
        )

        na_rep = _resolve_na_rep(na_rep, nan_rep)
        if dropna is not lib.no_default:
            warnings.warn(
                "The 'dropna' keyword in HDFStore.append is deprecated and "
                "will be removed in a future version. Use DataFrame.dropna "
                "before writing instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )
            dropna = bool(dropna) if dropna is not None else False  # pyrefly: ignore[unnecessary-type-conversion]
        else:
            dropna = False
        if format is None:
            format = config["io"]["hdf"]["default_format"] or "table"
        format = self._validate_format(format)
        self._write_to_group(
            key,
            value,
            format=format,
            axes=axes,
            index=index,
            append=append,
            complib=complib,
            complevel=complevel,
            min_itemsize=min_itemsize,
            nan_rep=na_rep,
            chunksize=chunksize,
            expectedrows=expectedrows,
            dropna=dropna,
            data_columns=data_columns,
            encoding=encoding,
            errors=encoding_errors,
        )

    def append_to_multiple(
        self,
        d: dict[str, Any],
        value,
        selector,
        data_columns=None,
        axes=None,
        dropna: bool | lib.NoDefault = lib.no_default,
        **kwargs,
    ) -> None:
        """
        Append to multiple tables.

        Splits ``value`` column-wise according to ``d`` and appends each
        slice to the corresponding table. The ``selector`` table is the one
        you query against; its columns are made data_columns so they can be
        used in ``where`` clauses.

        Parameters
        ----------
        d : dict
            Mapping of table_name to table_columns. ``None`` is acceptable as
            the values for one node (that table will get all the remaining
            columns).
        value : DataFrame or Series
            Pandas object to split across the tables.
        selector : str
            Designates the indexable table; all of its columns will be made
            data_columns unless ``data_columns`` is passed, in which case
            those are used.
        data_columns : list of str or True, optional
            Columns to create as data columns, or ``True`` to use all columns.
        axes : default None
            This parameter is currently not accepted.
        dropna : bool, default False
            If ``True``, drop rows from all tables if any single row in each
            table has all NaN.

            .. deprecated:: 3.1.0
                The ``dropna`` keyword is deprecated and will be removed in a
                future version. Use :meth:`DataFrame.dropna` before writing
                instead.
        **kwargs
            Additional keyword arguments forwarded to :meth:`HDFStore.append`.

        See Also
        --------
        HDFStore.append : Append to a single table.
        HDFStore.select_as_multiple : Read from multiple tables with a
            single ``where``.

        Examples
        --------
        >>> df = pd.DataFrame({"A": [1, 2], "B": [3, 4], "C": [5, 6]})  # doctest: +SKIP
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.append_to_multiple(
        ...     {"t1": ["A", "B"], "t2": None}, df, selector="t1"
        ... )  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        if axes is not None:
            raise TypeError(
                "axes is currently not accepted as a parameter to append_to_multiple; "
                "you can create the tables independently instead"
            )

        if not isinstance(d, dict):
            raise ValueError(
                "append_to_multiple must have a dictionary specified as the "
                "way to split the value"
            )

        if selector not in d:
            raise ValueError(
                "append_to_multiple requires a selector that is in passed dict"
            )

        # figure out the splitting axis (the non_index_axis)
        axis = next(iter(set(range(value.ndim)) - set(_AXES_MAP[type(value)])))

        # figure out how to split the value
        remain_key = None
        remain_values: list[Hashable] = []
        for k, v in d.items():
            if v is None:
                if remain_key is not None:
                    raise ValueError(
                        "append_to_multiple can only have one value in d that is None"
                    )
                remain_key = k
            else:
                remain_values.extend(v)
        if remain_key is not None:
            ordered = value.axes[axis]
            ordd = ordered.difference(Index(remain_values))
            ordd = sorted(ordered.get_indexer(ordd))
            d[remain_key] = ordered.take(ordd)

        # data_columns
        if data_columns is None:
            data_columns = d[selector]

        # ensure rows are synchronized across the tables
        if dropna is not lib.no_default:
            warnings.warn(
                "The 'dropna' keyword in HDFStore.append_to_multiple is "
                "deprecated and will be removed in a future version. Use "
                "DataFrame.dropna before writing instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )
        else:
            dropna = False
        if dropna:
            idxs = (value[cols].dropna(how="all").index for cols in d.values())
            valid_index = next(idxs)
            for index in idxs:
                valid_index = valid_index.intersection(index)
            value = value.loc[valid_index]

        min_itemsize = kwargs.pop("min_itemsize", None)

        # append
        for k, v in d.items():
            dc = data_columns if k == selector else None

            # compute the val
            val = value.reindex(v, axis=axis)

            filtered = (
                {key: value for (key, value) in min_itemsize.items() if key in v}
                if min_itemsize is not None
                else None
            )
            self.append(k, val, data_columns=dc, min_itemsize=filtered, **kwargs)

    def create_table_index(
        self,
        key: str,
        columns=None,
        optlevel: int | None = None,
        kind: str | None = None,
    ) -> None:
        """
        Create a pytables index on the table.

        Indexes are automatically created on indexable axes and
        ``data_columns`` during ``append``/``put`` when ``index=True``
        (the default). This method lets you add or rebuild indexes after
        the fact, which is **highly encouraged** because it greatly speeds
        up ``select`` calls that filter on the indexed dimension.

        Parameters
        ----------
        key : str
            Object stored in the file to index.
        columns : None, bool, or listlike[str]
            Indicate which columns to create an index on.

            * False : Do not create any indexes.
            * True : Create indexes on all columns.
            * None : Create indexes on all columns.
            * listlike : Create indexes on the given columns.

        optlevel : int or None, default None
            Optimization level, if None, pytables defaults to 6.
        kind : str or None, default None
            Kind of index, if None, pytables defaults to "medium".

        Raises
        ------
        TypeError
            If the node is not a table.

        See Also
        --------
        HDFStore.append : Append data to an existing table; columns are
            indexed automatically by default.
        HDFStore.select : Filter on indexed columns for fast retrieval.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.append(  # doctest: +SKIP
        ...     "data", df, format="table", index=False, data_columns=["A"]
        ... )
        >>> store.create_table_index("data", columns=["A"])  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        # version requirements
        _tables()
        s = self.get_storer(key)
        if s is None:
            return

        if not isinstance(s, Table):
            raise TypeError("cannot create table index on a Fixed format store")
        s.create_index(columns=columns, optlevel=optlevel, kind=kind)

    def groups(self) -> list[Node]:
        """
        Return a list of all the top-level nodes.

        Each node returned is not a pandas storage object.

        Returns
        -------
        list
            List of objects.

        See Also
        --------
        HDFStore.get_node : Returns the node with the key.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data", df)  # doctest: +SKIP
        >>> print(store.groups())  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        [/data (Group) ''
          children := ['axis0' (Array), 'axis1' (Array), 'block0_values' (Array),
          'block0_items' (Array)]]
        """
        _tables()
        self._check_if_open()
        assert self._handle is not None  # for mypy
        assert _table_mod is not None  # for mypy
        return [
            g
            for g in self._handle.walk_groups()
            if (
                not isinstance(g, _table_mod.link.Link)
                and (
                    getattr(g._v_attrs, "pandas_type", None)
                    or getattr(g, "table", None)
                    or (isinstance(g, _table_mod.table.Table) and g._v_name != "table")
                )
            )
        ]

    def walk(self, where: str = "/") -> Iterator[tuple[str, list[str], list[str]]]:
        """
        Walk the pytables group hierarchy for pandas objects.

        This generator will yield the group path, subgroups and pandas object
        names for each group.

        Any non-pandas PyTables objects that are not a group will be ignored.

        The `where` group itself is listed first (preorder), then each of its
        child groups (following an alphanumerical order) is also traversed,
        following the same procedure.

        Parameters
        ----------
        where : str, default "/"
            Group where to start walking.

        Yields
        ------
        path : str
            Full path to a group (without trailing '/').
        groups : list
            Names (strings) of the groups contained in `path`.
        leaves : list
            Names (strings) of the pandas objects contained in `path`.

        See Also
        --------
        HDFStore.info : Prints detailed information on the store.

        Examples
        --------
        >>> df1 = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data", df1, format="table")  # doctest: +SKIP
        >>> df2 = pd.DataFrame([[5, 6], [7, 8]], columns=["A", "B"])
        >>> store.append("data", df2)  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        >>> for group in store.walk():  # doctest: +SKIP
        ...     print(group)  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        _tables()
        self._check_if_open()
        assert self._handle is not None  # for mypy
        assert _table_mod is not None  # for mypy

        for g in self._handle.walk_groups(where):
            if getattr(g._v_attrs, "pandas_type", None) is not None:
                continue

            groups = []
            leaves = []
            for child in g._v_children.values():
                pandas_type = getattr(child._v_attrs, "pandas_type", None)
                if pandas_type is None:
                    if isinstance(child, _table_mod.group.Group):
                        groups.append(child._v_name)
                else:
                    leaves.append(child._v_name)

            yield (g._v_pathname.rstrip("/"), groups, leaves)  # pyrefly: ignore[missing-attribute]

    def get_node(self, key: str) -> Node | None:
        """return the node with the key or None if it does not exist"""
        self._check_if_open()
        if not key.startswith("/"):
            key = "/" + key

        assert self._handle is not None
        assert _table_mod is not None  # for mypy
        try:
            node = self._handle.get_node(self.root, key)
        except _table_mod.exceptions.NoSuchNodeError:
            return None

        assert isinstance(node, _table_mod.Node), type(node)
        return node  # pyrefly: ignore[no-any-return-explicit]

    def get_storer(self, key: str) -> GenericFixed | Table:
        """
        Return the storer object for a key.

        The storer is the low-level wrapper around the stored pandas object.
        It exposes implementation details such as ``nrows`` (the row count
        on disk) and ``table`` (the underlying PyTables ``Table``), which
        can be useful for inspecting a store without loading its data.

        Parameters
        ----------
        key : str
            Object stored in the file.

        Returns
        -------
        GenericFixed or Table
            The storer wrapping the stored object. ``Table`` instances expose
            attributes such as ``nrows`` and ``table``.

        Raises
        ------
        KeyError
            If ``key`` is not in the file.

        See Also
        --------
        HDFStore.get : Read the stored object back into pandas.
        HDFStore.info : Print a summary of the store's contents.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.append("data", df, format="table")  # doctest: +SKIP
        >>> store.get_storer("data").nrows  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        group = self.get_node(key)
        if group is None:
            raise KeyError(f"No object named {key} in the file")

        s = self._create_storer(group)
        s.infer_axes()
        return s

    def copy(
        self,
        file,
        mode: str = "w",
        propindexes: bool = True,
        keys=None,
        complib=None,
        complevel: int | None = None,
        fletcher32: bool = False,
        overwrite: bool = True,
    ) -> HDFStore:
        """
        Copy the existing store to a new file, updating in place.

        Each object stored in the current ``HDFStore`` is read and re-written
        to the destination file, which can be useful for repacking (to
        reclaim space after deletes), changing compression options, or
        cloning a subset of keys.

        Parameters
        ----------
        file : str or path-like
            Destination file to write to.
        mode : str, default 'w'
            File mode for the destination, see :class:`HDFStore`.
        propindexes : bool, default True
            Restore indexes in copied file.
        keys : list, optional
            List of keys to include in the copy (defaults to all).
        complib : str, optional
            Compression library, see :class:`HDFStore`.
        complevel : int, optional
            Compression level, see :class:`HDFStore`.
        fletcher32 : bool, default False
            Whether to use the Fletcher32 checksum, see :class:`HDFStore`.
        overwrite : bool, default True
            Whether to overwrite (remove and replace) existing nodes in the
            new store.

        Returns
        -------
        HDFStore
            Open file handle of the new store.

        See Also
        --------
        HDFStore.put : Write an object to the store.
        HDFStore.append : Append to an existing table.

        Examples
        --------
        >>> df = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data", df)  # doctest: +SKIP
        >>> new_store = store.copy("store_copy.h5")  # doctest: +SKIP
        >>> new_store.close()  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        """
        new_store = HDFStore(
            file, mode=mode, complib=complib, complevel=complevel, fletcher32=fletcher32
        )
        if keys is None:
            keys = list(self.keys())
        if not isinstance(keys, (tuple, list)):
            keys = [keys]
        for k in keys:
            s = self.get_storer(k)
            if s is not None:
                if k in new_store:
                    if overwrite:
                        new_store.remove(k)

                data = self.select(k)
                if isinstance(s, Table):
                    index: bool | list[str] = False
                    if propindexes:
                        index = [a.name for a in s.axes if a.is_indexed]
                    new_store.append(
                        k,
                        data,  # pyrefly: ignore[bad-argument-type]
                        index=index,
                        data_columns=getattr(s, "data_columns", None),
                        encoding=s.encoding,
                    )
                else:
                    new_store.put(k, data, encoding=s.encoding, track_times=False)  # pyrefly: ignore[bad-argument-type]

        return new_store

    def info(self) -> str:
        """
        Print detailed information on the store.

        The information includes the file path, class name, and a listing
        of all stored object keys with their types and shapes.

        Returns
        -------
        str
            A String containing the python pandas class name, filepath to the HDF5
            file and all the object keys along with their respective dataframe shapes.

        See Also
        --------
        HDFStore.get_storer : Returns the storer object for a key.

        Examples
        --------
        >>> df1 = pd.DataFrame([[1, 2], [3, 4]], columns=["A", "B"])
        >>> df2 = pd.DataFrame([[5, 6], [7, 8]], columns=["C", "D"])
        >>> store = pd.HDFStore("store.h5", "w")  # doctest: +SKIP
        >>> store.put("data1", df1)  # doctest: +SKIP
        >>> store.put("data2", df2)  # doctest: +SKIP
        >>> print(store.info())  # doctest: +SKIP
        >>> store.close()  # doctest: +SKIP
        <class 'pandas.io.pytables.HDFStore'>
        File path: store.h5
        /data1            frame        (shape->[2,2])
        /data2            frame        (shape->[2,2])
        """
        path = pprint_thing(self._path)
        output = f"{type(self)}\nFile path: {path}\n"

        if self.is_open:
            lkeys = sorted(self.keys())
            if lkeys:
                keys = []
                values = []

                for k in lkeys:
                    try:
                        s = self.get_storer(k)
                        if s is not None:
                            keys.append(pprint_thing(s.pathname or k))
                            values.append(pprint_thing(s or "invalid_HDFStore node"))
                    except AssertionError:
                        # surface any assertion errors for e.g. debugging
                        raise
                    except Exception as detail:
                        keys.append(k)
                        dstr = pprint_thing(detail)
                        values.append(f"[invalid_HDFStore node: {dstr}]")

                output += adjoin(12, keys, values)
            else:
                output += "Empty"
        else:
            output += "File is CLOSED"

        return output

    # ------------------------------------------------------------------------
    # private methods

    def _check_if_open(self) -> None:
        if not self.is_open:
            raise ClosedFileError(f"{self._path} file is not open!")

    def _validate_format(self, format: str) -> str:
        """validate / deprecate formats"""
        # validate
        try:
            format = _FORMAT_MAP[format.lower()]
        except KeyError as err:
            raise TypeError(f"invalid HDFStore format specified [{format}]") from err

        return format

    def _create_storer(
        self,
        group,
        format=None,
        value: DataFrame | Series | None = None,
        encoding: str = "UTF-8",
        errors: str = "strict",
    ) -> GenericFixed | Table:
        """return a suitable class to operate"""
        cls: type[GenericFixed | Table]

        if value is not None and not isinstance(value, (Series, DataFrame)):
            raise TypeError("value must be None, Series, or DataFrame")

        pt = getattr(group._v_attrs, "pandas_type", None)
        tt = getattr(group._v_attrs, "table_type", None)

        # infer the pt from the passed value
        if pt is None:
            if value is None:
                _tables()
                assert _table_mod is not None  # for mypy
                if getattr(group, "table", None) or isinstance(
                    group, _table_mod.table.Table
                ):
                    pt = "frame_table"
                    tt = "generic_table"
                else:
                    raise TypeError(
                        "cannot create a storer if the object is not existing "
                        "nor a value are passed"
                    )
            else:
                if isinstance(value, Series):
                    pt = "series"
                else:
                    pt = "frame"

                # we are actually a table
                if format == "table":
                    pt += "_table"

        # a storer node
        if "table" not in pt:
            _STORER_MAP = {"series": SeriesFixed, "frame": FrameFixed}
            try:
                cls = _STORER_MAP[pt]
            except KeyError as err:
                raise TypeError(
                    f"cannot properly create the storer for: [_STORER_MAP] [group->"
                    f"{group},value->{type(value)},format->{format}"
                ) from err
            return cls(self, group, encoding=encoding, errors=errors)

        # existing node (and must be a table)
        if tt is None:
            # if we are a writer, determine the tt
            if value is not None:
                if pt == "series_table":
                    index = getattr(value, "index", None)
                    if index is not None:
                        if index.nlevels == 1:
                            tt = "appendable_series"
                        elif index.nlevels > 1:
                            tt = "appendable_multiseries"
                elif pt == "frame_table":
                    index = getattr(value, "index", None)
                    if index is not None:
                        if index.nlevels == 1:
                            tt = "appendable_frame"
                        elif index.nlevels > 1:
                            tt = "appendable_multiframe"

        _TABLE_MAP = {
            "generic_table": GenericTable,
            "appendable_series": AppendableSeriesTable,
            "appendable_multiseries": AppendableMultiSeriesTable,
            "appendable_frame": AppendableFrameTable,
            "appendable_multiframe": AppendableMultiFrameTable,
            "worm": WORMTable,
        }
        try:
            cls = _TABLE_MAP[tt]  # type: ignore[index]  # pyrefly: ignore[bad-index]
        except KeyError as err:
            raise TypeError(
                f"cannot properly create the storer for: [_TABLE_MAP] [group->"
                f"{group},value->{type(value)},format->{format}"
            ) from err

        return cls(self, group, encoding=encoding, errors=errors)

    def _write_to_group(
        self,
        key: str,
        value: DataFrame | Series,
        format,
        axes=None,
        index: bool | list[str] = True,
        append: bool = False,
        complib=None,
        complevel: int | None = None,
        fletcher32=None,
        min_itemsize: int | dict[str, int] | None = None,
        chunksize: int | None = None,
        expectedrows=None,
        dropna: bool = False,
        nan_rep=None,
        data_columns=None,
        encoding=None,
        errors: str = "strict",
        track_times: bool = True,
    ) -> None:
        # we don't want to store a table node at all if our object is 0-len
        # as there are no dtypes
        if getattr(value, "empty", None) and (format == "table" or append):
            warnings.warn(
                "Writing an empty DataFrame or Series with format='table' "
                f"or append=True is a no-op; nothing is written for key {key!r}.",
                UserWarning,
                stacklevel=find_stack_level(),
            )
            return

        group = self._identify_group(key, append)

        s = self._create_storer(group, format, value, encoding=encoding, errors=errors)  # pyrefly: ignore[bad-argument-type]
        if append:
            # raise if we are trying to append to a Fixed format,
            #       or a table that exists (and we are putting)
            if not s.is_table or (s.is_table and format == "fixed" and s.is_exists):
                raise ValueError(
                    f"Can only append to Tables; the write for key {key!r} "
                    "uses the 'fixed' format. Pass format='table'; if a "
                    "'fixed'-format object already exists at this key, remove "
                    "or overwrite it first."
                )
            if not s.is_exists:
                s.set_object_info()
        else:
            s.set_object_info()

        if not s.is_table and complib:
            raise ValueError("Compression not supported on Fixed format stores")

        # write the object
        s.write(
            obj=value,
            axes=axes,
            append=append,
            complib=complib,
            complevel=complevel,
            fletcher32=fletcher32,
            min_itemsize=min_itemsize,
            chunksize=chunksize,
            expectedrows=expectedrows,
            dropna=dropna,
            nan_rep=nan_rep,
            data_columns=data_columns,
            track_times=track_times,
        )

        if isinstance(s, Table) and index:
            s.create_index(columns=index)

    def _read_group(self, group: Node):
        s = self._create_storer(group)
        s.infer_axes()
        return s.read()

    def _identify_group(self, key: str, append: bool) -> Node:
        """Identify HDF5 group based on key, delete/create group if needed."""
        group = self.get_node(key)

        # we make this assertion for mypy; the get_node call will already
        # have raised if this is incorrect
        assert self._handle is not None

        # remove the node if we are not appending
        if group is not None and not append:
            assert _table_mod is not None  # for mypy
            children = list(group._v_children.values())  # pyrefly: ignore[missing-attribute]
            # a "meta" subgroup of a stored object holds its metadata (e.g.
            # categories for table-format categoricals), not a nested key
            is_stored_object = getattr(group._v_attrs, "pandas_type", None) is not None
            nested_keys = [
                child
                for child in children
                if isinstance(child, _table_mod.group.Group)
                and not (is_stored_object and child._v_name == "meta")
            ]
            if nested_keys:
                # GH#17267: the group has child keys nested underneath it, so a
                # recursive removal would silently delete them.  Remove only the
                # nodes of the object stored at this key and reset its
                # attributes, leaving the nested keys intact.
                for child in children:
                    if child not in nested_keys:
                        self._handle.remove_node(child, recursive=True)
                for attr_name in group._v_attrs._f_list("user"):
                    delattr(group._v_attrs, attr_name)
            else:
                self._handle.remove_node(group, recursive=True)
                group = None

        if group is None:
            group = self._create_nodes_and_group(key)

        return group

    def _create_nodes_and_group(self, key: str) -> Node:
        """Create nodes from key and return group name."""
        # assertion for mypy
        assert self._handle is not None

        paths = key.split("/")
        # recursively create the groups
        path = "/"
        for p in paths:
            if not len(p):
                continue
            new_path = path
            if not path.endswith("/"):
                new_path += "/"
            new_path += p
            group = self.get_node(new_path)
            if group is None:
                group = self._handle.create_group(path, p)
            path = new_path
        return group  # pyrefly: ignore[unbound-name]


class TableIterator:
    """
    Define the iteration interface on a table

    Parameters
    ----------
    store : HDFStore
    s     : the referred storer
    func  : the function to execute the query
    where : the where of the query
    nrows : the rows to iterate on
    start : the passed start value (default is None)
    stop  : the passed stop value (default is None)
    iterator : bool, default False
        Whether to use the default iterator.
    chunksize : the passed chunking value (default is 100000)
    auto_close : bool, default False
        Whether to automatically close the store at the end of iteration.
    """

    chunksize: int | None
    store: HDFStore
    s: GenericFixed | Table

    def __init__(
        self,
        store: HDFStore,
        s: GenericFixed | Table,
        func,
        where,
        nrows,
        start=None,
        stop=None,
        iterator: bool = False,
        chunksize: int | None = None,
        auto_close: bool = False,
    ) -> None:
        self.store = store
        self.s = s
        self.func = func
        self.where = where

        # set start/stop if they are not set if we are a table
        if self.s.is_table:
            if nrows is None:
                nrows = 0
            start, stop = _resolve_row_window(start, stop, nrows)

        self.nrows = nrows
        self.start = start
        self.stop = stop

        self.coordinates = None
        self._called_get_result = False
        if iterator or chunksize is not None:
            if chunksize is None:
                chunksize = 100000
            self.chunksize = int(chunksize)  # pyrefly: ignore[unnecessary-type-conversion]
        else:
            self.chunksize = None

        self.auto_close = auto_close

    def __iter__(self) -> Iterator[Any]:
        # iterate
        if not self._called_get_result:
            raise ValueError("Cannot iterate until get_result is called.")
        if self.coordinates is None:
            current, end = self.start, self.stop
        else:
            # the coordinates are already limited to rows in [start, stop), so
            # walk them by position rather than by row number (GH#71278)
            current, end = 0, len(self.coordinates)
        while current < end:  # pyrefly: ignore[unsupported-operation]
            stop = min(current + self.chunksize, end)  # pyrefly: ignore[bad-specialization, unsupported-operation]
            if self.coordinates is None:
                # no `where` filter: iterate by (start, stop) directly so we
                # don't materialize an np.arange(0, nrows) coordinate array,
                # which can exhaust memory on very large tables (GH#15937)
                value = self.func(current, stop, None)
            else:
                value = self.func(None, None, self.coordinates[current:stop])
            current = stop
            if value is None or not len(value):
                continue

            yield value

        self.close()

    def close(self) -> None:
        if self.auto_close:
            self.store.close()

    def get_result(self, coordinates: bool = False):
        #  return the actual iterator
        self._called_get_result = True
        if self.chunksize is not None:
            if not isinstance(self.s, Table):
                raise TypeError("can only use an iterator or chunksize on a table")

            if self.where is not None:
                # read_coordinates raises a clear NotImplementedError if the
                #  where is a column projection (e.g. "columns=['A']") rather
                #  than a row filter (GH#12953).
                self.coordinates = self.s.read_coordinates(
                    where=self.where, start=self.start, stop=self.stop
                )

            return self

        # if specified read via coordinates (necessary for multiple selections
        # so each table reads the same row set). Skip when self.where is None
        # since every row would be selected anyway, and a coordinate-based read
        # is much slower than a sequential read (GH#26771).
        if coordinates and self.where is not None:
            if not isinstance(self.s, Table):
                raise TypeError("can only read_coordinates on a table")
            where = self.s.read_coordinates(
                where=self.where, start=self.start, stop=self.stop
            )
        else:
            where = self.where

        # directly return the result
        results = self.func(self.start, self.stop, where)
        self.close()
        return results


class IndexCol:
    """
    an index column description class

    Parameters
    ----------
    axis   : axis which I reference
    values : the ndarray like converted values
    kind   : a string description of this type
    typ    : the pytables type
    pos    : the position in the pytables

    """

    is_an_indexable: bool = True
    is_data_indexable: bool = True
    # GH#9604: set on a DataCol whose missing values use the sentinel in
    # ``nan_rep`` rather than a table-wide one (an old file, or a table written
    # with an explicit nan_rep).
    uses_col_nan_rep: bool = False
    _info_fields = ["freq", "tz", "index_name", "ordered"]

    def __init__(
        self,
        name: str,
        values=None,
        kind=None,
        typ=None,
        cname: str | None = None,
        axis=None,
        pos=None,
        freq=None,
        tz=None,
        index_name=None,
        ordered=None,
        table=None,
        meta=None,
        metadata=None,
        nan_rep=None,
    ) -> None:
        if not isinstance(name, str):
            raise ValueError("`name` must be a str.")

        self.values = values
        self.kind = kind
        self.typ = typ
        self.name = name
        self.cname = cname or name
        self.axis = axis
        self.pos = pos
        self.freq = freq
        self.tz = tz
        self.index_name = index_name
        self.ordered = ordered
        self.table = table
        self.meta = meta
        self.metadata = metadata
        # GH#9604: the sentinel used on write to encode this column's missing
        # values (None when it had none).
        self.nan_rep = nan_rep

        if pos is not None:
            self.set_pos(pos)

        # These are ensured as long as the passed arguments match the
        #  constructor annotations.
        assert isinstance(self.name, str)
        assert isinstance(self.cname, str)

    @property
    def itemsize(self) -> int:
        # Assumes self.typ has already been initialized
        return self.typ.itemsize  # pyrefly: ignore[missing-attribute]

    @property
    def kind_attr(self) -> str:
        return f"{self.name}_kind"

    @property
    def meta_attr(self) -> str:
        return f"{self.name}_meta"

    @property
    def nan_rep_attr(self) -> str:
        return f"{self.name}_nan_rep"

    def set_pos(self, pos: int) -> None:
        """set the position of this column in the Table"""
        self.pos = pos
        if pos is not None and self.typ is not None:
            self.typ._v_pos = pos

    def __repr__(self) -> str:
        temp = tuple(
            map(pprint_thing, (self.name, self.cname, self.axis, self.pos, self.kind))
        )
        return ",".join(
            [
                f"{key}->{value}"
                for key, value in zip(
                    ["name", "cname", "axis", "pos", "kind"], temp, strict=True
                )
            ]
        )

    def __eq__(self, other: object) -> bool:
        """compare 2 col items"""
        return all(
            getattr(self, a, None) == getattr(other, a, None)
            for a in ["name", "cname", "axis", "pos"]
        )

    def __ne__(self, other) -> bool:
        return not self.__eq__(other)

    @property
    def is_indexed(self) -> bool:
        """return whether I am an indexed column"""
        if not hasattr(self.table, "cols"):
            # e.g. if infer hasn't been called yet, self.table will be None.
            return False
        return getattr(self.table.cols, self.cname).is_indexed  # pyrefly: ignore[no-any-return-explicit]

    def convert(
        self, values: np.ndarray, nan_rep, encoding: str, errors: str
    ) -> tuple[np.ndarray, np.ndarray] | tuple[Index, Index]:
        """
        Convert the data from this selection to the appropriate pandas type.
        """
        assert isinstance(values, np.ndarray), type(values)

        # values is a recarray
        if values.dtype.fields is not None:
            # Copy, otherwise values will be a view
            # preventing the original recarry from being free'ed
            values = values[self.cname].copy()

        if self.meta == "category":
            # GH#33909, GH#16118: reconstruct a CategoricalIndex from the
            # stored integer codes and the categories saved as metadata.
            categories = self.metadata
            codes = values.ravel()

            # Mirror DataCol.convert's NaN-category handling so a
            # CategoricalIndex round-trips through format="table". GH#65576
            if categories is None:
                # Zero-category (all-NaN) case: PyTables cannot store an
                # empty metadata array, so it round-trips as None.
                categories = Index([], dtype=np.float64)
            else:
                mask = isna(categories)
                if mask.any():
                    # A category decodes to NaN when it equaled the nan_rep
                    # string on write; drop NaN categories and remap the
                    # codes so from_codes does not reject a null category.
                    remap = np.full(len(categories), -1, dtype=codes.dtype)
                    remap[~mask] = np.arange((~mask).sum(), dtype=codes.dtype)
                    categories = categories[~mask]
                    codes = np.where(codes < 0, codes, remap[codes])

            cat = Categorical.from_codes(
                codes,
                categories=categories,
                ordered=bool(self.ordered),
                validate=False,
            )
            cat_index = CategoricalIndex._simple_new(cat, name=self.index_name)
            return cat_index, cat_index

        val_kind = self.kind
        # GH#9604: self.nan_rep (set from the persisted per-index sentinel) lets
        # a string Index restore missing values while leaving a literal "nan".
        values = _maybe_convert(values, val_kind, encoding, errors, self.nan_rep)  # pyrefly: ignore[bad-argument-type]
        kwargs = {}
        kwargs["name"] = self.index_name

        if val_kind == "string" and using_string_dtype():
            # GH#9604: an all-missing string Index -- or an all-missing
            #  slice/chunk of one -- cannot be inferred back to str, which
            #  would make the index dtype depend on which rows were read.
            kwargs["dtype"] = "str"

        if self.freq is not None:
            kwargs["freq"] = self.freq

        factory: type[Index | DatetimeIndex | TimedeltaIndex] = Index
        if lib.is_np_dtype(values.dtype, "M") or isinstance(
            values.dtype, DatetimeTZDtype
        ):
            factory = DatetimeIndex
        elif val_kind.startswith("timedelta64"):  # pyrefly: ignore[missing-attribute]
            # GH#21466 timedelta values are stored as i8; restore the original
            #  m8[unit] view so we round-trip to TimedeltaIndex (and not to
            #  PeriodIndex/Index via the i8 branches below).
            if val_kind == "timedelta64":
                # legacy file: written before we stored timedelta64 resolution
                values = values.view("m8[ns]")
            else:
                values = values.view(val_kind)  # pyrefly: ignore[no-matching-overload]
            factory = TimedeltaIndex
        elif values.dtype == "i8" and "freq" in kwargs:
            # PeriodIndex data is stored as i8
            # error: Incompatible types in assignment (expression has type
            # "Callable[[Any, KwArg(Any)], PeriodIndex]", variable has type
            # "Union[Type[Index], Type[DatetimeIndex]]")
            factory = lambda x, **kwds: PeriodIndex.from_ordinals(  # type: ignore[assignment]  # pyrefly: ignore[bad-assignment]
                x, freq=kwds.get("freq", None)
            )._rename(kwds["name"])

        # making an Index instance could throw a number of different errors
        try:
            new_pd_index = factory(values, **kwargs)  # pyrefly: ignore[bad-argument-type]
        except UnicodeEncodeError as err:
            if (
                errors == "surrogatepass"
                and using_string_dtype()
                and str(err).endswith("surrogates not allowed")
                and HAS_PYARROW
            ):
                kwargs["dtype"] = StringDtype(storage="python", na_value=np.nan)
                new_pd_index = factory(values, **kwargs)  # pyrefly: ignore[bad-argument-type]
            else:
                raise
        except ValueError:
            # if the output freq is different that what we recorded,
            # it should be None (see also 'doc example part 2')
            if "freq" in kwargs:
                kwargs["freq"] = None
            new_pd_index = factory(values, **kwargs)  # pyrefly: ignore[bad-argument-type]

        final_pd_index: Index
        if self.tz is not None and isinstance(new_pd_index, DatetimeIndex):
            final_pd_index = new_pd_index.tz_localize("UTC").tz_convert(self.tz)
        else:
            final_pd_index = new_pd_index
        return final_pd_index, final_pd_index

    def take_data(self):
        """return the values"""
        return self.values

    @property
    def attrs(self):
        return self.table._v_attrs  # pyrefly: ignore[missing-attribute]

    @property
    def description(self):
        return self.table.description  # pyrefly: ignore[missing-attribute]

    @property
    def col(self):
        """return my current col description"""
        return getattr(self.description, self.cname, None)

    @property
    def cvalues(self):
        """return my cython values"""
        return self.values

    def __iter__(self) -> Iterator[Any]:
        return iter(self.values)  # pyrefly: ignore[no-matching-overload]

    def maybe_set_size(self, min_itemsize=None) -> None:
        """
        maybe set a string col itemsize:
            min_itemsize can be an integer or a dict with this columns name
            with an integer size
        """
        if self.kind == "string":
            if isinstance(min_itemsize, dict):
                min_itemsize = min_itemsize.get(self.name)

            if min_itemsize is not None and self.typ.itemsize < min_itemsize:  # pyrefly: ignore[missing-attribute]
                self.typ = _tables().StringCol(itemsize=min_itemsize, pos=self.pos)

    def validate_names(self) -> None:
        pass

    def validate_and_set(self, handler: AppendableTable, append: bool) -> None:
        self.table = handler.table
        self.validate_col()
        self.validate_attr(append)
        self.validate_metadata(handler)
        self.write_metadata(handler)
        self.set_attr()

    def validate_col(self, itemsize=None):
        """validate this column: return the compared against itemsize"""
        # validate this column for string truncation (or reset to the max size)
        if self.kind == "string":
            c = self.col
            if c is not None:
                if itemsize is None:
                    itemsize = self.itemsize
                if c.itemsize < itemsize:
                    raise ValueError(
                        f"Trying to store a string with len [{itemsize}] in "
                        f"[{self.cname}] column but\nthis column has a limit of "
                        f"[{c.itemsize}]!\nConsider using min_itemsize to "
                        "preset the sizes on these columns"
                    )
                return c.itemsize

        return None

    def validate_attr(self, append: bool) -> None:
        # check for backwards incompatibility
        if append:
            existing_kind = getattr(self.attrs, self.kind_attr, None)
            if existing_kind is None:
                # brand new table, nothing to be incompatible with
                return
            if existing_kind != self.kind:
                raise TypeError(
                    f"incompatible kind in col [{existing_kind} - {self.kind}]"
                )
            existing_meta = getattr(self.attrs, self.meta_attr, None)
            if existing_meta != self.meta:
                # A CategoricalIndex stores its codes, so both sides are kind
                # "integer" and the check above passes; without this the append
                # silently reinterprets codes as labels or vice versa. GH#65576
                if self.meta == "category":
                    raise TypeError(
                        "cannot append a categorical index to a non-categorical index"
                    )
                raise TypeError(
                    "cannot append a non-categorical index to a categorical index"
                )

    def update_info(self, info) -> None:
        """
        set/update the info for this indexable with the key/value
        if there is a conflict raise/warn as needed
        """
        for key in self._info_fields:
            value = getattr(self, key, None)
            idx = info.setdefault(self.name, {})

            existing_value = idx.get(key)
            if key in idx and value is not None and existing_value != value:
                # frequency/name just warn
                if key in ["freq", "index_name"]:
                    ws = attribute_conflict_doc % (key, existing_value, value)
                    warnings.warn(
                        ws, AttributeConflictWarning, stacklevel=find_stack_level()
                    )

                    # reset
                    idx[key] = None
                    setattr(self, key, None)

                else:
                    raise ValueError(
                        f"invalid info for [{self.name}] for [{key}], "
                        f"existing_value [{existing_value}] conflicts with "
                        f"new value [{value}]"
                    )
            elif value is not None or existing_value is not None:
                idx[key] = value

    def set_info(self, info) -> None:
        """set my state from the passed info"""
        idx = info.get(self.name)
        if idx is not None:
            self.__dict__.update(idx)

    def set_attr(self) -> None:
        """set the kind for this column"""
        _set_attr_if_changed(self.attrs, self.kind_attr, self.kind)
        if self.meta is not None:
            # Persist meta="category" so an all-NaN CategoricalIndex, whose
            # empty categories cannot be written as metadata, still round-trips
            # as categorical rather than as raw integer codes. GH#65576
            _set_attr_if_changed(self.attrs, self.meta_attr, self.meta)
        if self.kind == "string":
            # GH#9604: the NaN sentinel, empty when the index has no missing
            # value, so that its absence marks an older file. Table.indexables
            # reads it back through _read_index_nan_rep.
            _set_attr_if_changed(self.attrs, self.nan_rep_attr, self.nan_rep or "")

    def validate_metadata(self, handler: AppendableTable) -> None:
        """validate that kind=category does not change the categories"""
        if self.meta == "category":
            new_metadata = self.metadata
            cur_metadata = handler.read_metadata(self.cname)
            if (
                new_metadata is not None
                and cur_metadata is not None
                and not array_equivalent(new_metadata, cur_metadata, strict_nan=True)  # pyrefly: ignore[bad-argument-type]
            ):
                raise ValueError(
                    "cannot append a categorical with different categories "
                    "to the existing; align with `cat.set_categories(...)` "
                    "or pre-merge with `pd.api.types.union_categoricals` "
                    "before writing"
                )

    def write_metadata(self, handler: AppendableTable) -> None:
        """set the meta data"""
        if self.metadata is not None:
            handler.write_metadata(self.cname, self.metadata)


class GenericIndexCol(IndexCol):
    """an index which is not represented in the data of the table"""

    @property
    def is_indexed(self) -> bool:
        return False

    def convert(
        self, values: np.ndarray, nan_rep, encoding: str, errors: str
    ) -> tuple[Index, Index]:
        """
        Convert the data from this selection to the appropriate pandas type.

        Parameters
        ----------
        values : np.ndarray
        nan_rep : str
        encoding : str
        errors : str
        """
        assert isinstance(values, np.ndarray), type(values)

        index = RangeIndex(len(values))
        return index, index

    def set_attr(self) -> None:
        pass


class DataCol(IndexCol):
    """
    a data holding column, by definition this is not indexable

    Parameters
    ----------
    data   : the actual data
    cname  : the column name in the table to hold the data (typically
                values)
    meta   : a string description of the metadata
    metadata : the actual metadata
    """

    is_an_indexable = False
    is_data_indexable = False
    _info_fields = ["tz", "ordered"]

    def __init__(
        self,
        name: str,
        values=None,
        kind=None,
        typ=None,
        cname: str | None = None,
        pos=None,
        tz=None,
        ordered=None,
        table=None,
        meta=None,
        metadata=None,
        dtype: DtypeArg | None = None,
        data=None,
    ) -> None:
        super().__init__(
            name=name,
            values=values,
            kind=kind,
            typ=typ,
            pos=pos,
            cname=cname,
            tz=tz,
            ordered=ordered,
            table=table,
            meta=meta,
            metadata=metadata,
        )
        self.dtype = dtype
        self.data = data

    @property
    def dtype_attr(self) -> str:
        return f"{self.name}_dtype"

    def __repr__(self) -> str:
        temp = tuple(
            map(
                pprint_thing, (self.name, self.cname, self.dtype, self.kind, self.shape)
            )
        )
        return ",".join(
            [
                f"{key}->{value}"
                for key, value in zip(
                    ["name", "cname", "dtype", "kind", "shape"], temp, strict=True
                )
            ]
        )

    def __eq__(self, other: object) -> bool:
        """compare 2 col items"""
        return all(
            getattr(self, a, None) == getattr(other, a, None)
            for a in ["name", "cname", "dtype", "pos"]
        )

    def set_data(self, data: ArrayLike) -> None:
        assert data is not None
        assert self.dtype is None

        data, dtype_name = _get_data_and_dtype_name(data)

        self.data = data
        self.dtype = dtype_name
        self.kind = _dtype_to_kind(dtype_name)

    def take_data(self):
        """return the data"""
        return self.data

    @classmethod
    def _get_atom(cls, values: ArrayLike) -> Col:
        """
        Get an appropriately typed and shaped pytables.Col object for values.
        """
        dtype = values.dtype
        # GH#26144, GH#38305, GH#42070. CategoricalDtype/DatetimeTZDtype have
        # working code paths below; PeriodDtype is handled in a separate effort.
        if isinstance(dtype, ExtensionDtype) and not isinstance(
            dtype, (CategoricalDtype, DatetimeTZDtype, PeriodDtype)
        ):
            raise NotImplementedError(
                f"Cannot store a column with dtype {dtype} in an HDF5 file. "
                "HDFStore supports NumPy dtypes, datetime64 with timezone, "
                "categorical, and string extension types."
            )
        itemsize = dtype.itemsize

        shape = values.shape
        if values.ndim == 1:
            # EA, use block shape pretending it is 2D
            # TODO(EA2D): not necessary with 2D EAs
            shape = (1, values.size)

        if isinstance(values, Categorical):
            codes = values.codes
            atom = cls.get_atom_data(shape, kind=codes.dtype.name)
        elif lib.is_np_dtype(dtype, "M") or isinstance(dtype, DatetimeTZDtype):
            atom = cls.get_atom_datetime64(shape)
        elif lib.is_np_dtype(dtype, "m"):
            atom = cls.get_atom_timedelta64(shape)
        elif is_complex_dtype(dtype):
            atom = _tables().ComplexCol(itemsize=itemsize, shape=shape[0])
        elif is_string_dtype(dtype):
            atom = cls.get_atom_string(shape, itemsize)
        else:
            atom = cls.get_atom_data(shape, kind=dtype.name)

        return atom

    @classmethod
    def get_atom_string(cls, shape, itemsize):
        return _tables().StringCol(itemsize=itemsize, shape=shape[0])

    @classmethod
    def get_atom_coltype(cls, kind: str) -> type[Col]:
        """return the PyTables column class for this column"""
        if kind.startswith("uint"):
            k4 = kind[4:]
            col_name = f"UInt{k4}Col"
        elif kind.startswith("period"):
            # we store as integer
            col_name = "Int64Col"
        else:
            kcap = kind.capitalize()
            col_name = f"{kcap}Col"

        return getattr(_tables(), col_name)  # pyrefly: ignore[no-any-return-explicit]

    @classmethod
    def get_atom_data(cls, shape, kind: str) -> Col:
        return cls.get_atom_coltype(kind=kind)(shape=shape[0])

    @classmethod
    def get_atom_datetime64(cls, shape):
        return _tables().Int64Col(shape=shape[0])

    @classmethod
    def get_atom_timedelta64(cls, shape):
        return _tables().Int64Col(shape=shape[0])

    @property
    def shape(self):
        return getattr(self.data, "shape", None)

    @property
    def cvalues(self):
        """return my cython values"""
        return self.data

    def validate_attr(self, append) -> None:
        """validate that we have the same order as the existing & same dtype"""
        if append:
            existing_fields = getattr(self.attrs, self.kind_attr, None)
            if existing_fields is not None and existing_fields != list(self.values):  # pyrefly: ignore[bad-argument-type]
                raise ValueError("appended items do not match existing items in table!")

            existing_dtype = getattr(self.attrs, self.dtype_attr, None)
            if existing_dtype is not None and existing_dtype != self.dtype:
                raise ValueError(
                    "appended items dtype do not match existing items dtype in table!"
                )

    def convert(self, values: np.ndarray, nan_rep, encoding: str, errors: str):  # pyrefly: ignore[bad-override]
        """
        Convert the data from this selection to the appropriate pandas type.

        Parameters
        ----------
        values : np.ndarray
        nan_rep :
        encoding : str
        errors : str

        Returns
        -------
        index : listlike to become an Index
        data : ndarraylike to become a column
        """
        assert isinstance(values, np.ndarray), type(values)

        # values is a recarray
        if values.dtype.fields is not None:
            values = values[self.cname]
            if not values.flags["ALIGNED"]:
                # GH#54396 copy to realign; unaligned buffers SIGBUS
                #  on strict-alignment platforms (e.g. 32-bit ARM)
                values = values.copy()

        assert self.typ is not None
        if self.dtype is None:
            # Note: in tests we never have timedelta64 or datetime64,
            #  so the _get_data_and_dtype_name may be unnecessary
            converted, dtype_name = _get_data_and_dtype_name(values)
            kind = _dtype_to_kind(dtype_name)
        else:
            converted = values
            dtype_name = self.dtype
            kind = self.kind

        assert isinstance(converted, np.ndarray)  # for mypy

        # use the meta if needed
        meta = self.meta
        metadata = self.metadata
        ordered = self.ordered
        tz = self.tz

        assert dtype_name is not None
        # convert to the correct dtype
        dtype = dtype_name

        # reverse converts
        if dtype.startswith("datetime64"):  # pyrefly: ignore[missing-attribute]
            # recreate with tz if indicated
            if dtype == "datetime64":
                dtype = "datetime64[ns]"
            converted = _set_tz(converted, tz, dtype)  # pyrefly: ignore[bad-argument-type]

        elif dtype.startswith("timedelta64"):  # pyrefly: ignore[missing-attribute]
            if dtype == "timedelta64":
                # from before we started storing timedelta64 unit
                converted = np.asarray(converted, dtype="m8[ns]")
            else:
                converted = np.asarray(converted, dtype=dtype)  # pyrefly: ignore[no-matching-overload]
        elif dtype.startswith("period"):  # pyrefly: ignore[missing-attribute]
            # GH#41978 PeriodArray values are stored as i8 ordinals; the
            # PyTables atom has shape (1,) per row, so ravel before wrapping.
            pdtype = PeriodDtype.construct_from_string(dtype)  # pyrefly: ignore[bad-argument-type]
            converted = PeriodArray._simple_new(
                np.asarray(converted, dtype="i8").ravel(), dtype=pdtype
            )
        elif dtype == "date":
            try:
                converted = np.asarray(
                    [date.fromordinal(v) for v in converted], dtype=object
                )
            except ValueError:
                converted = np.asarray(
                    [date.fromtimestamp(v) for v in converted], dtype=object
                )

        elif meta == "category":
            # we have a categorical
            categories = metadata
            codes = converted.ravel()

            # if we have stored a NaN in the categories
            # then strip it; in theory we could have BOTH
            # -1s in the codes and nulls :<
            if categories is None:
                # Handle case of NaN-only categorical columns in which case
                # the categories are an empty array; when this is stored,
                # pytables cannot write a zero-len array, so on readback
                # the categories would be None and `read_hdf()` would fail.
                categories = Index([], dtype=np.float64)
            else:
                mask = isna(categories)
                if mask.any():
                    # A category can be NaN if the nan_rep string was itself
                    # a genuine category on write. Drop NaN categories and
                    # remap the codes. GH#21741
                    remap = np.full(len(categories), -1, dtype=codes.dtype)
                    remap[~mask] = np.arange((~mask).sum(), dtype=codes.dtype)
                    categories = categories[~mask]
                    codes = np.where(codes < 0, codes, remap[codes])

            converted = Categorical.from_codes(
                codes, categories=categories, ordered=ordered, validate=False
            )

        else:
            try:
                converted = converted.astype(dtype, copy=False)  # pyrefly: ignore[no-matching-overload]
            except TypeError:
                converted = converted.astype("O", copy=False)

        # convert nans / decode
        if kind == "string":
            if self.uses_col_nan_rep:
                # GH#9604: None when the column had no missing value, in which
                # case a literal "nan" is left untouched
                col_nan_rep = self.nan_rep
            else:
                # the table-wide nan_rep, which the writer defaulted to "nan"
                col_nan_rep = nan_rep if nan_rep is not None else "nan"
            converted = _unconvert_string_array(
                converted,  # pyrefly: ignore[bad-argument-type]
                nan_rep=col_nan_rep,
                encoding=encoding,
                errors=errors,
            )

        return self.values, converted

    def set_attr(self) -> None:
        """set the data for this column"""
        _set_attr_if_changed(self.attrs, self.kind_attr, self.values)
        _set_attr_if_changed(self.attrs, self.meta_attr, self.meta)
        assert self.dtype is not None
        _set_attr_if_changed(self.attrs, self.dtype_attr, self.dtype)
        if self.nan_rep is not None:
            # GH#9604: this column's own NaN sentinel (see convert).
            _set_attr_if_changed(self.attrs, self.nan_rep_attr, self.nan_rep)


class DataIndexableCol(DataCol):
    """represent a data column that can be indexed"""

    is_data_indexable = True

    def validate_names(self) -> None:
        if not is_string_dtype(Index(self.values).dtype):
            # TODO: should the message here be more specifically non-str?
            raise ValueError("cannot have non-object label DataIndexableCol")

    @classmethod
    def get_atom_string(cls, shape, itemsize):
        return _tables().StringCol(itemsize=itemsize)

    @classmethod
    def get_atom_data(cls, shape, kind: str) -> Col:
        return cls.get_atom_coltype(kind=kind)()

    @classmethod
    def get_atom_datetime64(cls, shape):
        return _tables().Int64Col()

    @classmethod
    def get_atom_timedelta64(cls, shape):
        return _tables().Int64Col()


class GenericDataIndexableCol(DataIndexableCol):
    """represent a generic pytables data column"""


class Fixed:
    """
    represent an object in my store
    facilitate read/write of various types of objects
    this is an abstract base class

    Parameters
    ----------
    parent : HDFStore
    group : Node
        The group node where the table resides.
    """

    pandas_kind: str  # pyrefly: ignore[uninitialized-instance-variable]
    format_type: str = "fixed"  # GH#30962 needed by dask
    obj_type: type[DataFrame | Series]  # pyrefly: ignore[uninitialized-instance-variable]
    ndim: int  # pyrefly: ignore[uninitialized-instance-variable]
    parent: HDFStore
    is_table: bool = False

    def __init__(
        self,
        parent: HDFStore,
        group: Node,
        encoding: str | None = "UTF-8",
        errors: str = "strict",
    ) -> None:
        assert isinstance(parent, HDFStore), type(parent)
        assert _table_mod is not None  # needed for mypy
        assert isinstance(group, _table_mod.Node), type(group)
        self.parent = parent
        self.group = group
        self.encoding = _ensure_encoding(encoding)
        self.errors = errors

    @property
    def pandas_type(self):
        return getattr(self.group._v_attrs, "pandas_type", None)

    def __repr__(self) -> str:
        """return a pretty representation of myself"""
        self.infer_axes()
        s = self.shape
        if s is not None:
            if isinstance(s, (list, tuple)):
                jshape = ",".join([pprint_thing(x) for x in s])
                s = f"[{jshape}]"
            return f"{self.pandas_type:12.12} (shape->{s})"  # pyrefly: ignore[invalid-format-spec]
        return self.pandas_type  # pyrefly: ignore[bad-return]

    def set_object_info(self) -> None:
        """set my pandas type"""
        self.attrs.pandas_type = str(self.pandas_kind)  # pyrefly: ignore[unnecessary-type-conversion]

    def copy(self) -> Fixed:
        new_self = copy.copy(self)
        return new_self

    @property
    def shape(self):
        return self.nrows

    @property
    def pathname(self):
        return self.group._v_pathname

    @property
    def _handle(self):
        return self.parent._handle

    @property
    def _filters(self):
        return self.parent._filters

    @property
    def _complevel(self) -> int:
        return self.parent._complevel

    @property
    def _fletcher32(self) -> bool:
        return self.parent._fletcher32

    @property
    def attrs(self):
        return self.group._v_attrs

    def set_attrs(self) -> None:
        """set our object attributes"""

    def get_attrs(self) -> None:
        """get our object attributes"""

    @property
    def storable(self):
        """return my storable"""
        return self.group

    @property
    def is_exists(self) -> bool:
        return False

    @property
    def nrows(self):
        return getattr(self.storable, "nrows", None)

    def validate(self, other) -> Literal[True] | None:
        """validate against an existing storable"""
        if other is None:
            return None
        return True

    def infer_axes(self) -> bool:
        """
        infer the axes of my storer
        return a boolean indicating if we have a valid storer or not
        """
        s = self.storable
        if s is None:
            return False
        self.get_attrs()
        return True

    def read(
        self,
        where=None,
        columns=None,
        start: int | None = None,
        stop: int | None = None,
    ) -> Series | DataFrame:
        raise NotImplementedError(
            "cannot read on an abstract storer: subclasses should implement"
        )

    def write(self, obj, **kwargs) -> None:
        raise NotImplementedError(
            "cannot write on an abstract storer: subclasses should implement"
        )

    def delete(
        self, where=None, start: int | None = None, stop: int | None = None
    ) -> int | None:
        """
        support fully deleting the node in its entirety (only) - where
        specification must be None
        """
        if com.all_none(where, start, stop):
            self._handle.remove_node(self.group, recursive=True)  # pyrefly: ignore[missing-attribute]
            return None

        raise TypeError("cannot delete on an abstract storer")


class GenericFixed(Fixed):
    """a generified fixed version"""

    _index_type_map = {DatetimeIndex: "datetime", PeriodIndex: "period"}
    _reverse_index_map = {v: k for k, v in _index_type_map.items()}
    attributes: list[str] = []

    # indexer helpers
    def _class_to_alias(self, cls) -> str:
        return self._index_type_map.get(cls, "")

    def _alias_to_class(self, alias):
        if isinstance(alias, type):  # pragma: no cover
            # compat: for a short period of time master stored types
            return alias
        return self._reverse_index_map.get(alias, Index)

    def _get_index_factory(self, attrs):
        index_class = self._alias_to_class(getattr(attrs, "index_class", ""))

        factory: Callable[..., Index]

        kwargs = {}
        if index_class == DatetimeIndex:

            def f(values, freq=None, tz=None):
                # data are already in UTC, localize and convert if tz present
                dta = DatetimeArray._simple_new(values.values, dtype=values.dtype)
                result = DatetimeIndex._simple_new(dta, name=None)
                result._freq = freq
                if tz is not None:
                    result = result.tz_localize("UTC").tz_convert(tz)
                return result

            factory = f
        elif index_class == PeriodIndex:

            def f(values, freq=None, tz=None):
                dtype = PeriodDtype(freq)
                parr = PeriodArray._simple_new(values, dtype=dtype)
                return PeriodIndex._simple_new(parr, name=None)

            factory = f
        else:
            factory = index_class
            kwargs["copy"] = False

        if "freq" in attrs and attrs["freq"] is not None:
            # GH#33186 old versions of pandas wrote a freq=None attr on every
            # index, including non-datetimelike ones; only a non-None freq is
            # meaningful (and only a TimedeltaIndex reaches here as plain Index).
            freq_attr = attrs["freq"]
            if isinstance(freq_attr, bytes):
                # GH#35917: HDF5 files written by old (Python 2) pandas
                #  stored freq as a Python 2 pickle byte-string, which
                #  pytables can't unpickle in Python 3. The original
                #  freq is unrecoverable, so drop it. The index data
                #  itself is unaffected; users can manually reassign
                #  via `df.index.freq = df.index.inferred_freq`.
                warnings.warn(
                    "Could not decode freq attribute on stored index; "
                    "the file was likely written by an older pandas "
                    "version. Setting freq=None.",
                    stacklevel=find_stack_level(),
                )
                freq_attr = None
            kwargs["freq"] = freq_attr
            if index_class is Index:
                # DTI/PI would be gotten by _alias_to_class
                factory = TimedeltaIndex

        if "tz" in attrs:
            kwargs["tz"] = attrs["tz"]
            assert index_class is DatetimeIndex  # just checking

        return factory, kwargs

    def validate_read(self, columns, where) -> None:
        """
        raise if any keywords are passed which are not-None
        """
        if columns is not None:
            raise TypeError(
                "cannot pass a column specification when reading "
                "a Fixed format store. this store must be selected in its entirety"
            )
        if where is not None:
            raise TypeError(
                "cannot pass a where specification when reading "
                "from a Fixed format store. this store must be selected in its entirety"
            )

    @property
    def is_exists(self) -> bool:
        return True

    def set_attrs(self) -> None:
        """set our object attributes"""
        self.attrs.encoding = self.encoding
        self.attrs.errors = self.errors

    def get_attrs(self) -> None:
        """retrieve our attributes"""
        self.encoding = _ensure_encoding(getattr(self.attrs, "encoding", None))
        self.errors = getattr(self.attrs, "errors", "strict")
        for n in self.attributes:
            setattr(self, n, getattr(self.attrs, n, None))

    def write(self, obj, **kwargs) -> None:
        self.set_attrs()

    def read_array(self, key: str, start: int | None = None, stop: int | None = None):
        """read an array for the specified node (off of group"""
        import tables

        node = getattr(self.group, key)
        attrs = node._v_attrs

        transposed = getattr(attrs, "transposed", False)

        if isinstance(node, tables.VLArray):
            ret = node[0][start:stop]
            dtype = getattr(attrs, "value_type", None)
            if dtype is not None:
                ret = pd_array(ret, dtype=dtype)
        else:
            dtype = getattr(attrs, "value_type", None)
            shape = getattr(attrs, "shape", None)

            if shape is not None:
                # length 0 axis
                ret = np.empty(shape, dtype=dtype)
            else:
                ret = node[start:stop]

            if dtype and dtype.startswith("datetime64"):
                # reconstruct a timezone if indicated
                if dtype == "datetime64":
                    dtype = "datetime64[ns]"
                tz = getattr(attrs, "tz", None)
                ret = _set_tz(ret, tz, dtype)

            elif dtype and dtype.startswith("timedelta64"):
                if dtype == "timedelta64":
                    # This was written back before we started writing
                    # timedelta64 units
                    ret = np.asarray(ret, dtype="m8[ns]")
                else:
                    ret = np.asarray(ret, dtype=dtype)

            elif dtype and dtype.startswith("period"):
                pdtype = PeriodDtype.construct_from_string(dtype)
                ret = PeriodArray._simple_new(np.asarray(ret, dtype="i8"), dtype=pdtype)

        if transposed:
            return ret.T  # pyrefly: ignore[missing-attribute]
        else:
            return ret

    def read_index(
        self, key: str, start: int | None = None, stop: int | None = None
    ) -> Index:
        variety = getattr(self.attrs, f"{key}_variety")

        if variety == "multi":
            return self.read_multi_index(key, start=start, stop=stop)
        elif variety == "regular":
            node = getattr(self.group, key)
            index = self.read_index_node(node, start=start, stop=stop)
            return index
        else:  # pragma: no cover
            raise TypeError(f"unrecognized index variety: {variety}")

    def write_index(self, key: str, index: Index) -> None:
        if isinstance(index, MultiIndex):
            setattr(self.attrs, f"{key}_variety", "multi")
            self.write_multi_index(key, index)
        elif isinstance(index, CategoricalIndex):
            # GH#33909: round-trip a CategoricalIndex by storing its integer
            # codes at this key and the categories at a sibling node. This
            # also avoids _convert_index, which has no fixed-format support
            # for the "category" dtype.
            setattr(self.attrs, f"{key}_variety", "regular")
            cat = index._values
            self.write_array(key, np.asarray(cat.codes))
            self.write_index(f"{key}_categories", Index(cat.categories))
            node = getattr(self.group, key)
            node._v_attrs.kind = "category"
            node._v_attrs.name = index.name
            node._v_attrs.ordered = bool(cat.ordered)
        else:
            setattr(self.attrs, f"{key}_variety", "regular")
            converted = _convert_index("index", index, self.encoding, self.errors)

            self.write_array(key, converted.values)  # pyrefly: ignore[bad-argument-type]

            node = getattr(self.group, key)
            node._v_attrs.kind = converted.kind
            node._v_attrs.name = index.name

            if converted.kind == "string":
                # GH#9604: the NaN sentinel, as in IndexCol.set_attr
                node._v_attrs.nan_rep = converted.nan_rep or ""

            if isinstance(index, (DatetimeIndex, PeriodIndex)):
                node._v_attrs.index_class = self._class_to_alias(type(index))

            if isinstance(index, (DatetimeIndex, PeriodIndex, TimedeltaIndex)):
                node._v_attrs.freq = index.freq

            if isinstance(index, DatetimeIndex) and index.tz is not None:
                node._v_attrs.tz = _get_tz(index.tz)

    def write_multi_index(self, key: str, index: MultiIndex) -> None:
        setattr(self.attrs, f"{key}_nlevels", index.nlevels)

        for i, (lev, level_codes, name) in enumerate(
            zip(index.levels, index.codes, index.names, strict=True)
        ):
            # write the level
            if isinstance(lev.dtype, ExtensionDtype) and not isinstance(
                lev.dtype, StringDtype
            ):
                raise NotImplementedError(
                    "Saving a MultiIndex with an extension dtype is not supported."
                )
            level_key = f"{key}_level{i}"
            conv_level = _convert_index(level_key, lev, self.encoding, self.errors)
            self.write_array(level_key, conv_level.values)  # pyrefly: ignore[bad-argument-type]
            node = getattr(self.group, level_key)
            node._v_attrs.kind = conv_level.kind
            node._v_attrs.name = name

            if conv_level.kind == "string":
                # GH#9604: the NaN sentinel, as in IndexCol.set_attr
                node._v_attrs.nan_rep = conv_level.nan_rep or ""

            # write the name
            setattr(node._v_attrs, f"{key}_name{name}", name)

            # write the labels
            label_key = f"{key}_label{i}"
            self.write_array(label_key, level_codes)

    def read_multi_index(
        self, key: str, start: int | None = None, stop: int | None = None
    ) -> MultiIndex:
        nlevels = getattr(self.attrs, f"{key}_nlevels")

        levels = []
        codes = []
        names: list[Hashable] = []
        for i in range(nlevels):
            level_key = f"{key}_level{i}"
            node = getattr(self.group, level_key)
            # A level holds the unique values, not one entry per row, so it must
            # be read in full; only the codes are sliced by start/stop.
            lev = self.read_index_node(node)
            levels.append(lev)
            names.append(lev.name)

            label_key = f"{key}_label{i}"
            level_codes = self.read_array(label_key, start=start, stop=stop)
            codes.append(level_codes)

        return MultiIndex(
            levels=levels, codes=codes, names=names, verify_integrity=True
        )

    def read_index_node(
        self, node: Node, start: int | None = None, stop: int | None = None
    ) -> Index:
        data = node[start:stop]  # pyrefly: ignore[bad-index]
        # If the index was an empty array write_array_empty() will
        # have written a sentinel. Here we replace it with the original.
        if "shape" in node._v_attrs and np.prod(node._v_attrs.shape) == 0:
            data = np.empty(node._v_attrs.shape, dtype=node._v_attrs.value_type)
        kind = node._v_attrs.kind
        name = None

        if "name" in node._v_attrs:
            name = _ensure_str(node._v_attrs.name)

        if kind == "category":
            # GH#33909: reconstruct CategoricalIndex from sliced codes plus
            # categories saved at a sibling node by write_index.
            categories = self.read_index(f"{node._v_name}_categories")
            ordered = bool(getattr(node._v_attrs, "ordered", False))
            cat = Categorical.from_codes(
                data, categories=categories, ordered=ordered, validate=False
            )
            return CategoricalIndex._simple_new(cat, name=name)

        attrs = node._v_attrs
        factory, kwargs = self._get_index_factory(attrs)

        nan_rep = _read_index_nan_rep(attrs) if kind == "string" else None

        if kind == "string" and using_string_dtype():
            # GH#9604: once the sentinel is substituted back to NaN, dtype
            #  inference can only recover str if some non-missing string
            #  survives, so an all-missing index would silently degrade to
            #  object. Pin the dtype the values were written with instead.
            kwargs["dtype"] = "str"  # pyrefly: ignore[unsupported-operation]

        if kind in ("date", "object"):
            index = factory(
                _unconvert_index(
                    data, kind, encoding=self.encoding, errors=self.errors
                ),
                dtype=object,
                **kwargs,
            )
        else:
            try:
                index = factory(
                    _unconvert_index(
                        data,
                        kind,
                        encoding=self.encoding,
                        errors=self.errors,
                        nan_rep=nan_rep,
                    ),
                    **kwargs,
                )
            except UnicodeEncodeError as err:
                if (
                    self.errors == "surrogatepass"
                    and using_string_dtype()
                    and str(err).endswith("surrogates not allowed")
                    and HAS_PYARROW
                ):
                    kwargs["dtype"] = StringDtype(storage="python", na_value=np.nan)  # pyrefly: ignore[unsupported-operation]
                    index = factory(
                        _unconvert_index(
                            data,
                            kind,
                            encoding=self.encoding,
                            errors=self.errors,
                            nan_rep=nan_rep,
                        ),
                        **kwargs,
                    )
                else:
                    raise

        index.name = name

        return index  # pyrefly: ignore[no-any-return-implicit]

    def write_array_empty(self, key: str, value: ArrayLike) -> None:
        """write a 0-len array"""
        # ugly hack for length 0 axes
        arr = np.empty((1,) * value.ndim)
        self._handle.create_array(self.group, key, arr)  # pyrefly: ignore[missing-attribute]
        node = getattr(self.group, key)
        node._v_attrs.value_type = str(value.dtype)
        node._v_attrs.shape = value.shape

    def write_array(
        self, key: str, obj: AnyArrayLike, items: Index | None = None
    ) -> None:
        value = extract_array(obj, extract_numpy=True)

        if key in self.group:
            self._handle.remove_node(self.group, key)  # pyrefly: ignore[missing-attribute]

        # Transform needed to interface with pytables row/col notation
        empty_array = value.size == 0
        transposed = False

        if isinstance(value.dtype, CategoricalDtype):
            raise NotImplementedError(
                "Cannot store a category dtype in an HDF5 dataset that uses format="
                '"fixed". Use format="table".'
            )
        if not empty_array:
            if hasattr(value, "T"):
                # ExtensionArrays (1d) may not have transpose.
                value = value.T
                transposed = True

        if isinstance(value, BaseStringArray):
            # GH#64180: BaseStringArray must use the VLArray path.
            # Atom.from_dtype does not handle ExtensionDtype.
            vlarr = self._handle.create_vlarray(  # pyrefly: ignore[missing-attribute]
                self.group, key, _tables().ObjectAtom(), filters=self._filters
            )
            vlarr.append(value.to_numpy())
            node = getattr(self.group, key)
            node._v_attrs.value_type = str(value.dtype)

        else:
            atom = None
            if self._filters is not None:
                with suppress(ValueError):
                    # get the atom for this datatype
                    atom = _tables().Atom.from_dtype(value.dtype)  # pyrefly: ignore[bad-argument-type]

            if atom is not None:
                # We only get here if self._filters is non-None and
                #  the Atom.from_dtype call succeeded

                # create an empty chunked array and fill it from value
                if not empty_array:
                    ca = self._handle.create_carray(  # pyrefly: ignore[missing-attribute]
                        self.group, key, atom, value.shape, filters=self._filters
                    )
                    ca[:] = value

                else:
                    self.write_array_empty(key, value)  # pyrefly: ignore[bad-argument-type]

            elif value.dtype.type == np.object_:
                # infer the type, warn if we have a non-string type here
                # (for performance)
                inferred_type = lib.infer_dtype(value, skipna=False)
                if empty_array:
                    pass
                elif inferred_type == "string":
                    pass
                elif config["mode"]["performance_warnings"]:
                    # GH#28460 a single object block may hold several columns;
                    #  only flag the ones that are not plain strings, since a
                    #  string-only column would not warn on its own.
                    if value.ndim == 2 and items is not None:
                        block = cast("np.ndarray", value)
                        mask = [
                            not lib.is_string_array(block[:, j], skipna=False)
                            for j in range(block.shape[1])
                        ]
                        items = items[mask]
                    ws = performance_doc % (inferred_type, key, items)
                    warnings.warn(ws, PerformanceWarning, stacklevel=find_stack_level())

                vlarr = self._handle.create_vlarray(  # pyrefly: ignore[missing-attribute]
                    self.group, key, _tables().ObjectAtom(), filters=self._filters
                )
                vlarr.append(value)

            elif lib.is_np_dtype(value.dtype, "M"):
                self._handle.create_array(self.group, key, value.view("i8"))  # pyrefly: ignore[missing-attribute]
                getattr(self.group, key)._v_attrs.value_type = str(value.dtype)
            elif isinstance(value.dtype, DatetimeTZDtype):
                # store as UTC
                # with a zone

                # error: "ExtensionArray" has no attribute "asi8"
                self._handle.create_array(  # pyrefly: ignore[missing-attribute]
                    self.group,
                    key,
                    value.asi8,  # type: ignore[attr-defined]  # pyrefly: ignore[missing-attribute]
                )

                node = getattr(self.group, key)
                # error: "ExtensionArray" has no attribute "tz"
                node._v_attrs.tz = _get_tz(value.tz)  # type: ignore[attr-defined]  # pyrefly: ignore[missing-attribute]
                node._v_attrs.value_type = f"datetime64[{value.dtype.unit}]"
            elif lib.is_np_dtype(value.dtype, "m"):
                self._handle.create_array(self.group, key, value.view("i8"))  # pyrefly: ignore[missing-attribute]
                getattr(self.group, key)._v_attrs.value_type = str(value.dtype)
            elif isinstance(value.dtype, PeriodDtype):
                # GH#41978 store PeriodArray as i8 ordinals + freq attr
                # error: "ExtensionArray" has no attribute "asi8"
                self._handle.create_array(  # pyrefly: ignore[missing-attribute]
                    self.group,
                    key,
                    value.asi8,  # type: ignore[attr-defined]  # pyrefly: ignore[missing-attribute]
                )
                node = getattr(self.group, key)
                node._v_attrs.value_type = str(value.dtype)
            elif empty_array:
                self.write_array_empty(key, value)  # pyrefly: ignore[bad-argument-type]
            else:
                # GH#26144, GH#38305, GH#42070. PeriodDtype intentionally falls
                # through here; it is handled in a separate effort.
                if isinstance(value.dtype, ExtensionDtype) and not isinstance(
                    value.dtype, PeriodDtype
                ):
                    raise NotImplementedError(
                        f"Cannot store a column with dtype {value.dtype} in "
                        'an HDF5 file with format="fixed". HDFStore supports '
                        "NumPy dtypes, datetime64 with timezone, categorical, "
                        "and string extension types."
                    )
                self._handle.create_array(self.group, key, value)  # pyrefly: ignore[missing-attribute]

        getattr(self.group, key)._v_attrs.transposed = transposed


class SeriesFixed(GenericFixed):
    pandas_kind = "series"
    attributes = ["name"]

    name: Hashable  # pyrefly: ignore[uninitialized-instance-variable]

    @property
    def shape(self) -> tuple[int] | None:
        try:
            node = self.group.values
            if "shape" in node._v_attrs:
                # GH#37235 an empty array is stored as a length-1 sentinel
                # (see write_array_empty); the true shape is in this attr.
                return tuple(node._v_attrs.shape)
            return (len(node),)
        except (TypeError, AttributeError):
            return None

    def read(
        self,
        where=None,
        columns=None,
        start: int | None = None,
        stop: int | None = None,
    ) -> Series:
        self.validate_read(columns, where)
        index = self.read_index("index", start=start, stop=stop)
        values = self.read_array("values", start=start, stop=stop)
        try:
            result = Series(values, index=index, name=self.name, copy=False)
        except UnicodeEncodeError as err:
            if (
                self.errors == "surrogatepass"
                and using_string_dtype()
                and str(err).endswith("surrogates not allowed")
                and HAS_PYARROW
            ):
                result = Series(
                    values,
                    index=index,
                    name=self.name,
                    copy=False,
                    dtype=StringDtype(storage="python", na_value=np.nan),
                )
            else:
                raise
        return result

    def write(self, obj, **kwargs) -> None:
        super().write(obj, **kwargs)
        self.write_index("index", obj.index)
        self.write_array("values", obj)
        self.attrs.name = obj.name


class BlockManagerFixed(GenericFixed):
    attributes = ["ndim", "nblocks"]

    nblocks: int  # pyrefly: ignore[uninitialized-instance-variable]

    @property
    def shape(self) -> list[int] | None:
        try:
            ndim = self.ndim

            # items
            items = 0
            for i in range(self.nblocks):
                node = getattr(self.group, f"block{i}_items")
                shape = getattr(node, "shape", None)
                if shape is not None:
                    items += shape[0]

            # data shape
            node = self.group.block0_values
            data_shape: tuple[Any, ...] | None
            if "shape" in node._v_attrs:
                # GH#37235 an empty block is stored un-transposed as a
                # (1,)*ndim sentinel (see write_array_empty), with the true
                # shape in this attr. Reverse it to match the transposed
                # layout used for non-empty blocks.
                data_shape = tuple(reversed(node._v_attrs.shape))
            else:
                data_shape = getattr(node, "shape", None)
            if data_shape is not None:
                shape = list(data_shape[0 : (ndim - 1)])
            else:
                shape = []

            shape.append(items)

            return shape
        except AttributeError:
            return None

    def read(
        self,
        where=None,
        columns=None,
        start: int | None = None,
        stop: int | None = None,
    ) -> DataFrame:
        # start, stop applied to rows, so 0th axis only
        self.validate_read(columns, where)
        select_axis = self.obj_type()._get_block_manager_axis(0)

        axes = []
        for i in range(self.ndim):
            _start, _stop = (start, stop) if i == select_axis else (None, None)
            ax = self.read_index(f"axis{i}", start=_start, stop=_stop)
            axes.append(ax)

        items = axes[0]
        dfs = []

        for i in range(self.nblocks):
            blk_items = self.read_index(f"block{i}_items")
            values = self.read_array(f"block{i}_values", start=_start, stop=_stop)  # pyrefly: ignore[unbound-name]

            columns = items[items.get_indexer(blk_items)]
            arr = values.T
            if isinstance(arr, np.ndarray):
                # DataFrame stores the block as arr.T, so pass a Fortran-ordered
                # arr to get a C-contiguous block (column-major DataFrame), so
                # per-column access is contiguous (GH#22073, GH#60469).
                arr = np.asfortranarray(arr)
            df = DataFrame(arr, columns=columns, index=axes[1], copy=False)
            if (
                using_string_dtype()
                and isinstance(values, np.ndarray)
                and is_string_array(values, skipna=True)
            ):
                df = df.astype(StringDtype(na_value=np.nan))
            dfs.append(df)

        if len(dfs) > 0:
            out = concat(dfs, axis=1)
            return out.reindex(columns=items)

        return DataFrame(columns=axes[0], index=axes[1])

    def write(self, obj, **kwargs) -> None:
        super().write(obj, **kwargs)

        data = obj._mgr
        if not data.is_consolidated():
            data = data.consolidate()

        self.attrs.ndim = data.ndim
        for i, ax in enumerate(data.axes):
            if i == 0 and (not ax.is_unique):
                raise ValueError("Columns index has to be unique for fixed format")
            self.write_index(f"axis{i}", ax)

        # Supporting mixed-type DataFrame objects...nontrivial
        self.attrs.nblocks = len(data.blocks)
        for i, blk in enumerate(data.blocks):
            # I have no idea why, but writing values before items fixed #2299
            blk_items = data.items.take(blk.mgr_locs)
            self.write_array(f"block{i}_values", blk.values, items=blk_items)
            self.write_index(f"block{i}_items", blk_items)


class FrameFixed(BlockManagerFixed):
    pandas_kind = "frame"
    obj_type = DataFrame


class Table(Fixed):
    """
    represent a table:
        facilitate read/write of various types of tables

    Attrs in Table Node
    -------------------
    These are attributes that are store in the main table node, they are
    necessary to recreate these tables when read back in.

    index_axes    : a list of tuples of the (original indexing axis and
        index column)
    non_index_axes: a list of tuples of the (original index axis and
        columns on a non-indexing axis)
    values_axes   : a list of the columns which comprise the data of this
        table
    data_columns  : a list of the columns that we are allowing indexing
        (these become single columns in values_axes)
    nan_rep       : the string to use for nan representations for string
        objects
    levels        : the names of levels
    metadata      : the names of the metadata columns
    """

    pandas_kind = "wide_table"
    format_type: str = "table"  # GH#30962 needed by dask
    table_type: str  # pyrefly: ignore[uninitialized-instance-variable]
    levels: int | list[Hashable] = 1
    is_table = True

    metadata: list[Any]  # pyrefly: ignore[uninitialized-instance-variable]

    def __init__(
        self,
        parent: HDFStore,
        group: Node,
        encoding: str | None = None,
        errors: str = "strict",
        index_axes: list[IndexCol] | None = None,
        non_index_axes: list[tuple[AxisInt, Any]] | None = None,
        values_axes: list[DataCol] | None = None,
        data_columns: list[str] | None = None,
        info: dict[Hashable, Any] | None = None,
        nan_rep=None,
    ) -> None:
        super().__init__(parent, group, encoding=encoding, errors=errors)
        self.index_axes = index_axes or []
        self.non_index_axes = non_index_axes or []
        self.values_axes = values_axes or []
        self.data_columns = data_columns or []
        self.info = info or {}
        self.nan_rep = nan_rep

    @property
    def table_type_short(self) -> str:
        return self.table_type.split("_")[0]

    def __repr__(self) -> str:
        """return a pretty representation of myself"""
        self.infer_axes()
        jdc = ",".join(self.data_columns) if len(self.data_columns) else ""
        dc = f",dc->[{jdc}]"

        jindex_axes = ",".join([a.name for a in self.index_axes])
        return (
            # pyrefly: ignore[invalid-format-spec]
            f"{self.pandas_type:12.12} "
            f"(typ->{self.table_type_short},nrows->{self.nrows},"
            f"ncols->{self.ncols},indexers->[{jindex_axes}]{dc})"
        )

    def __getitem__(self, c: str):
        """return the axis for c"""
        for a in self.axes:
            if c == a.name:
                return a
        return None

    def validate(self, other) -> None:
        """validate against an existing table"""
        if other is None:
            return

        if other.table_type != self.table_type:
            raise TypeError(
                "incompatible table_type with existing "
                f"[{other.table_type} - {self.table_type}]"
            )

        for c in ["index_axes", "non_index_axes", "values_axes"]:
            sv = getattr(self, c, None)
            ov = getattr(other, c, None)
            if sv != ov:
                # show the error for the specific axes
                # Argument 1 to "enumerate" has incompatible type
                # "Optional[Any]"; expected "Iterable[Any]"  [arg-type]
                for i, sax in enumerate(sv):  # type: ignore[arg-type]  # pyrefly: ignore[not-iterable]
                    # Value of type "Optional[Any]" is not indexable  [index]
                    oax = ov[i]  # type: ignore[index]  # pyrefly: ignore[unsupported-operation]
                    if sax != oax:
                        if c == "values_axes" and sax.kind != oax.kind:
                            raise ValueError(
                                f"Cannot serialize the column [{oax.values[0]}] "
                                f"because its data contents are not [{sax.kind}] "
                                f"but [{oax.kind}] object dtype"
                            )
                        raise ValueError(
                            f"invalid combination of [{c}] on appending data "
                            f"[{sax}] vs current table [{oax}]"
                        )

                # should never get here
                raise Exception(
                    f"invalid combination of [{c}] on appending data [{sv}] vs "
                    f"current table [{ov}]"
                )

    @property
    def is_multi_index(self) -> bool:
        """the levels attribute is 1 or a list in the case of a multi-index"""
        return isinstance(self.levels, list)

    def validate_multiindex(
        self, obj: DataFrame | Series
    ) -> tuple[DataFrame, list[Hashable]]:
        """
        validate that we can store the multi-index; reset and return the
        new object
        """
        levels = com.fill_missing_names(obj.index.names)
        if "index" in levels:
            # GH#6208 'index' is reserved as the implicit row-index name
            # in the table format and collides with a level named 'index'.
            raise ValueError(
                "cannot store a MultiIndex with a level named 'index' as a "
                "table; 'index' is reserved for the implicit row index"
            )
        try:
            reset_obj = obj.reset_index()
        except ValueError as err:
            raise ValueError(
                "duplicate names/columns in the multi-index when storing as a table"
            ) from err
        assert isinstance(reset_obj, DataFrame)  # for mypy
        return reset_obj, levels

    @property
    def nrows_expected(self) -> int:
        """based on our axes, compute the expected nrows"""
        return np.prod([i.cvalues.shape[0] for i in self.index_axes])  # pyrefly: ignore[missing-attribute]

    @property
    def is_exists(self) -> bool:
        """has this table been created"""
        return "table" in self.group

    @property
    def storable(self):
        return getattr(self.group, "table", None)

    @property
    def table(self):
        """return the table group (this is my storable)"""
        return self.storable

    @property
    def dtype(self):
        return self.table.dtype  # pyrefly: ignore[missing-attribute]

    @property
    def description(self):
        return self.table.description  # pyrefly: ignore[missing-attribute]

    @property
    def axes(self) -> itertools.chain[IndexCol]:
        return itertools.chain(self.index_axes, self.values_axes)

    @property
    def ncols(self) -> int:
        """the number of total columns in the values axes"""
        return sum(len(a.values) for a in self.values_axes)  # pyrefly: ignore[bad-argument-type]

    @property
    def is_transposed(self) -> bool:
        return False

    @property
    def data_orientation(self) -> tuple[int, ...]:
        """return a tuple of my permutated axes, non_indexable at the front"""
        return tuple(
            itertools.chain(
                [int(a[0]) for a in self.non_index_axes],  # pyrefly: ignore[unnecessary-type-conversion]
                [int(a.axis) for a in self.index_axes],  # pyrefly: ignore[bad-argument-type]
            )
        )

    def queryables(self) -> dict[str, Any]:
        """return a dict of the kinds allowable columns for this object"""
        # mypy doesn't recognize DataFrame._AXIS_NAMES, so we re-write it here
        axis_names = {0: "index", 1: "columns"}

        # compute the values_axes queryables
        d1 = [(a.cname, a) for a in self.index_axes]
        d2 = [(axis_names[axis], None) for axis, values in self.non_index_axes]
        d3 = [
            (v.cname, v) for v in self.values_axes if v.name in set(self.data_columns)
        ]

        return dict(d1 + d2 + d3)

    def index_cols(self) -> list[tuple[Any, Any]]:
        """return a list of my index cols"""
        # Note: each `i.cname` below is assured to be a str.
        return [(i.axis, i.cname) for i in self.index_axes]

    def values_cols(self) -> list[str]:
        """return a list of my values cols"""
        return [i.cname for i in self.values_axes]

    def _get_metadata_path(self, key: str) -> str:
        """return the metadata pathname for this key"""
        group = self.group._v_pathname
        return f"{group}/meta/{key}/meta"

    def write_metadata(self, key: str, values: np.ndarray) -> None:
        """
        Write out a metadata array to the key as a fixed-format Series.

        Parameters
        ----------
        key : str
        values : ndarray
        """
        if len(values) == 0:
            # PyTables cannot store a zero-len array; the read path already
            # treats a missing metadata node as an empty categories Index,
            # so skipping the write is the contract we've relied on.
            return
        self.parent.put(
            self._get_metadata_path(key),
            Series(values, copy=False),
            format="table",
            encoding=self.encoding,
            encoding_errors=self.errors,
            na_rep=self.nan_rep,
            track_times=False,
        )

    def read_metadata(self, key: str):
        """return the meta data array for this key"""
        if getattr(getattr(self.group, "meta", None), key, None) is not None:
            return self.parent.select(self._get_metadata_path(key))
        return None

    def set_attrs(self) -> None:
        """set our table type & indexables"""
        self.attrs.table_type = str(self.table_type)  # pyrefly: ignore[unnecessary-type-conversion]
        self.attrs.index_cols = self.index_cols()
        self.attrs.values_cols = self.values_cols()
        self.attrs.non_index_axes = self.non_index_axes
        self.attrs.data_columns = self.data_columns
        self.attrs.nan_rep = self.nan_rep
        self.attrs.encoding = self.encoding
        self.attrs.errors = self.errors
        self.attrs.levels = self.levels
        # GH#9604: marks that string MultiIndex levels are stored with a
        # per-level NaN sentinel (older files lack it and read back as before).
        # self.levels is the int default 1 for non-MI tables, a list for MI.
        self.attrs.mi_level_nan_rep = isinstance(self.levels, list)
        # GH#9604: every string data column is stored with its own NaN
        # sentinel, superseding mi_level_nan_rep. A caller-supplied nan_rep
        # keeps its documented table-wide meaning, so such a table opts out.
        self.attrs.data_col_nan_rep = self.nan_rep is None
        self.attrs.info = self.info

    def get_attrs(self) -> None:
        """retrieve our attributes"""
        self.non_index_axes = getattr(self.attrs, "non_index_axes", None) or []
        self.data_columns = getattr(self.attrs, "data_columns", None) or []
        self.info = getattr(self.attrs, "info", None) or {}
        self.nan_rep = getattr(self.attrs, "nan_rep", None)
        self.encoding = _ensure_encoding(getattr(self.attrs, "encoding", None))
        self.errors = getattr(self.attrs, "errors", "strict")
        self.levels: list[Hashable] = getattr(self.attrs, "levels", None) or []
        self.index_axes = [a for a in self.indexables if a.is_an_indexable]
        self.values_axes = [a for a in self.indexables if not a.is_an_indexable]  # pyrefly: ignore[bad-assignment]

    def validate_min_itemsize(self, min_itemsize) -> None:
        """
        validate the min_itemsize doesn't contain items that are not in the
        axes this needs data_columns to be defined
        """
        if min_itemsize is None:
            return
        if not isinstance(min_itemsize, dict):
            return

        q = self.queryables()
        for k in min_itemsize:
            # ok, apply generally
            if k == "values":
                continue
            if k not in q:
                raise ValueError(
                    f"min_itemsize has the key [{k}] which is not an axis or "
                    "data_column"
                )

    @cache_readonly
    def indexables(self):
        """create/cache the indexables if they don't exist"""
        _indexables = []

        desc = self.description
        table_attrs = self.table.attrs  # pyrefly: ignore[missing-attribute]
        # GH#9604: levels / the MultiIndex-level marker live on the group attrs
        # (self.attrs), not the table-node attrs used for per-column metadata.
        levels_attr = getattr(self.attrs, "levels", None)
        levels = levels_attr if isinstance(levels_attr, list) else []
        mi_level_marker = getattr(self.attrs, "mi_level_nan_rep", False)
        data_col_marker = getattr(self.attrs, "data_col_nan_rep", False)

        # Note: each of the `name` kwargs below are str, ensured
        #  by the definition in index_cols.
        # index columns
        for i, (axis, name) in enumerate(self.attrs.index_cols):
            atom = getattr(desc, name)
            md = self.read_metadata(name)
            # Prefer the explicit meta attribute (written since GH#65576); it
            # survives even when the categories are empty and no metadata node
            # exists. Fall back to inferring from the metadata node for files
            # written before the attribute was persisted.
            meta = getattr(table_attrs, f"{name}_meta", None)
            if meta is None and md is not None:
                meta = "category"

            kind_attr = f"{name}_kind"
            kind = getattr(table_attrs, kind_attr, None)
            nan_rep = (
                _read_index_nan_rep(table_attrs, f"{name}_nan_rep")
                if kind == "string"
                else None
            )

            index_col = IndexCol(
                name=name,
                axis=axis,
                pos=i,
                kind=kind,
                typ=atom,
                table=self.table,
                meta=meta,
                metadata=md,
                nan_rep=nan_rep,
                ordered=self.info.get(name, {}).get("ordered"),
            )
            _indexables.append(index_col)

        # values columns
        dc = set(self.data_columns)
        base_pos = len(_indexables)

        def f(i, c: str) -> DataCol:
            assert isinstance(c, str)
            klass = DataCol
            if c in dc:
                klass = DataIndexableCol

            atom = getattr(desc, c)

            # TODO: why kind_attr here?
            values = getattr(table_attrs, f"{c}_kind", None)
            dtype = getattr(table_attrs, f"{c}_dtype", None)
            # Argument 1 to "_dtype_to_kind" has incompatible type
            # "Optional[Any]"; expected "str"  [arg-type]
            kind = _dtype_to_kind(dtype)  # type: ignore[arg-type]  # pyrefly: ignore[bad-argument-type]

            md = self.read_metadata(c)
            # TODO: figure out why these two versions of `meta` dont always match.
            #  meta = "category" if md is not None else None
            meta = getattr(table_attrs, f"{c}_meta", None)

            # GH#9604: mi_level_nan_rep predates data_col_nan_rep and covers
            # only the MultiIndex levels, which keep a sentinel even when the
            # caller supplied a nan_rep for the data columns.
            uses_col_nan_rep = data_col_marker or (c in levels and mi_level_marker)
            nan_rep = (
                getattr(table_attrs, f"{c}_nan_rep", None) if uses_col_nan_rep else None
            )

            obj = klass(
                name=c,
                cname=c,
                values=values,
                kind=kind,
                pos=base_pos + i,
                typ=atom,
                table=self.table,
                meta=meta,
                metadata=md,
                dtype=dtype,
                ordered=self.info.get(c, {}).get("ordered"),
            )
            obj.uses_col_nan_rep = uses_col_nan_rep
            obj.nan_rep = nan_rep
            return obj

        # Note: the definition of `values_cols` ensures that each
        #  `c` below is a str.
        _indexables.extend([f(i, c) for i, c in enumerate(self.attrs.values_cols)])

        return _indexables

    def create_index(
        self, columns=None, optlevel=None, kind: str | None = None
    ) -> None:
        """
        Create a pytables index on the specified columns.

        Parameters
        ----------
        columns : None, bool, or listlike[str]
            Indicate which columns to create an index on.

            * False : Do not create any indexes.
            * True : Create indexes on all columns.
            * None : Create indexes on all columns.
            * listlike : Create indexes on the given columns.

        optlevel : int or None, default None
            Optimization level, if None, pytables defaults to 6.
        kind : str or None, default None
            Kind of index, if None, pytables defaults to "medium".

        Raises
        ------
        TypeError if trying to create an index on a complex-type column.

        Notes
        -----
        Cannot index Time64Col or ComplexCol.
        Pytables must be >= 3.0.
        """
        if not self.infer_axes():
            return
        if columns is False:
            return

        # index all indexables and data_columns
        if columns is None or columns is True:
            columns = [a.cname for a in self.axes if a.is_data_indexable]
        if not isinstance(columns, (tuple, list)):
            columns = [columns]

        kw = {}
        if optlevel is not None:
            kw["optlevel"] = optlevel
        if kind is not None:
            kw["kind"] = kind

        table = self.table
        for c in columns:
            v = getattr(table.cols, c, None)  # pyrefly: ignore[missing-attribute]
            if v is not None:
                # remove the index if the kind/optlevel have changed
                if v.is_indexed:
                    index = v.index
                    cur_optlevel = index.optlevel
                    cur_kind = index.kind

                    if kind is not None and cur_kind != kind:
                        v.remove_index()
                    else:
                        kw["kind"] = cur_kind

                    if optlevel is not None and cur_optlevel != optlevel:
                        v.remove_index()
                    else:
                        kw["optlevel"] = cur_optlevel

                # create the index
                if not v.is_indexed:
                    if v.type.startswith("complex"):
                        raise TypeError(
                            "Columns containing complex values can be stored but "
                            "cannot be indexed when using table format. Either use "
                            "fixed format, set index=False, or do not include "
                            "the columns containing complex values to "
                            "data_columns when initializing the table."
                        )
                    v.create_index(**kw)
            elif c in self.non_index_axes[0][1]:
                # GH 28156
                raise AttributeError(
                    f"column {c} is not a data_column.\n"
                    f"In order to read column {c} you must reload the dataframe \n"
                    f"into HDFStore and include {c} with the data_columns argument."
                )

    def _read_axes(
        self, where, start: int | None = None, stop: int | None = None
    ) -> list[tuple[np.ndarray, np.ndarray] | tuple[Index, Index]]:
        """
        Create the axes sniffed from the table.

        Parameters
        ----------
        where : ???
        start : int or None, default None
        stop : int or None, default None

        Returns
        -------
        List[Tuple[index_values, column_values]]
        """
        # create the selection
        selection = Selection(self, where=where, start=start, stop=stop)
        values = selection.select()

        results = []
        # convert the data
        for a in self.axes:
            a.set_info(self.info)
            res = a.convert(
                values,
                nan_rep=self.nan_rep,
                encoding=self.encoding,
                errors=self.errors,
            )
            results.append(res)

        return results

    @classmethod
    def get_object(cls, obj, transposed: bool):
        """return the data for this obj"""
        return obj

    def validate_data_columns(
        self, data_columns, min_itemsize, non_index_axes, index_cnames=()
    ) -> list[Hashable]:
        """
        take the input data_columns and min_itemize and create a data
        columns spec
        """
        if not len(non_index_axes):
            return []

        axis, axis_labels = non_index_axes[0]
        info = self.info.get(axis, {})
        if info.get("type") == "MultiIndex":
            if data_columns:
                raise ValueError(
                    f"cannot use a multi-index on axis [{axis}] with "
                    f"data_columns {data_columns}"
                )
            if isinstance(min_itemsize, dict):
                # GH#12154 'values' sizes every string column and the index
                # cname(s) size the row index; both are legal here. Only
                # per-column keys are unsupported for MultiIndex columns.
                allowed = {"values", *index_cnames}
                mi_keys = [k for k in min_itemsize if k not in allowed]
                if mi_keys:
                    raise ValueError(
                        f"cannot use min_itemsize keys {mi_keys} on axis "
                        f"[{axis}] with a MultiIndex; per-column "
                        "min_itemsize requires data_columns, which are not "
                        "supported with MultiIndex columns. Use "
                        "min_itemsize={'values': N} to apply a single "
                        "min_itemsize across all string columns."
                    )

        # evaluate the passed data_columns, True == use all columns
        # take only valid axis labels
        if data_columns is True:
            data_columns = list(axis_labels)
        elif data_columns is None:
            data_columns = []

        # if min_itemsize is a dict, add the keys (exclude 'values')
        if isinstance(min_itemsize, dict):
            existing_data_columns = set(data_columns)
            data_columns = list(data_columns)  # ensure we do not modify
            data_columns.extend(
                [
                    k
                    for k in min_itemsize.keys()
                    if k != "values" and k not in existing_data_columns
                ]
            )

        # return valid columns in the order of our axis
        return [c for c in data_columns if c in axis_labels]

    def _create_axes(
        self,
        axes,
        obj: DataFrame,
        validate: bool = True,
        nan_rep=None,
        data_columns=None,
        min_itemsize=None,
    ):
        """
        Create and return the axes.

        Parameters
        ----------
        axes: list or None
            The names or numbers of the axes to create.
        obj : DataFrame
            The object to create axes on.
        validate: bool, default True
            Whether to validate the obj against an existing object already written.
        nan_rep :
            A value to use for string column nan_rep.
        data_columns : List[str], True, or None, default None
            Specify the columns that we want to create to allow indexing on.

            * True : Use all available columns.
            * None : Use no columns.
            * List[str] : Use the specified columns.

        min_itemsize: Dict[str, int] or None, default None
            The min itemsize for a column in bytes.
        """
        if not isinstance(obj, DataFrame):
            group = self.group._v_name
            raise TypeError(
                f"cannot properly create the storer for: [group->{group},"
                f"value->{type(obj)}]"
            )

        # set the default axes if needed
        if axes is None:
            axes = [0]

        # map axes to numbers
        axes = [obj._get_axis_number(a) for a in axes]

        # GH#9604: None means no nan_rep was requested, so each string column
        # mints a collision-free sentinel instead. A caller-supplied one keeps
        # its documented table-wide meaning and is persisted, so a later append
        # to the same table keeps it.
        user_nan_rep = nan_rep

        # do we have an existing table (if so, use its axes & data_columns)
        if self.infer_axes():
            table_exists = True
            axes = [a.axis for a in self.index_axes]
            data_columns = list(self.data_columns)
            # an existing table's nan_rep supersedes whatever this append passed
            nan_rep = user_nan_rep = self.nan_rep
            # TODO: do we always have validate=True here?
        else:
            table_exists = False

        new_info = self.info

        assert self.ndim == 2  # with next check, we must have len(axes) == 1
        # currently support on ndim-1 axes
        if len(axes) != self.ndim - 1:
            raise ValueError(
                "currently only support ndim-1 indexers in an AppendableTable"
            )

        # create according to the new data
        new_non_index_axes: list[Any] = []

        # nan_representation
        if nan_rep is None:
            nan_rep = "nan"

        # We construct the non-index-axis first, since that alters new_info
        idx = next(x for x in [0, 1] if x not in axes)

        a = obj.axes[idx]
        # we might be able to change the axes on the appending data if necessary
        append_axis = list(a)
        if table_exists:
            indexer = len(new_non_index_axes)  # i.e. 0
            exist_axis = self.non_index_axes[indexer][1]
            if not array_equivalent(
                np.array(append_axis),
                np.array(exist_axis),
                strict_nan=True,
                dtype_equal=True,
            ):
                # ahah! -> reindex
                if array_equivalent(
                    np.array(sorted(append_axis)),
                    np.array(sorted(exist_axis)),
                    strict_nan=True,
                    dtype_equal=True,
                ):
                    append_axis = exist_axis

        # the non_index_axes info
        info = new_info.setdefault(idx, {})
        info["names"] = list(a.names)
        info["type"] = type(a).__name__

        new_non_index_axes.append((idx, append_axis))

        # Now we can construct our new index axis
        idx = axes[0]
        a = obj.axes[idx]  # pyrefly: ignore[bad-index]
        axis_name = obj._get_axis_name(idx)  # pyrefly: ignore[bad-argument-type]
        # GH#9604: reuse the string-Index NaN sentinel persisted by an earlier
        # append so it is stable across chunks; if none has been persisted yet
        # but this chunk introduces a missing value, choose the sentinel against
        # the values already stored so it cannot collide with them.
        existing_nan_rep = None
        existing_values = None
        if table_exists:
            existing_index_col = self.index_axes[0]
            existing_nan_rep = existing_index_col.nan_rep
            if existing_index_col.kind == "string" and not hasattr(
                self.table.attrs,  # pyrefly: ignore[missing-attribute]
                existing_index_col.nan_rep_attr,
            ):
                # _read_index_nan_rep assumes "nan" is the sentinel of a file
                # written before one was persisted, which only holds if such a
                # value is stored. Without one the column has no sentinel to
                # protect, so a literal "nan" may still be appended to it. Test
                # the raw bytes rather than decoding a possibly large column.
                stored = getattr(self.table.cols, existing_index_col.cname)[:]  # pyrefly: ignore[missing-attribute]
                if not (stored == existing_nan_rep.encode(self.encoding)).any():  # pyrefly: ignore[missing-attribute]
                    existing_nan_rep = None
            if (
                existing_nan_rep is None
                and existing_index_col.kind == "string"
                and np.asarray(a.isna()).any()
            ):
                existing_values = _read_stored_column_values(
                    self.table, existing_index_col.cname, self.encoding, self.errors
                )
        new_index = _convert_index(
            axis_name,
            a,
            self.encoding,
            self.errors,
            existing_nan_rep=existing_nan_rep,
            existing_values=existing_values,
        )
        new_index.axis = idx

        # Because we are always 2D, there is only one new_index, so
        #  we know it will have pos=0
        new_index.set_pos(0)

        if table_exists and new_index.kind == existing_index_col.kind == "integer":  # pyrefly: ignore[unbound-name]
            # A PeriodIndex is stored as its i8 ordinals with kind "integer", so
            # freq is the only thing separating it from a plain integer index.
            # Check it before update_info silently overwrites the stored freq,
            # which would reinterpret the rows already stored. GH#68523
            existing_freq = new_info.get(new_index.name, {}).get("freq")
            if existing_freq != new_index.freq:
                if existing_freq is None:
                    raise TypeError(
                        "cannot append a period index to a non-period index"
                    )
                if new_index.freq is None:
                    raise TypeError(
                        "cannot append a non-period index to a period index"
                    )
                # PeriodDtype's alias ("M"), not the offset's datetime alias
                # ("ME"), which Period itself rejects. Same alias and warning
                # filter as raise_on_incompatible.
                with warnings.catch_warnings():
                    warnings.filterwarnings(
                        "ignore",
                        r"PeriodDtype\[B\] is deprecated",
                        category=FutureWarning,
                    )
                    existing_str = PeriodDtype(existing_freq)._freqstr
                    new_str = PeriodDtype(new_index.freq)._freqstr
                raise TypeError(
                    f"incompatible freq in col [{existing_str} - {new_str}]"
                )

        # tz can only differ within a matching kind; a differing one already
        # gets validate_attr's more specific message.
        if table_exists and new_index.kind == existing_index_col.kind:  # pyrefly: ignore[unbound-name]
            _check_tz_conflict(
                new_index.name,
                new_info.get(new_index.name, {}).get("tz"),
                new_index.tz,
            )

        new_index.update_info(new_info)
        new_index.maybe_set_size(min_itemsize)  # check for column conflicts

        new_index_axes = [new_index]
        j = len(new_index_axes)  # i.e. 1
        assert j == 1

        # reindex by our non_index_axes & compute data_columns
        assert len(new_non_index_axes) == 1
        for a in new_non_index_axes:
            obj = _reindex_axis(obj, a[0], a[1])

        transposed = new_index.axis == 1

        # figure out data_columns and get out blocks
        data_columns = self.validate_data_columns(
            data_columns, min_itemsize, new_non_index_axes, (new_index.cname,)
        )

        if new_index.cname in data_columns:
            # GH#41437 the implicit row index is stored under the reserved
            # cname (typically 'index') and a data column of the same name
            # would collide with it in the table description.
            raise ValueError(
                f"cannot use a column named {new_index.cname!r} as a "
                f"data_column; {new_index.cname!r} is reserved for the "
                "implicit row index"
            )

        frame = self.get_object(obj, transposed)._consolidate()

        blocks, blk_items = self._get_blocks_and_items(
            frame, table_exists, new_non_index_axes, self.values_axes, data_columns
        )

        # add my values
        vaxes = []
        for i, (blk, b_items) in enumerate(zip(blocks, blk_items, strict=True)):
            # shape of the data column are the indexable axes
            klass = DataCol
            name = None

            # we have a data_column
            if data_columns and len(b_items) == 1 and b_items[0] in data_columns:
                klass = DataIndexableCol
                name = b_items[0]
                if not (name is None or isinstance(name, str)):
                    # TODO: should the message here be more specifically non-str?
                    raise ValueError("cannot have non-object label DataIndexableCol")

            # make sure that we match up the existing columns
            # if we have an existing table
            existing_col: DataCol | None

            if table_exists and validate:
                try:
                    existing_col = self.values_axes[i]
                except (IndexError, KeyError) as err:
                    raise ValueError(
                        f"Incompatible appended table [{blocks}]"
                        f"with existing table [{self.values_axes}]"
                    ) from err
            else:
                existing_col = None

            new_name = name or f"values_block_{i}"

            # GH#9604: the read path honors a per-column sentinel only when
            # the table carries the marker attribute, which set_attrs writes at
            # creation and an append cannot add retroactively. So when appending
            # to a table written before the marker existed, keep encoding
            # missing values with the table-wide nan_rep, otherwise the sentinel
            # would be read back as a literal string.
            level_names = self.levels if isinstance(self.levels, list) else []
            is_level = name is not None and name in level_names
            if table_exists:
                uses_col_nan_rep = bool(
                    getattr(self.attrs, "data_col_nan_rep", False)
                ) or (is_level and bool(getattr(self.attrs, "mi_level_nan_rep", False)))
            else:
                # a MultiIndex level is part of the index rather than of the
                # data, so a caller-supplied nan_rep does not govern it
                uses_col_nan_rep = user_nan_rep is None or is_level
            col_nan_rep = None
            if uses_col_nan_rep:
                col_nan_rep = _make_data_col_nan_rep(
                    blk.values,
                    b_items,  # pyrefly: ignore[bad-argument-type]
                    existing_col,
                    self.table,
                    self.encoding,
                    self.errors,
                )
            block_nan_rep = col_nan_rep if col_nan_rep is not None else nan_rep

            data_converted = _maybe_convert_for_string_atom(
                new_name,
                blk.values,
                existing_col=existing_col,
                min_itemsize=min_itemsize,
                nan_rep=block_nan_rep,
                encoding=self.encoding,
                errors=self.errors,
                columns=b_items,  # pyrefly: ignore[bad-argument-type]
            )

            typ = klass._get_atom(data_converted)
            kind = _dtype_to_kind(data_converted.dtype.name)
            tz = None
            if getattr(data_converted, "tz", None) is not None:
                tz = _get_tz(data_converted.tz)

            meta = metadata = ordered = None
            if isinstance(data_converted.dtype, CategoricalDtype):
                ordered = data_converted.ordered  # pyrefly: ignore[missing-attribute]
                meta = "category"
                metadata = np.asarray(data_converted.categories).ravel()  # pyrefly: ignore[missing-attribute]
            elif isinstance(blk.dtype, StringDtype):
                meta = str(blk.dtype)

            data, dtype_name = _get_data_and_dtype_name(data_converted)

            # A new tz-aware data column's kind carries the tz while the
            # stored one's does not, so gate on the dtype actually persisted.
            if existing_col is not None and existing_col.dtype == dtype_name:
                _check_tz_conflict(new_name, new_info.get(new_name, {}).get("tz"), tz)

            col = klass(
                name=new_name,
                cname=new_name,
                values=list(b_items),
                typ=typ,
                pos=j,
                kind=kind,
                tz=tz,
                ordered=ordered,
                meta=meta,
                metadata=metadata,
                dtype=dtype_name,
                data=data,
            )
            col.uses_col_nan_rep = uses_col_nan_rep
            col.nan_rep = col_nan_rep
            col.update_info(new_info)

            vaxes.append(col)

            j += 1

        dcs = [col.name for col in vaxes if col.is_data_indexable]

        new_table = type(self)(
            parent=self.parent,
            group=self.group,
            encoding=self.encoding,
            errors=self.errors,
            index_axes=new_index_axes,
            non_index_axes=new_non_index_axes,
            values_axes=vaxes,
            data_columns=dcs,
            info=new_info,
            nan_rep=user_nan_rep,
        )
        if hasattr(self, "levels"):
            # TODO: get this into constructor, only for appropriate subclass
            new_table.levels = self.levels

        new_table.validate_min_itemsize(min_itemsize)

        if validate and table_exists:
            new_table.validate(self)

        return new_table

    @staticmethod
    def _get_blocks_and_items(
        frame: DataFrame,
        table_exists: bool,
        new_non_index_axes,
        values_axes,
        data_columns,
    ):
        # Helper to clarify non-state-altering parts of _create_axes
        def get_blk_items(mgr):
            return [mgr.items.take(blk.mgr_locs) for blk in mgr.blocks]

        mgr = frame._mgr
        blocks: list[Block] = list(mgr.blocks)
        blk_items: list[Index] = get_blk_items(mgr)

        if len(data_columns):
            # TODO: prove that we only get here with axis == 1?
            #  It is the case in all extant tests, but NOT the case
            #  outside this `if len(data_columns)` check.

            axis, axis_labels = new_non_index_axes[0]
            new_labels = Index(axis_labels).difference(Index(data_columns))
            mgr = frame.reindex(new_labels, axis=axis)._mgr

            blocks = list(mgr.blocks)
            blk_items = get_blk_items(mgr)
            for c in data_columns:
                # This reindex would raise ValueError if we had a duplicate
                #  index, so we can infer that (as long as axis==1) we
                #  get a single column back, so a single block.
                mgr = frame.reindex([c], axis=axis)._mgr
                blocks.extend(mgr.blocks)
                blk_items.extend(get_blk_items(mgr))

        # reorder the blocks in the same order as the existing table if we can
        if table_exists:
            by_items = {
                tuple(b_items.tolist()): (b, b_items)
                for b, b_items in zip(blocks, blk_items, strict=True)
            }
            new_blocks: list[Block] = []
            new_blk_items = []
            for ea in values_axes:
                items = tuple(ea.values)
                try:
                    b, b_items = by_items.pop(items)
                    new_blocks.append(b)
                    new_blk_items.append(b_items)
                except (IndexError, KeyError) as err:
                    jitems = ",".join([pprint_thing(item) for item in items])
                    raise ValueError(
                        f"cannot match existing table structure for [{jitems}] "
                        "on appending data"
                    ) from err
            blocks = new_blocks
            blk_items = new_blk_items

        return blocks, blk_items

    def process_axes(self, obj, selection: Selection, columns=None) -> DataFrame:
        """process axes filters"""
        # make a copy to avoid side effects
        if columns is not None:
            columns = list(columns)

        # make sure to include levels if we have them
        if columns is not None and self.is_multi_index:
            assert isinstance(self.levels, list)  # assured by is_multi_index
            for n in self.levels:
                if n not in columns:
                    columns.insert(0, n)

        # reorder by any non_index_axes & limit to the select columns
        for axis, labels in self.non_index_axes:
            obj = _reindex_axis(obj, axis, labels, columns)

            def process_filter(field, filt, op):
                for axis_name in obj._AXIS_ORDERS:
                    axis_number = obj._get_axis_number(axis_name)
                    axis_values = obj._get_axis(axis_name)
                    assert axis_number is not None

                    # see if the field is the name of an axis
                    if field == axis_name:
                        # if we have a multi-index, then need to include
                        # the levels
                        if self.is_multi_index:
                            filt = filt.union(Index(self.levels))

                        takers = op(axis_values, filt)
                        return obj.loc(axis=axis_number)[takers]

                    # this might be the name of a file IN an axis
                    elif field in axis_values:
                        # we need to filter on this dimension
                        # use the column Series rather than .values so the
                        #  filter respects the column dtype -- .values strips
                        #  tz from a datetimetz column and the isin below then
                        #  matches nothing (GH#12953). This mirrors the
                        #  coordinate path in Selection.select_coords.
                        values = obj[field]
                        filt = ensure_index(filt)

                        # hack until we support reversed dim flags
                        if isinstance(obj, DataFrame):
                            axis_number = 1 - axis_number

                        takers = op(values, filt)
                        return obj.loc(axis=axis_number)[takers]

                raise ValueError(f"cannot find the field [{field}] for filtering!")

        # apply the selection filters (but keep in the same order)
        if selection.filter is not None:
            for field, op, filt in selection.filter.format():
                obj = process_filter(field, filt, op)  # pyrefly: ignore[unbound-name]

        return obj

    def create_description(
        self,
        complib,
        complevel: int | None,
        fletcher32: bool,
        expectedrows: int | None,
    ) -> dict[str, Any]:
        """create the description of the table from the axes & values"""
        # provided expected rows if its passed
        if expectedrows is None:
            expectedrows = max(self.nrows_expected, 10000)

        d = {"name": "table", "expectedrows": expectedrows}

        # description from the axes & values
        d["description"] = {a.cname: a.typ for a in self.axes}  # pyrefly: ignore[bad-assignment]

        if complib:
            if complevel is None:
                complevel = self._complevel or 9
            filters = _tables().Filters(
                complevel=complevel,
                complib=complib,
                fletcher32=fletcher32 or self._fletcher32,
            )
            d["filters"] = filters  # pyrefly: ignore[bad-assignment]
        elif self._filters is not None:
            d["filters"] = self._filters

        return d

    def read_coordinates(
        self, where=None, start: int | None = None, stop: int | None = None
    ):
        """
        select coordinates (row numbers) from a table; return the
        coordinates object
        """
        # infer the data kind
        if not self.infer_axes():
            return False

        if where is not None and self._where_selects_columns(where):
            raise NotImplementedError(
                "selecting columns through the 'where' expression "
                "(e.g. \"columns=['A']\") is a column projection, not a row "
                "filter, so it cannot be read as row coordinates (e.g. with "
                "select_as_coordinates, select_as_multiple, iterator, or "
                "chunksize); use the 'columns' argument of 'select' instead"
            )

        # create the selection
        selection = Selection(self, where=where, start=start, stop=stop)
        coords = selection.select_coords()

        return Index(coords, copy=False)

    def _where_selects_columns(self, where) -> bool:
        """
        Whether ``where`` contains a column selection such as "columns=['A']".

        Such a selection is a column projection rather than a row filter, which
        cannot be applied via row coordinates and so is unsupported on any
        coordinate-based read -- ``iterator``/``chunksize``,
        :meth:`select_as_coordinates`, and :meth:`select_as_multiple`
        (GH#12953); ``read_coordinates`` raises a clear error instead of a
        cryptic ``KeyError``.
        """
        if not self.non_index_axes:
            return False

        selection = Selection(self, where=where)
        if selection.filter is None:
            return False

        # a data-column row filter has a field matching a readable column; a
        # column selection's field is the column-axis name (e.g. "columns")
        data_column_names = {a.name for a in self.axes}
        return any(
            field not in data_column_names
            for field, _op, _filt in selection.filter.format()
        )

    def read_column(
        self,
        column: str,
        where=None,
        start: int | None = None,
        stop: int | None = None,
    ):
        """
        return a single column from the table, generally only indexables
        are interesting
        """
        # infer the data kind
        if not self.infer_axes():
            return False

        if where is not None:
            raise TypeError("read_column does not currently accept a where clause")

        # find the axes
        for a in self.axes:
            if column == a.name:
                if not a.is_data_indexable:
                    raise ValueError(
                        f"column [{column}] can not be extracted individually; "
                        "it is not data indexable"
                    )

                # column must be an indexable or a data column
                c = getattr(self.table.cols, column)  # pyrefly: ignore[missing-attribute]
                a.set_info(self.info)
                col_values = a.convert(
                    c[start:stop],
                    nan_rep=self.nan_rep,
                    encoding=self.encoding,
                    errors=self.errors,
                )
                cvs = col_values[1]
                dtype = getattr(self.table.attrs, f"{column}_meta", None)  # pyrefly: ignore[missing-attribute]
                return Series(cvs, name=column, copy=False, dtype=dtype)

        raise KeyError(f"column [{column}] not found in the table")


class WORMTable(Table):
    """
    a write-once read-many table: this format DOES NOT ALLOW appending to a
    table. writing is a one-time operation the data are stored in a format
    that allows for searching the data on disk
    """

    table_type = "worm"

    def read(
        self,
        where=None,
        columns=None,
        start: int | None = None,
        stop: int | None = None,
    ):
        """
        read the indices and the indexing array, calculate offset rows and return
        """
        raise NotImplementedError("WORMTable needs to implement read")

    def write(self, obj, **kwargs) -> None:
        """
        write in a format that we can search later on (but cannot append
        to): write out the indices and the values using _write_array
        (e.g. a CArray) create an indexing table so that we can search
        """
        raise NotImplementedError("WORMTable needs to implement write")


class AppendableTable(Table):
    """support the new appendable table formats"""

    table_type = "appendable"

    # error: Signature of "write" incompatible with supertype "Fixed"
    def write(  # type: ignore[override]  # pyrefly: ignore[bad-override]
        self,
        obj,
        axes=None,
        append: bool = False,
        complib=None,
        complevel=None,
        fletcher32=None,
        min_itemsize=None,
        chunksize: int | None = None,
        expectedrows=None,
        dropna: bool = False,
        nan_rep=None,
        data_columns=None,
        track_times: bool = True,
    ) -> None:
        if not append and self.is_exists:
            self._handle.remove_node(self.group, "table")  # pyrefly: ignore[missing-attribute]

        # create the axes
        table = self._create_axes(
            axes=axes,
            obj=obj,
            validate=append,
            min_itemsize=min_itemsize,
            nan_rep=nan_rep,
            data_columns=data_columns,
        )

        for a in table.axes:
            a.validate_names()

        if not table.is_exists:
            # create the table
            options = table.create_description(
                complib=complib,
                complevel=complevel,
                fletcher32=fletcher32,  # pyrefly: ignore[bad-argument-type]
                expectedrows=expectedrows,
            )

            # set the table attributes
            table.set_attrs()

            options["track_times"] = track_times

            # create the table
            table._handle.create_table(table.group, **options)  # pyrefly: ignore[missing-attribute]

        # update my info
        table.attrs.info = table.info

        # validate the axes and set the kinds
        for a in table.axes:
            a.validate_and_set(table, append)

        # add the rows
        table.write_data(chunksize, dropna=dropna)

    def write_data(self, chunksize: int | None, dropna: bool = False) -> None:
        """
        we form the data into a 2-d including indexes,values,mask write chunk-by-chunk
        """
        names = self.dtype.names
        nrows = self.nrows_expected

        # if dropna==True, then drop ALL nan rows
        masks = []
        if dropna:
            for a in self.values_axes:
                # figure the mask: only do if we can successfully process this
                # column, otherwise ignore the mask
                mask = isna(a.data).all(axis=0)  # pyrefly: ignore[missing-attribute]
                if isinstance(mask, np.ndarray):
                    masks.append(mask.astype("u1", copy=False))

        # consolidate masks
        if masks:
            mask = masks[0]
            for m in masks[1:]:
                mask = mask & m
            mask = mask.ravel()
        else:
            mask = None

        # broadcast the indexes if needed
        indexes = [a.cvalues for a in self.index_axes]
        nindexes = len(indexes)
        assert nindexes == 1, nindexes  # ensures we dont need to broadcast

        # transpose the values so first dimension is last
        # reshape the values if needed
        values = [a.take_data() for a in self.values_axes]
        values = [v.transpose(np.roll(np.arange(v.ndim), v.ndim - 1)) for v in values]  # pyrefly: ignore[missing-attribute]
        bvalues = []
        for i, v in enumerate(values):
            new_shape = (nrows, *self.dtype[names[nindexes + i]].shape)
            bvalues.append(v.reshape(new_shape))

        # write the chunks
        if chunksize is None:
            chunksize = 100000

        rows = np.empty(min(chunksize, nrows), dtype=self.dtype)
        chunks = nrows // chunksize + 1
        for i in range(chunks):
            start_i = i * chunksize
            end_i = min((i + 1) * chunksize, nrows)
            if start_i >= end_i:
                break

            self.write_data_chunk(
                rows,
                indexes=[a[start_i:end_i] for a in indexes],  # pyrefly: ignore[unsupported-operation]
                mask=mask[start_i:end_i] if mask is not None else None,
                values=[v[start_i:end_i] for v in bvalues],
            )

    def write_data_chunk(
        self,
        rows: np.ndarray,
        indexes: list[np.ndarray],
        mask: npt.NDArray[np.bool_] | None,
        values: list[np.ndarray],
    ) -> None:
        """
        Parameters
        ----------
        rows : an empty memory space where we are putting the chunk
        indexes : an array of the indexes
        mask : an array of the masks
        values : an array of the values
        """
        # 0 len
        for v in values:
            if not np.prod(v.shape):
                return

        nrows = indexes[0].shape[0]
        if nrows != len(rows):
            rows = np.empty(nrows, dtype=self.dtype)
        names = self.dtype.names
        nindexes = len(indexes)

        # indexes
        for i, idx in enumerate(indexes):
            rows[names[i]] = idx

        # values
        for i, v in enumerate(values):
            rows[names[i + nindexes]] = v

        # mask
        if mask is not None:
            m = ~mask.ravel().astype(bool, copy=False)
            if not m.all():
                rows = rows[m]

        if len(rows):
            self.table.append(rows)  # pyrefly: ignore[missing-attribute]
            self.table.flush()  # pyrefly: ignore[missing-attribute]

    def delete(
        self, where=None, start: int | None = None, stop: int | None = None
    ) -> int | None:
        # delete all rows (and return the nrows)
        if where is None or not len(where):
            if start is None and stop is None:
                nrows = self.nrows
                self._handle.remove_node(self.group, recursive=True)  # pyrefly: ignore[missing-attribute]
            else:
                # pytables<3.0 would remove a single row with stop=None
                if stop is None:
                    stop = self.nrows
                nrows = self.table.remove_rows(start=start, stop=stop)  # pyrefly: ignore[missing-attribute]
                self.table.flush()  # pyrefly: ignore[missing-attribute]
            return nrows

        # infer the data kind
        if not self.infer_axes():
            return None

        # create the selection
        table = self.table
        selection = Selection(self, where, start=start, stop=stop)
        values = selection.select_coords()

        # delete the rows in reverse order
        sorted_series = Series(values, copy=False).sort_values(ignore_index=True)
        ln = len(sorted_series)

        if ln:
            # construct groups of consecutive rows
            diff = sorted_series.diff()
            groups = list(diff[diff > 1].index)

            # 1 group
            if not groups:
                groups = [0]

            # final element
            if groups[-1] != ln:
                groups.append(ln)

            # initial element
            if groups[0] != 0:
                groups.insert(0, 0)

            # we must remove in reverse order!
            pg = groups.pop()
            for g in reversed(groups):
                rows = sorted_series.take(range(g, pg))
                table.remove_rows(  # pyrefly: ignore[missing-attribute]
                    start=rows[rows.index[0]], stop=rows[rows.index[-1]] + 1
                )
                pg = g

            self.table.flush()  # pyrefly: ignore[missing-attribute]

        # return the number of rows removed
        return ln


class AppendableFrameTable(AppendableTable):
    """support the new appendable table formats"""

    pandas_kind = "frame_table"
    table_type = "appendable_frame"
    ndim = 2
    obj_type: type[DataFrame | Series] = DataFrame

    @property
    def is_transposed(self) -> bool:
        return self.index_axes[0].axis == 1

    @classmethod
    def get_object(cls, obj, transposed: bool):
        """these are written transposed"""
        if transposed:
            obj = obj.T
        return obj

    def read(  # pyrefly: ignore[bad-override]
        self,
        where=None,
        columns=None,
        start: int | None = None,
        stop: int | None = None,
    ):
        # infer the data kind
        if not self.infer_axes():
            return None

        result = self._read_axes(where=where, start=start, stop=stop)

        info = (
            self.info.get(self.non_index_axes[0][0], {})
            if len(self.non_index_axes)
            else {}
        )

        inds = [i for i, ax in enumerate(self.axes) if ax is self.index_axes[0]]
        assert len(inds) == 1
        ind = inds[0]

        index = result[ind][0]

        frames = []
        for i, a in enumerate(self.axes):
            if a not in self.values_axes:
                continue
            index_vals, cvalues = result[i]

            # we could have a multi-index constructor here
            # ensure_index doesn't recognized our list-of-tuples here
            if info.get("type") != "MultiIndex":
                cols = Index(index_vals)
            else:
                cols = MultiIndex.from_tuples(index_vals)

            names = info.get("names")
            if names is not None:
                cols.set_names(names, inplace=True)

            if self.is_transposed:
                values = cvalues
                index_ = cols
                cols_ = Index(index, name=getattr(index, "name", None))
            else:
                values = cvalues.T
                index_ = Index(index, name=getattr(index, "name", None))
                cols_ = cols

            # if we have a DataIndexableCol, its shape will only be 1 dim
            if values.ndim == 1 and isinstance(values, np.ndarray):
                values = values.reshape((1, values.shape[0]))

            if isinstance(values, (np.ndarray, DatetimeArray)):
                try:
                    df = DataFrame(values.T, columns=cols_, index=index_, copy=False)
                except UnicodeEncodeError as err:
                    if (
                        self.errors == "surrogatepass"
                        and using_string_dtype()
                        and str(err).endswith("surrogates not allowed")
                        and HAS_PYARROW
                    ):
                        df = DataFrame(
                            values.T,
                            columns=cols_,
                            index=index_,
                            copy=False,
                            dtype=StringDtype(storage="python", na_value=np.nan),
                        )
                    else:
                        raise
            elif isinstance(values, Index):
                df = DataFrame(values, columns=cols_, index=index_)
            else:
                # Categorical
                df = DataFrame._from_arrays([values], columns=cols_, index=index_)
            if not (using_string_dtype() and values.dtype.kind == "O"):
                assert (df.dtypes == values.dtype).all(), (df.dtypes, values.dtype)

            # If str / string dtype is stored in meta, use that.
            for column in cols_:
                dtype = getattr(self.table.attrs, f"{column}_meta", None)  # pyrefly: ignore[missing-attribute]
                if dtype in ["str", "string"]:
                    df[column] = df[column].astype(dtype)
            frames.append(df)

        if len(frames) == 1:
            df = frames[0]
        else:
            df = concat(frames, axis=1)

        selection = Selection(self, where=where, start=start, stop=stop)
        # apply the selection filters & axis orderings
        df = self.process_axes(df, selection=selection, columns=columns)
        return df


class AppendableSeriesTable(AppendableFrameTable):
    """support the new appendable table formats"""

    pandas_kind = "series_table"
    table_type = "appendable_series"
    ndim = 2
    obj_type = Series

    @property
    def is_transposed(self) -> bool:
        return False

    @classmethod
    def get_object(cls, obj, transposed: bool):
        return obj

    # error: Signature of "write" incompatible with supertype "Fixed"
    def write(self, obj, data_columns=None, **kwargs) -> None:  # type: ignore[override]  # pyrefly: ignore[bad-override]
        """we are going to write this as a frame table"""
        if not isinstance(obj, DataFrame):
            name = obj.name or "values"
            obj = obj.to_frame(name)
        super().write(obj=obj, data_columns=obj.columns.tolist(), **kwargs)

    def read(  # pyrefly: ignore[bad-override]
        self,
        where=None,
        columns=None,
        start: int | None = None,
        stop: int | None = None,
    ) -> Series:
        is_multi_index = self.is_multi_index
        if columns is not None and is_multi_index:
            assert isinstance(self.levels, list)  # needed for mypy
            for n in self.levels:
                if n not in columns:
                    columns.insert(0, n)
        s = super().read(where=where, columns=columns, start=start, stop=stop)
        if is_multi_index:
            s = s.set_index(self.levels)  # pyrefly: ignore[missing-attribute]

        s = s.iloc[:, 0]  # pyrefly: ignore[missing-attribute]

        # remove the default name
        if s.name == "values":
            s.name = None
        return s


class AppendableMultiSeriesTable(AppendableSeriesTable):
    """support the new appendable table formats"""

    pandas_kind = "series_table"
    table_type = "appendable_multiseries"

    #  error: Signature of "write" incompatible with supertype "Fixed"
    def write(self, obj, **kwargs) -> None:  # type: ignore[override]  # pyrefly: ignore[bad-override]
        """we are going to write this as a frame table"""
        name = obj.name or "values"
        newobj, self.levels = self.validate_multiindex(obj)
        assert isinstance(self.levels, list)  # for mypy
        cols = list(self.levels)
        cols.append(name)
        newobj.columns = Index(cols)
        super().write(obj=newobj, **kwargs)


class GenericTable(AppendableFrameTable):
    """a table that read/writes the generic pytables table format"""

    pandas_kind = "frame_table"
    table_type = "generic_table"
    ndim = 2
    obj_type = DataFrame
    levels: list[Hashable]  # pyrefly: ignore[bad-override-mutable-attribute, uninitialized-instance-variable]

    @property
    def pandas_type(self) -> str:
        return self.pandas_kind

    @property
    def storable(self):
        return getattr(self.group, "table", None) or self.group

    def get_attrs(self) -> None:
        """retrieve our attributes"""
        self.non_index_axes = []
        self.nan_rep = None
        self.levels = []

        self.index_axes = [a for a in self.indexables if a.is_an_indexable]
        self.values_axes = [a for a in self.indexables if not a.is_an_indexable]  # pyrefly: ignore[bad-assignment]
        self.data_columns = [a.name for a in self.values_axes]

    @cache_readonly
    def indexables(self):  # pyrefly: ignore[bad-override]
        """create the indexables from the table description"""
        d = self.description

        # TODO: can we get a typ for this?  AFAICT it is the only place
        #  where we aren't passing one
        # the index columns is just a simple index
        md = self.read_metadata("index")
        meta = "category" if md is not None else None
        index_col = GenericIndexCol(
            name="index", axis=0, table=self.table, meta=meta, metadata=md
        )

        _indexables: list[GenericIndexCol | GenericDataIndexableCol] = [index_col]

        for i, n in enumerate(d._v_names):
            assert isinstance(n, str)

            atom = getattr(d, n)
            md = self.read_metadata(n)
            meta = "category" if md is not None else None
            dc = GenericDataIndexableCol(
                name=n,
                pos=i,
                values=[n],
                typ=atom,
                table=self.table,
                meta=meta,
                metadata=md,
            )
            _indexables.append(dc)

        return _indexables

    # error: Signature of "write" incompatible with supertype "AppendableTable"
    def write(self, **kwargs) -> None:  # type: ignore[override]  # pyrefly: ignore[bad-override]
        raise NotImplementedError("cannot write on a generic table")


class AppendableMultiFrameTable(AppendableFrameTable):
    """a frame with a multi-index"""

    table_type = "appendable_multiframe"
    obj_type = DataFrame
    ndim = 2
    _re_levels = re.compile(r"^level_\d+$")

    @property
    def table_type_short(self) -> str:
        return "appendable_multi"

    # error: Signature of "write" incompatible with supertype "Fixed"
    def write(self, obj, data_columns=None, **kwargs) -> None:  # type: ignore[override]  # pyrefly: ignore[bad-override]
        if data_columns is None:
            data_columns = []
        elif data_columns is True:
            data_columns = obj.columns.tolist()
        obj, self.levels = self.validate_multiindex(obj)
        assert isinstance(self.levels, list)  # for mypy
        for n in self.levels:
            if n not in data_columns:
                data_columns.insert(0, n)
        super().write(obj=obj, data_columns=data_columns, **kwargs)

    def read(
        self,
        where=None,
        columns=None,
        start: int | None = None,
        stop: int | None = None,
    ) -> DataFrame:
        df = super().read(where=where, columns=columns, start=start, stop=stop)
        df = df.set_index(self.levels)  # pyrefly: ignore[missing-attribute]

        # remove names for 'level_%d'
        df.index = df.index.set_names(
            [None if self._re_levels.search(name) else name for name in df.index.names]
        )

        return df


def _reindex_axis(
    obj: DataFrame, axis: AxisInt, labels: Index, other=None
) -> DataFrame:
    ax = obj._get_axis(axis)
    labels = ensure_index(labels, tupleize_list=False)

    # try not to reindex even if other is provided
    # if it equals our current index
    if other is not None:
        other = ensure_index(other, tupleize_list=False)
    if (other is None or labels.equals(other)) and labels.equals(ax):
        return obj

    labels = ensure_index(labels.unique())
    if other is not None:
        labels = ensure_index(other.unique()).intersection(labels, sort=False)
    if not labels.equals(ax):
        slicer: list[slice | Index] = [slice(None, None)] * obj.ndim
        slicer[axis] = labels
        obj = obj.loc[tuple(slicer)]
    return obj


# tz to/from coercion


def _get_tz(tz: tzinfo) -> str | tzinfo:
    """for a tz-aware type, return an encoded zone"""
    zone = timezones.get_timezone(tz)
    return zone


def _check_tz_conflict(
    name: str, existing_tz: str | tzinfo | None, tz: str | tzinfo | None
) -> None:
    """
    Raise if an append would add or drop the timezone of a stored column.

    The read path localizes the whole stored column with this single tz, so
    changing it reinterprets the rows already written. update_info raises only
    when both sides are set, leaving the None cases silent. GH#68583
    """
    if existing_tz is None and tz is not None:
        raise TypeError(f"cannot append tz-aware data to tz-naive col [{name}]")
    if existing_tz is not None and tz is None:
        raise TypeError(f"cannot append tz-naive data to tz-aware col [{name}]")


def _set_tz(
    values: npt.NDArray[np.int64], tz: str | tzinfo | None, datetime64_dtype: str
) -> DatetimeArray:
    """
    Coerce the values to a DatetimeArray with appropriate tz.

    Parameters
    ----------
    values : ndarray[int64]
    tz : str, tzinfo, or None
    datetime64_dtype : str, e.g. "datetime64[ns]", "datetime64[25s]"
    """
    assert values.dtype == "i8", values.dtype
    # Argument "tz" to "tz_to_dtype" has incompatible type "str | tzinfo | None";
    # expected "tzinfo"
    unit, _ = np.datetime_data(datetime64_dtype)  # parsing dtype: unit, count
    unit = cast("TimeUnit", unit)
    # error: Argument "tz" to "tz_to_dtype" has incompatible type
    #  "str | tzinfo | None"; expected "tzinfo"
    dtype = tz_to_dtype(tz=tz, unit=unit)  # type: ignore[arg-type]  # pyrefly: ignore[no-matching-overload]
    dta = DatetimeArray._from_sequence(values, dtype=dtype)
    return dta


def _read_index_nan_rep(attrs, name: str = "nan_rep") -> str | None:
    """
    Read back the NaN sentinel persisted for a string Index column (GH#9604).

    The writer records the attribute for every string Index, empty when the
    index had no missing value, so its absence means the file predates the
    sentinel. Such a file stored a NaN as the bare string "nan", which is how
    pandas read it back before the sentinel existed.
    """
    nan_rep = getattr(attrs, name, "nan")
    return nan_rep or None


def _make_nan_rep(
    values: np.ndarray, mask: np.ndarray, existing: set[Any] | None = None
) -> str:
    """
    Choose a string NaN sentinel for a string column that does not collide with
    any non-missing value, so genuine missing values round-trip without being
    confused with a literal string such as ``"nan"`` (GH#9604).

    ``existing`` holds values already stored for this column in a prior
    ``table``-format append; the sentinel must avoid those too, since a single
    sentinel is persisted for the whole column.
    """
    non_missing = values[~mask]
    if not lib.is_string_array(non_missing, skipna=True):
        # Only a str can equal the sentinel, and an elementwise == against a
        # list or ndarray element is not a bool. Dropping the rest also keeps an
        # unhashable element from raising here, ahead of the "Cannot serialize
        # the column" message it deserves.
        non_missing = np.array(
            [val for val in non_missing if isinstance(val, str)], dtype=object
        )
    nan_rep = "nan"
    while (non_missing == nan_rep).any() or (
        existing is not None and nan_rep in existing
    ):
        nan_rep = f"_{nan_rep}_"
    return nan_rep


def _read_stored_column_values(
    table, cname: str, encoding: str, errors: str
) -> set[Any]:
    """
    Read the values already stored for a string column (GH#9604), so a NaN
    sentinel chosen for a later append cannot collide with them.
    """
    raw = getattr(table.cols, cname)[:]
    decoded = _unconvert_string_array(
        raw, nan_rep=None, encoding=encoding, errors=errors
    )
    # a multi-column data block stores a 2-D array; one sentinel covers it all
    return set(decoded.ravel())


def _make_data_col_nan_rep(
    blk_values,
    columns: list[Hashable],
    existing_col,
    table,
    encoding: str,
    errors: str,
) -> str | None:
    """
    Choose the NaN sentinel for a string data column, mirroring the string-Index
    handling (GH#9604): reuse the sentinel already persisted for the column,
    otherwise mint a collision-free one, and only when the column actually has a
    missing value. Returns None when no sentinel is needed (a literal "nan" then
    round-trips because the read path skips substitution when the sentinel is
    absent).
    """
    if isinstance(blk_values.dtype, StringDtype):
        blk_values = blk_values.to_numpy()
    if blk_values.dtype != object:
        return None

    values = np.asarray(blk_values)
    flat = values.reshape(-1)
    mask = isna(flat)
    nan_rep = existing_col.nan_rep if existing_col is not None else None
    if mask.any() and nan_rep is None:
        existing_values = None
        if existing_col is not None and existing_col.kind == "string":
            existing_values = _read_stored_column_values(
                table, existing_col.cname, encoding, errors
            )
        nan_rep = _make_nan_rep(flat, mask, existing_values)
    if (
        nan_rep is not None
        # an elementwise == against a list/ndarray element is not a bool, and a
        # non-string column has _maybe_convert_for_string_atom's much better
        # "Cannot serialize the column" error waiting for it anyway
        and lib.is_string_array(flat, skipna=True)
        and (flat[~mask] == nan_rep).any()
    ):
        # A real value equal to the sentinel is indistinguishable from a
        # missing value on read; refuse rather than silently corrupt it.
        collides = (values == nan_rep) & ~isna(values)
        # a block is (n_columns, n_rows), so the first axis picks the label
        pos = int(np.argmax(collides.any(axis=1))) if collides.ndim == 2 else 0
        label = columns[pos]
        raise ValueError(
            f"Cannot store the string {str(nan_rep)!r} in column [{label}]: it "
            "collides with the sentinel used to encode missing values on disk"
        )
    return nan_rep


def _convert_index(
    name: str,
    index: Index,
    encoding: str,
    errors: str,
    existing_nan_rep: str | None = None,
    existing_values: set[Any] | None = None,
) -> IndexCol:
    assert isinstance(name, str)

    index_name = index.name
    # GH#26144, GH#38305, GH#42070: most extension dtypes cannot be stored as
    # an Index in HDF5. Allow the ones that have working code paths below
    # (DatetimeTZ/Period via i8 conversion, BooleanDtype via is_bool_dtype,
    # StringDtype, CategoricalDtype) and reject everything else early before
    # _dtype_to_kind / _get_atom choke with a low-level error.
    # BooleanDtype round-trips lossily but does not error on main, so it
    # remains carved out here.
    if (
        isinstance(index.dtype, ExtensionDtype)
        and not needs_i8_conversion(index.dtype)
        and not is_bool_dtype(index.dtype)
        and not isinstance(index.dtype, (StringDtype, CategoricalDtype))
    ):
        raise NotImplementedError(
            f"Cannot store an Index with dtype {index.dtype} in an HDF5 file. "
            "HDFStore supports NumPy dtypes, datetime64 with timezone, "
            "categorical, and string extension types."
        )

    if isinstance(index.dtype, CategoricalDtype):
        # GH#33909, GH#16118: round-trip a CategoricalIndex by storing its
        # integer codes as the column data and the categories as metadata,
        # mirroring how a CategoricalDtype data column is persisted.
        cat = cast("Categorical", index._values)
        converted, dtype_name = _get_data_and_dtype_name(cat)
        kind = _dtype_to_kind(dtype_name)
        atom = DataIndexableCol._get_atom(converted)
        return IndexCol(
            name,
            values=converted,
            kind=kind,
            typ=atom,
            index_name=index_name,
            meta="category",
            metadata=np.asarray(cat.categories).ravel(),
            ordered=cat.ordered,
        )

    # error: Argument 1 to "_get_data_and_dtype_name" has incompatible type "Index";
    # expected "Union[ExtensionArray, ndarray]"
    converted, dtype_name = _get_data_and_dtype_name(index)  # type: ignore[arg-type]  # pyrefly: ignore[bad-argument-type]
    kind = _dtype_to_kind(dtype_name)
    atom = DataIndexableCol._get_atom(converted)

    if (
        lib.is_np_dtype(index.dtype, "iu")
        or needs_i8_conversion(index.dtype)
        or is_bool_dtype(index.dtype)
    ):
        # Includes Index, RangeIndex, DatetimeIndex, TimedeltaIndex, PeriodIndex,
        #  in which case "kind" is "integer", "integer", "datetime64",
        #  "timedelta64", and "integer", respectively.
        return IndexCol(
            name,
            values=converted,
            kind=kind,
            typ=atom,
            freq=getattr(index, "freq", None),
            tz=getattr(index, "tz", None),
            index_name=index_name,
        )

    if isinstance(index, MultiIndex):
        raise TypeError("MultiIndex not supported here!")

    inferred_type = lib.infer_dtype(index, skipna=False)
    # we won't get inferred_type of "datetime64" or "timedelta64" as these
    #  would go through the DatetimeIndex/TimedeltaIndex paths above

    values = np.asarray(index)

    if inferred_type == "date":
        converted = np.asarray([v.toordinal() for v in values], dtype=np.int32)
        return IndexCol(
            name, converted, "date", _tables().Time32Col(), index_name=index_name
        )
    elif inferred_type == "string":
        # GH#9604: a genuine missing value and the literal string "nan" both
        # serialize to b"nan" via the fixed-width string cast, so they cannot
        # be told apart on read. Substitute the missing values with a sentinel
        # that does not collide with any real value and persist it (see
        # write_index / IndexCol.set_attr) so the reader can restore the NAs
        # while leaving a literal "nan" untouched.
        mask = np.asarray(index.isna())
        # Reuse the sentinel already persisted for this column (a ``table``
        # append) so it stays stable across chunks; only mint a fresh one when
        # none exists yet, avoiding every value already stored (existing_values)
        # as well as the ones in this chunk.
        nan_rep = existing_nan_rep
        if mask.any() and nan_rep is None:
            nan_rep = _make_nan_rep(values, mask, existing_values)
        if nan_rep is not None:
            if (values[~mask] == nan_rep).any():
                # A real value equal to the sentinel is indistinguishable from a
                # missing value on read; refuse rather than silently corrupt it.
                raise ValueError(
                    # pyrefly: ignore[unnecessary-type-conversion]
                    f"Cannot store the string {str(nan_rep)!r} in Index column "
                    f"[{name}]: it collides with the sentinel used to encode "
                    "missing values in this column"
                )
            if mask.any():
                values = values.copy()
                values[mask] = nan_rep
        converted = _convert_string_array(values, encoding, errors)
        itemsize = converted.dtype.itemsize
        return IndexCol(
            name,
            converted,
            "string",
            _tables().StringCol(itemsize),
            index_name=index_name,
            nan_rep=nan_rep,
        )

    elif inferred_type in ["integer", "floating"]:
        return IndexCol(
            name, values=converted, kind=kind, typ=atom, index_name=index_name
        )
    else:
        assert isinstance(converted, np.ndarray) and converted.dtype == object
        assert kind == "object", kind
        atom = _tables().ObjectAtom()
        return IndexCol(name, converted, kind, atom, index_name=index_name)


def _unconvert_index(
    data, kind: str, encoding: str, errors: str, nan_rep=None
) -> np.ndarray | Index:
    index: Index | np.ndarray

    if kind.startswith("datetime64"):
        if kind == "datetime64":
            # created before we stored resolution information
            index = DatetimeIndex(data, copy=False)
        else:
            index = DatetimeIndex(data.view(kind), copy=False)
    elif kind.startswith("timedelta64"):
        if kind == "timedelta64":
            # created before we stored resolution information
            index = TimedeltaIndex(data, copy=False)
        else:
            index = TimedeltaIndex(data.view(kind), copy=False)
    elif kind == "date":
        try:
            index = np.asarray([date.fromordinal(v) for v in data], dtype=object)
        except ValueError:
            index = np.asarray([date.fromtimestamp(v) for v in data], dtype=object)
    elif kind in ("integer", "float", "bool"):
        index = np.asarray(data)
    elif kind in ("string"):
        index = _unconvert_string_array(
            data, nan_rep=nan_rep, encoding=encoding, errors=errors
        )
    elif kind == "object":
        index = np.asarray(data[0])
    else:  # pragma: no cover
        raise ValueError(f"unrecognized index type {kind}")
    return index


def _maybe_convert_for_string_atom(
    name: str,
    bvalues: ArrayLike,
    existing_col,
    min_itemsize,
    nan_rep,
    encoding,
    errors,
    columns: list[str],
):
    if isinstance(bvalues.dtype, StringDtype):
        bvalues = bvalues.to_numpy()
    if bvalues.dtype != object:
        return bvalues

    bvalues = cast("np.ndarray", bvalues)

    dtype_name = bvalues.dtype.name
    inferred_type = lib.infer_dtype(bvalues, skipna=False)

    if inferred_type == "date":
        raise TypeError("[date] is not implemented as a table column")
    if inferred_type == "datetime":
        # after GH#8260
        # this only would be hit for a multi-timezone dtype which is an error
        raise TypeError(
            "too many timezones in this block, create separate data columns"
        )

    if not (inferred_type == "string" or dtype_name == "object"):
        return bvalues

    mask = isna(bvalues)
    data = bvalues.copy()
    data[mask] = nan_rep

    if existing_col and mask.any() and len(nan_rep) > existing_col.itemsize:
        raise ValueError(
            "NaN representation is too large for existing column size: "
            f"{str(nan_rep)!r} has length {len(nan_rep)} but this column has a "
            f"limit of {existing_col.itemsize}!\n"
            "It can be longer than the values themselves. Recreate the table "
            "passing min_itemsize to reserve room for it."
        )

    # see if we have a valid string type
    if not lib.is_string_array(data, skipna=False):
        # we cannot serialize this data, so report an exception on a column
        # by column basis

        # expected behaviour:
        # search block for a non-string object column by column
        for i in range(data.shape[0]):
            col = data[i]
            inferred_type = lib.infer_dtype(col, skipna=False)
            if inferred_type != "string":
                error_column_label = columns[i] if len(columns) > i else f"No.{i}"
                raise TypeError(
                    f"Cannot serialize the column [{error_column_label}]\n"
                    f"because its data contents are not [string] but "
                    f"[{inferred_type}] object dtype"
                )

    # itemsize is the maximum length of a string (along any dimension)

    data_converted = _convert_string_array(data, encoding, errors).reshape(data.shape)
    itemsize = data_converted.itemsize

    # specified min_itemsize?
    if isinstance(min_itemsize, dict):
        min_itemsize = int(min_itemsize.get(name) or min_itemsize.get("values") or 0)
    itemsize = max(min_itemsize or 0, itemsize)

    # check for column in the values conflicts
    if existing_col is not None:
        eci = existing_col.validate_col(itemsize)
        if eci is not None and eci > itemsize:
            itemsize = eci

    data_converted = data_converted.astype(f"|S{itemsize}", copy=False)
    return data_converted


def _convert_string_array(data: np.ndarray, encoding: str, errors: str) -> np.ndarray:
    """
    Take a string-like that is object dtype and coerce to a fixed size string type.

    Parameters
    ----------
    data : np.ndarray[object]
    encoding : str
    errors : str
        Handler for encoding errors.

    Returns
    -------
    np.ndarray[fixed-length-string]
    """
    # encode if needed
    if len(data):
        data = (
            Series(data.ravel(), copy=False, dtype="object")
            .str.encode(encoding, errors)
            ._values.reshape(data.shape)
        )

    # create the sized dtype
    ensured = ensure_object(data.ravel())
    itemsize = max(1, libwriters.max_len_string_array(ensured))

    data = np.asarray(data, dtype=f"S{itemsize}")
    return data


def _unconvert_string_array(
    data: np.ndarray, nan_rep, encoding: str, errors: str
) -> np.ndarray:
    """
    Inverse of _convert_string_array.

    Parameters
    ----------
    data : np.ndarray[fixed-length-string]
    nan_rep : the storage repr of NaN, or None to skip substitution.
        Pass None when the writer did not encode NaN as a sentinel string;
        otherwise legitimate occurrences of the sentinel value would be
        incorrectly replaced with NaN on read.
    encoding : str
    errors : str
        Handler for encoding errors.

    Returns
    -------
    np.ndarray[object]
        Decoded data.
    """
    shape = data.shape
    data = np.asarray(data.ravel(), dtype=object)

    if len(data):
        itemsize = libwriters.max_len_string_array(ensure_object(data))
        dtype = f"U{itemsize}"

        if isinstance(data[0], bytes):
            ser = Series(data, copy=False).str.decode(
                encoding, errors=errors, dtype="object"
            )
            data = ser.to_numpy()
            data.flags.writeable = True
        else:
            data = data.astype(dtype, copy=False).astype(object, copy=False)

    if nan_rep is not None:
        libwriters.string_array_replace_from_nan_rep(data, nan_rep)
    return data.reshape(shape)


def _maybe_convert(
    values: np.ndarray, val_kind: str, encoding: str, errors: str, nan_rep=None
):
    assert isinstance(val_kind, str), type(val_kind)
    if _need_convert(val_kind):
        conv = _get_converter(val_kind, encoding, errors, nan_rep)
        values = conv(values)
    return values


def _get_converter(kind: str, encoding: str, errors: str, nan_rep=None):
    if kind == "datetime64":
        return lambda x: np.asarray(x, dtype="M8[ns]")
    elif "datetime64" in kind:
        return lambda x: np.asarray(x, dtype=kind)
    elif kind == "string":
        return lambda x: _unconvert_string_array(
            x, nan_rep=nan_rep, encoding=encoding, errors=errors
        )
    else:  # pragma: no cover
        raise ValueError(f"invalid kind {kind}")


def _need_convert(kind: str) -> bool:
    if kind in ("datetime64", "string") or "datetime64" in kind:
        return True
    return False


def _dtype_to_kind(dtype_str: str) -> str:
    """
    Find the "kind" string describing the given dtype name.
    """
    if dtype_str.startswith(("string", "bytes")):
        kind = "string"
    elif dtype_str.startswith("float"):
        kind = "float"
    elif dtype_str.startswith("complex"):
        kind = "complex"
    elif dtype_str.startswith(("int", "uint")):
        kind = "integer"
    elif dtype_str.startswith("datetime64"):
        kind = dtype_str
    elif dtype_str.startswith("timedelta"):
        kind = dtype_str
    elif dtype_str.startswith("bool"):
        kind = "bool"
    elif dtype_str.startswith("category"):
        kind = "category"
    elif dtype_str.startswith("period"):
        # We store the `freq` attr so we can restore from integers
        kind = "integer"
    elif dtype_str == "object":
        kind = "object"
    elif dtype_str == "str":
        kind = "str"
    else:
        raise ValueError(f"cannot interpret dtype of [{dtype_str}]")

    return kind


def _get_data_and_dtype_name(data: ArrayLike):
    """
    Convert the passed data into a storable form and a dtype string.
    """
    if isinstance(data, Categorical):
        data = data.codes

    if isinstance(data.dtype, DatetimeTZDtype):
        # For datetime64tz we need to drop the TZ in tests TODO: why?
        dtype_name = f"datetime64[{data.dtype.unit}]"
    else:
        dtype_name = data.dtype.name

    if data.dtype.kind in "mM":
        data = np.asarray(data.view("i8"))
        # TODO: we used to reshape for the dt64tz case, but no longer
        #  doing that doesn't seem to break anything.  why?

    elif isinstance(data, (PeriodIndex, PeriodArray)):
        data = data.asi8

    data = np.asarray(data)
    return data, dtype_name


def _or_of_ands_columns(condition) -> set[str]:
    """
    Look for an OR with at least one AND operand, e.g. ``(A & B) | (C & D)``
    or ``(A & B) | C``, in a pruned PyTables condition tree. The AND operand
    need not span two columns -- ``(A > 1 & A < 5) | B`` counts too.

    This is the query shape that can trigger an upstream PyTables bug where
    index-accelerated reads silently drop matching rows (GH#50598). Return the
    set of column names referenced by the AND-ed operands of such an OR, or an
    empty set if the pattern is not present.

    Only the AND-ed operands matter: the bug needs one of *their* columns to be
    indexed. Indexing a column that appears solely as a bare OR operand (the
    ``C`` of ``(A & B) | C``) does not trigger it.
    """
    cols: set[str] = set()

    def collect(node) -> None:
        """Add every column name referenced under ``node``."""
        if not isinstance(node, JointConditionBinOp):
            # leaf comparison: lhs.value is the column name
            cols.add(node.lhs.value)
            return
        collect(node.lhs)
        collect(node.rhs)

    def visit(node) -> None:
        if not isinstance(node, JointConditionBinOp):
            return
        if node.op == "|":
            for operand in (node.lhs, node.rhs):
                if isinstance(operand, JointConditionBinOp) and operand.op == "&":
                    collect(operand)
        visit(node.lhs)
        visit(node.rhs)

    visit(condition)
    return cols


class Selection:
    """
    Carries out a selection operation on a tables.Table object.

    Parameters
    ----------
    table : a Table object
    where : list of Terms (or convertible to)
    start, stop: indices to start and/or stop selection

    """

    def __init__(
        self,
        table: Table,
        where=None,
        start: int | None = None,
        stop: int | None = None,
    ) -> None:
        self.table = table
        self.where = where
        self.start = start
        self.stop = stop
        self.condition = None
        self.filter = None
        self.terms = None
        self.coordinates = None

        if is_list_like(where):
            # see if we have a passed coordinate like
            inferred = lib.infer_dtype(where, skipna=False)
            if inferred in ("integer", "boolean"):
                where = np.asarray(where)
                # start/stop are None on the read_coordinates paths, which is how
                #  an out-of-range coordinate used to reach PyTables unchecked
                start, stop = _resolve_row_window(
                    self.start,
                    self.stop,
                    self.table.nrows,  # pyrefly: ignore[bad-argument-type]
                )
                if where.dtype == np.bool_:
                    self.coordinates = np.arange(start, stop)[where]
                elif issubclass(where.dtype.type, np.integer):
                    invalid = where[(where < start) | (where >= stop)]
                    if len(invalid):
                        raise ValueError(
                            "where must have index locations >= start and < stop, "
                            f"but got {invalid[:5].tolist()}"
                            f"{' ...' if len(invalid) > 5 else ''} "
                            f"with start={start} and stop={stop}"
                        )
                    self.coordinates = where

        if self.coordinates is None:
            self.terms = self.generate(where)  # pyrefly: ignore[no-matching-overload]

            # create the numexpr & the filter
            if self.terms is not None:
                self.condition, self.filter = self.terms.evaluate()

    def _warn_if_unreliable_or(self) -> None:
        """
        Warn for nested-OR queries with AND-ed operands over indexed columns
        (e.g. ``(A & B) | (C & D)``) that can return incorrect results due to
        an upstream PyTables bug (GH#50598).

        Called from the query methods rather than ``__init__``: one read builds
        several ``Selection`` objects for the same ``where``, and only the one
        that runs the condition should warn.
        """
        table = getattr(self.table, "table", None)
        if table is None:
            return
        cols = _or_of_ands_columns(self.condition)
        if not any(
            table.colinstances[name].is_indexed
            for name in cols
            if name in table.colnames
        ):
            return
        warnings.warn(
            "Querying with a nested 'where' that ORs AND-ed conditions over "
            "indexed columns (e.g. '(A & B) | (C & D)') can silently match the "
            "wrong rows due to an upstream PyTables bug (GH#50598). To get "
            "correct results, write the table with 'index=False', or split the "
            "'where' into one operation per OR branch.",
            UserWarning,
            stacklevel=find_stack_level(),
        )

    @overload
    def generate(self, where: _WhereArg) -> PyTablesExpr: ...

    @overload
    def generate(self, where: None) -> None: ...

    def generate(self, where: _WhereArg | None) -> PyTablesExpr | None:
        """where can be a : dict,list,tuple,string"""
        if where is None:
            return None

        q = self.table.queryables()
        try:
            return PyTablesExpr(where, queryables=q, encoding=self.table.encoding)
        except NameError as err:
            # raise a nice message, suggesting that the user should use
            # data_columns
            qkeys = ",".join(q.keys())
            msg = dedent(
                f"""\
                The passed where expression: {where}
                            contains an invalid variable reference
                            all of the variable references must be a reference to
                            an axis (e.g. 'index' or 'columns'), or a data_column
                            The currently defined references are: {qkeys}
                """
            )
            raise ValueError(msg) from err

    def select(self):
        """
        generate the selection
        """
        if self.condition is not None:
            self._warn_if_unreliable_or()
            try:
                return self.table.table.read_where(  # pyrefly: ignore[missing-attribute]
                    self.condition.format(), start=self.start, stop=self.stop
                )
            except ValueError as err:
                # GH#39752 PyTables queries indexed columns by combining one
                # boolean array per comparison term in a single numexpr call,
                # capped at NPY_MAXARGS-1 inputs (a numexpr build-time
                # constant, 32 or 64 depending on the targeted numpy).
                # Translate the opaque numexpr error into actionable guidance.
                if "too many inputs" not in str(err):
                    raise
                raise ValueError(
                    "The passed where expression has too many comparisons "
                    "for a query against indexed columns (a numexpr "
                    "limitation). Reduce the number of comparisons, or store "
                    "the table with 'index=False' (e.g. "
                    "DataFrame.to_hdf(..., index=False)) so the query does "
                    "not use the column index."
                ) from err
        elif self.coordinates is not None:
            return self.table.table.read_coordinates(self.coordinates)  # pyrefly: ignore[missing-attribute]
        return self.table.table.read(start=self.start, stop=self.stop)  # pyrefly: ignore[missing-attribute]

    def select_coords(self):
        """
        generate the selection
        """
        start, stop = _resolve_row_window(self.start, self.stop, self.table.nrows)  # pyrefly: ignore[bad-argument-type]

        if self.condition is not None:
            self._warn_if_unreliable_or()
            coords = self.table.table.get_where_list(  # pyrefly: ignore[missing-attribute]
                self.condition.format(), start=start, stop=stop, sort=True
            )
        elif self.coordinates is not None:
            return self.coordinates
        else:
            coords = np.arange(start, stop)

        if self.filter is not None and len(coords):
            # a term the numexpr condition can't carry -- e.g. an "index in
            #  [...]" clause with more selectors than numexpr can handle -- is
            #  realized as a post-read filter (GH#17567). A where clause may
            #  combine such a filter with a numexpr condition (e.g. "index in
            #  [...] and A>=1"), so it must be applied on top of get_where_list's
            #  coordinates here -- this also keeps the row-coordinate path
            #  (iterator / chunksize) dropping the same rows as a plain read
            #  (GH#12953).
            for field, op, filt in self.filter.format():
                data = self.table.read_column(
                    field,
                    start=coords.min(),  # pyrefly: ignore[bad-argument-type]
                    stop=coords.max() + 1,  # pyrefly: ignore[bad-argument-type]
                )
                coords = coords[op(data.iloc[coords - coords.min()], filt).values]  # pyrefly: ignore[missing-attribute]
        return coords
