from __future__ import annotations

from abc import (
    ABC,
    abstractmethod,
)
from collections import abc
from itertools import islice
from typing import (
    TYPE_CHECKING,
    Any,
    Generic,
    Literal,
    Self,
    TypeVar,
    cast,
    final,
    overload,
)
import warnings

import numpy as np

from pandas._config import (
    is_nan_na,
    option_context,
)

from pandas._libs import (
    json_reader,
    lib,
)
from pandas._libs._ujson import (
    ujson_dumps,
    ujson_loads,
)
from pandas._libs.tslibs import iNaT
from pandas.compat._optional import import_optional_dependency
from pandas.errors import (
    AbstractMethodError,
    OutOfBoundsDatetime,
    Pandas4Warning,
)
from pandas.util._decorators import (
    deprecate_first_arg_keyword,
    set_module,
)
from pandas.util._exceptions import find_stack_level
from pandas.util._validators import check_dtype_backend

from pandas.core.dtypes.common import (
    ensure_str,
    is_arrow_temporal_dtype,
    is_string_dtype,
    pandas_dtype,
)
from pandas.core.dtypes.dtypes import (
    PeriodDtype,
    SparseDtype,
)

from pandas import (
    NA,
    ArrowDtype,
    DataFrame,
    Index,
    MultiIndex,
    RangeIndex,
    Series,
    isna,
    notna,
    to_datetime,
)
from pandas.core.arrays import (
    ArrowExtensionArray,
    FloatingArray,
)
from pandas.core.reshape.concat import concat

from pandas.io._util import arrow_table_to_pandas
from pandas.io.common import (
    IOHandles,
    get_handle,
    stringify_path,
    warn_unused_compression,
)
from pandas.io.json._normalize import convert_to_line_delimits
from pandas.io.json._reader import (
    LineBatches,
    fill_null_rows,
    normalize_rows,
    read_frame,
    read_series,
    read_table,
    split_columns,
    split_index,
)
from pandas.io.json._table_schema import (
    build_table_schema,
    parse_table_schema,
    set_default_names,
)
from pandas.io.json._writer import dumps
from pandas.io.parsers.readers import validate_integer

if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Hashable,
        Iterable,
        Mapping,
    )
    from types import TracebackType

    from pandas._typing import (
        CompressionOptions,
        DtypeArg,
        DtypeBackend,
        DtypeObj,
        FilePath,
        IndexLabel,
        JSONEngine,
        JSONSerializable,
        ReadBuffer,
        StorageOptions,
        WriteBuffer,
    )

    from pandas.core.generic import NDFrame

FrameSeriesStrT = TypeVar("FrameSeriesStrT", bound=Literal["frame", "series"])


def _has_dt_accessor(dtype: DtypeObj) -> bool:
    """
    Whether this dtype takes the ``.dt.as_unit`` conversion below.

    SparseDtype reports the subtype's kind, and of the pyarrow types only
    timestamps and durations have ``as_unit``, so the kind check alone is not
    enough. This is not an exhaustive test for a usable ``.dt.as_unit`` -- it
    only rules out what is known to reach here. Datetime-likes it returns False
    for are scaled to date_unit by the C encoder instead.
    """
    if isinstance(dtype, ArrowDtype):
        return is_arrow_temporal_dtype(dtype)
    return dtype.kind in "Mm" and not isinstance(dtype, SparseDtype)


# interface to/from
@overload
def to_json(
    path_or_buf: FilePath | WriteBuffer[str] | WriteBuffer[bytes],
    obj: NDFrame,
    orient: str | None = ...,
    date_format: str = ...,
    double_precision: int | lib.NoDefault | None = ...,
    force_ascii: bool = ...,
    date_unit: str = ...,
    default_handler: Callable[[Any], JSONSerializable] | None = ...,
    lines: bool = ...,
    compression: CompressionOptions = ...,
    index: bool | None = ...,
    indent: int = ...,
    storage_options: StorageOptions = ...,
    mode: Literal["a", "w"] = ...,
    engine: Literal["ujson", "c"] = ...,
) -> None: ...


@overload
def to_json(
    path_or_buf: None,
    obj: NDFrame,
    orient: str | None = ...,
    date_format: str = ...,
    double_precision: int | lib.NoDefault | None = ...,
    force_ascii: bool = ...,
    date_unit: str = ...,
    default_handler: Callable[[Any], JSONSerializable] | None = ...,
    lines: bool = ...,
    compression: CompressionOptions = ...,
    index: bool | None = ...,
    indent: int = ...,
    storage_options: StorageOptions = ...,
    mode: Literal["a", "w"] = ...,
    engine: Literal["ujson", "c"] = ...,
) -> str: ...


def to_json(
    path_or_buf: FilePath | WriteBuffer[str] | WriteBuffer[bytes] | None,
    obj: NDFrame,
    orient: str | None = None,
    date_format: str = "epoch",
    double_precision: int | lib.NoDefault | None = lib.no_default,
    force_ascii: bool = True,
    date_unit: str = "ms",
    default_handler: Callable[[Any], JSONSerializable] | None = None,
    lines: bool = False,
    compression: CompressionOptions = "infer",
    index: bool | None = None,
    indent: int = 0,
    storage_options: StorageOptions | None = None,
    mode: Literal["a", "w"] = "w",
    engine: Literal["ujson", "c"] = "ujson",
) -> str | None:
    if engine not in ("ujson", "c"):
        raise ValueError(f"engine must be 'ujson' or 'c', got {engine!r}")

    if orient in ["records", "values"] and index is True:
        raise ValueError(
            "'index=True' is only valid when 'orient' is 'split', 'table', "
            "'index', or 'columns'."
        )
    elif orient in ["index", "columns"] and index is False:
        raise ValueError(
            "'index=False' is only valid when 'orient' is 'split', 'table', "
            "'records', or 'values'."
        )
    elif index is None:
        # will be ignored for orient='records' and 'values'
        index = True

    if lines and orient != "records":
        raise ValueError("'lines' keyword only valid when 'orient' is records")

    if mode not in ["a", "w"]:
        msg = (
            f"mode={mode} is not a valid option."
            "Only 'w' and 'a' are currently supported."
        )
        raise ValueError(msg)

    if mode == "a" and (not lines or orient != "records"):
        msg = (
            "mode='a' (append) is only supported when "
            "lines is True and orient is 'records'"
        )
        raise ValueError(msg)

    if orient == "table" and isinstance(obj, Series):
        # GH#19129 only a None name is a missing name; 0 and False are labels
        obj = obj.to_frame(name="values" if obj.name is None else obj.name)

    if date_format == "epoch" and engine == "ujson":
        # for epoch (numeric) format, convert datetime-likes to the desired
        # unit up front, such that the C ObjToJSON code can simply write out
        # the integer values without worrying about conversion
        if date_unit not in ["s", "ms", "us", "ns"]:
            raise ValueError(f"Invalid value '{date_unit}' for option 'date_unit'")
        if isinstance(obj, DataFrame):
            copied = False
            cols = np.nonzero(obj.dtypes.map(_has_dt_accessor))[0]
            if len(cols):
                obj = obj.copy(deep=False)
                copied = True
                for col in cols:
                    obj.isetitem(col, obj.iloc[:, col].dt.as_unit(date_unit))
            if _has_dt_accessor(obj.index.dtype):
                if not copied:
                    obj = obj.copy(deep=False)
                    copied = True
                obj.index = Series(obj.index).dt.as_unit(date_unit)
            if _has_dt_accessor(obj.columns.dtype):
                if not copied:
                    obj = obj.copy(deep=False)
                    copied = True
                obj.columns = Series(obj.columns).dt.as_unit(date_unit)
        elif isinstance(obj, Series):
            if _has_dt_accessor(obj.dtype):
                obj = obj.copy(deep=False)
                obj = obj.dt.as_unit(date_unit)
            if _has_dt_accessor(obj.index.dtype):
                obj = obj.copy(deep=False)
                obj.index = Series(obj.index).dt.as_unit(date_unit)

    if double_precision is lib.no_default:
        double_precision = 10 if engine == "ujson" else None
    elif engine == "c" and double_precision is not None:
        raise ValueError(
            "An integer 'double_precision' is not supported with the 'c' engine"
        )
    if engine == "c" and lines and indent:
        raise ValueError("'indent' is not supported with lines=True")

    writer: type[Writer]
    if orient == "table" and isinstance(obj, DataFrame):
        writer = JSONTableWriter
    elif isinstance(obj, Series):
        writer = SeriesWriter
    elif isinstance(obj, DataFrame):
        writer = FrameWriter
    else:
        raise NotImplementedError("'obj' should be a Series or a DataFrame")

    s = writer(
        obj,
        orient=orient,
        date_format=date_format,
        double_precision=double_precision,
        ensure_ascii=force_ascii,
        date_unit=date_unit,
        default_handler=default_handler,
        index=index,
        indent=indent,
        lines=lines,
        engine=engine,
    ).write()

    if lines and engine == "ujson":
        s = convert_to_line_delimits(s)

    if path_or_buf is not None:
        # apply compression and byte/text conversion
        with get_handle(
            path_or_buf, mode, compression=compression, storage_options=storage_options
        ) as handles:
            handles.handle.write(s)
    else:
        warn_unused_compression(compression)
        return s
    return None


class Writer(ABC):
    _default_orient: str
    # The Table Schema for orient="table"
    schema: dict[str, JSONSerializable] | None = None

    def __init__(
        self,
        obj: NDFrame,
        orient: str | None,
        date_format: str,
        double_precision: int | None,
        ensure_ascii: bool,
        date_unit: str,
        index: bool,
        default_handler: Callable[[Any], JSONSerializable] | None = None,
        indent: int = 0,
        lines: bool = False,
        engine: Literal["ujson", "c"] = "ujson",
    ) -> None:
        self.obj = obj

        if orient is None:
            orient = self._default_orient

        self.orient = orient
        self.date_format = date_format
        self.double_precision = double_precision
        self.ensure_ascii = ensure_ascii
        self.date_unit = date_unit
        self.default_handler = default_handler
        self.index = index
        self.indent = indent
        self.lines = lines
        self.engine = engine
        self._format_axes()

    def _format_axes(self) -> None:
        raise AbstractMethodError(self)

    def write(self) -> str:
        iso_dates = self.date_format == "iso"
        if self.engine == "c":
            return dumps(
                cast("DataFrame | Series", self.obj),
                self.orient,
                index=self.index,
                schema=self.schema,
                lines=self.lines,
                iso_dates=iso_dates,
                date_unit=self.date_unit,
                force_ascii=self.ensure_ascii,
                default_handler=self.default_handler,
                indent=self.indent,
            )
        try:
            return ujson_dumps(
                self.obj_to_write,
                orient=self.orient,
                double_precision=self.double_precision,
                ensure_ascii=self.ensure_ascii,
                date_unit=self.date_unit,
                iso_dates=iso_dates,
                default_handler=self.default_handler,
                indent=self.indent,
            )
        except OverflowError as err:
            # GH#36211 the C encoder recurses without bound on object types it
            #  does not understand.
            if "Maximum recursion level reached" not in str(err):
                raise
            raise ValueError(
                "Unable to serialize object to JSON: encountered an "
                "unsupported object type; convert the column to a supported "
                "type (e.g. str) before calling to_json."
            ) from err

    @property
    @abstractmethod
    def obj_to_write(self) -> NDFrame | Mapping[IndexLabel, Any]:
        """Object to write in JSON format."""


class SeriesWriter(Writer):
    _default_orient = "index"

    @property
    def obj_to_write(self) -> NDFrame | Mapping[IndexLabel, Any]:
        if not self.index and self.orient == "split":
            return {"name": self.obj.name, "data": self.obj.values}
        else:
            return self.obj

    def _format_axes(self) -> None:
        if not self.obj.index.is_unique and self.orient == "index":
            raise ValueError(f"Series index must be unique for orient='{self.orient}'")


class FrameWriter(Writer):
    _default_orient = "columns"

    @property
    def obj_to_write(self) -> NDFrame | Mapping[IndexLabel, Any]:
        if not self.index and self.orient == "split":
            obj_to_write = self.obj.to_dict(orient="split")
            del obj_to_write["index"]
        else:
            obj_to_write = self.obj
        return obj_to_write

    def _format_axes(self) -> None:
        """
        Try to format axes if they are datelike.
        """
        if not self.obj.index.is_unique and self.orient in ("index", "columns"):
            raise ValueError(
                f"DataFrame index must be unique for orient='{self.orient}'."
            )
        if not self.obj.columns.is_unique and self.orient in (
            "index",
            "columns",
            "records",
        ):
            raise ValueError(
                f"DataFrame columns must be unique for orient='{self.orient}'."
            )


class JSONTableWriter(FrameWriter):
    _default_orient = "records"

    def __init__(
        self,
        obj,
        orient: str | None,
        date_format: str,
        double_precision: int | None,
        ensure_ascii: bool,
        date_unit: str,
        index: bool,
        default_handler: Callable[[Any], JSONSerializable] | None = None,
        indent: int = 0,
        lines: bool = False,
        engine: Literal["ujson", "c"] = "ujson",
    ) -> None:
        """
        Adds a `schema` attribute with the Table Schema, resets
        the index (can't do in caller, because the schema inference needs
        to know what the index is, forces orient to records, and forces
        date_format to 'iso'.
        """
        super().__init__(
            obj,
            orient,
            date_format,
            double_precision,
            ensure_ascii,
            date_unit,
            index,
            default_handler=default_handler,
            indent=indent,
            lines=lines,
            engine=engine,
        )

        if date_format != "iso":
            msg = (
                "Trying to write with `orient='table'` and "
                f"`date_format='{date_format}'`. Table Schema requires dates "
                "to be formatted with `date_format='iso'`"
            )
            raise ValueError(msg)

        self.schema = build_table_schema(obj, index=self.index)
        if self.index:
            obj = set_default_names(obj)

        # NotImplemented on a column MultiIndex
        if obj.ndim == 2 and isinstance(obj.columns, MultiIndex):
            raise NotImplementedError(
                "orient='table' is not supported for MultiIndex columns"
            )

        if ((obj.ndim == 1) and (obj.name in set(obj.index.names))) or len(
            obj.columns.intersection(obj.index.names)
        ):
            msg = "Overlapping names between the index and columns"
            raise ValueError(msg)

        self._timedeltas = obj.select_dtypes(include=["timedelta"]).columns

        # exclude index from obj if index=False
        if not self.index:
            self.obj = obj.reset_index(drop=True)
        else:
            self.obj = obj.reset_index(drop=False)
        # Convert periods to datetimes before serializing
        for i, dtype in enumerate(self.obj.dtypes):
            if isinstance(dtype, PeriodDtype):
                self.obj.isetitem(i, self.obj.iloc[:, i].dt.to_timestamp())
        self.date_format = "iso"
        self.orient = "records"
        self.index = index

    @property
    def obj_to_write(self) -> NDFrame | Mapping[IndexLabel, Any]:
        obj = self.obj
        # TODO: Do this timedelta properly in objToJSON.c See GH #15137
        if len(self._timedeltas):
            obj = obj.copy()
            obj[self._timedeltas] = obj[self._timedeltas].map(lambda x: x.isoformat())
        return {"schema": self.schema, "data": obj}


def _validate_pyarrow_engine_options(
    *,
    typ,
    dtype,
    convert_axes,
    convert_dates,
    keep_default_dates,
    precise_float,
    date_unit,
    encoding,
    encoding_errors,
    compression,
    storage_options,
) -> None:
    """
    Reject ``read_json`` arguments the ``"pyarrow"`` engine cannot honor.

    The pyarrow engine hands the input straight to ``pyarrow.json.read_json``,
    so any argument that pandas would otherwise apply itself is silently
    ignored, producing a wrong result rather than an error. Raise instead.

    Called from ``read_json`` before ``convert_axes`` and ``dtype`` are
    resolved from ``None`` to ``True`` (and ``convert_dates`` /
    ``keep_default_dates`` from ``lib.no_default``), so that an
    explicitly-passed value is distinguishable from the default.
    """

    def raise_unsupported(argname: str) -> None:
        raise ValueError(
            f"The {argname!r} option is not supported with the 'pyarrow' engine"
        )

    if typ != "frame":
        raise_unsupported("typ")
    if convert_axes is not None:
        raise_unsupported("convert_axes")
    if convert_dates is not True and convert_dates is not lib.no_default:
        raise_unsupported("convert_dates")
    if keep_default_dates is not True and keep_default_dates is not lib.no_default:
        raise_unsupported("keep_default_dates")
    if precise_float is not True:
        raise_unsupported("precise_float")
    if date_unit is not None:
        raise_unsupported("date_unit")
    if storage_options is not None:
        raise_unsupported("storage_options")
    if compression != "infer":
        # pyarrow infers compression from the file extension itself; pandas
        # cannot honor an explicit method (or dict) or disable inference.
        raise_unsupported("compression")
    if encoding is not None and encoding.lower() not in ("utf-8", "utf8"):
        # pyarrow assumes UTF-8 and ignores the encoding argument entirely.
        raise_unsupported("encoding")
    if encoding_errors is not None and encoding_errors != "strict":
        raise_unsupported("encoding_errors")

    if isinstance(dtype, dict):
        # GH#59516 supports a mapping of ArrowDtype; any other dtype in the
        # mapping is silently dropped, so reject it.
        for field, field_dtype in dtype.items():
            if not isinstance(pandas_dtype(field_dtype), ArrowDtype):
                raise ValueError(
                    "The 'pyarrow' engine only supports ArrowDtype values in "
                    f"the 'dtype' mapping, got {field_dtype!r} for column "
                    f"{field!r}"
                )
    elif dtype is not None:
        # a scalar dtype (including True/False) applies to every column but is
        # silently ignored by the pyarrow engine.
        raise_unsupported("dtype")


@overload
def read_json(
    source: FilePath | ReadBuffer[str] | ReadBuffer[bytes],
    /,
    *,
    orient: str | None = ...,
    typ: Literal["frame"] = ...,
    dtype: DtypeArg | None = ...,
    convert_axes: bool | None = ...,
    convert_dates: bool | list[str] | lib.NoDefault = ...,
    keep_default_dates: bool | lib.NoDefault = ...,
    precise_float: bool = ...,
    date_unit: str | None = ...,
    encoding: str | None = ...,
    encoding_errors: str | None = ...,
    lines: bool = ...,
    chunksize: int,
    compression: CompressionOptions = ...,
    nrows: int | None = ...,
    storage_options: StorageOptions = ...,
    dtype_backend: DtypeBackend | lib.NoDefault = ...,
    engine: JSONEngine = ...,
) -> JsonReader[Literal["frame"]]: ...


@overload
def read_json(
    source: FilePath | ReadBuffer[str] | ReadBuffer[bytes],
    /,
    *,
    orient: str | None = ...,
    typ: Literal["series"],
    dtype: DtypeArg | None = ...,
    convert_axes: bool | None = ...,
    convert_dates: bool | list[str] | lib.NoDefault = ...,
    keep_default_dates: bool | lib.NoDefault = ...,
    precise_float: bool = ...,
    date_unit: str | None = ...,
    encoding: str | None = ...,
    encoding_errors: str | None = ...,
    lines: bool = ...,
    chunksize: int,
    compression: CompressionOptions = ...,
    nrows: int | None = ...,
    storage_options: StorageOptions = ...,
    dtype_backend: DtypeBackend | lib.NoDefault = ...,
    engine: JSONEngine = ...,
) -> JsonReader[Literal["series"]]: ...


@overload
def read_json(
    source: FilePath | ReadBuffer[str] | ReadBuffer[bytes],
    /,
    *,
    orient: str | None = ...,
    typ: Literal["series"],
    dtype: DtypeArg | None = ...,
    convert_axes: bool | None = ...,
    convert_dates: bool | list[str] | lib.NoDefault = ...,
    keep_default_dates: bool | lib.NoDefault = ...,
    precise_float: bool = ...,
    date_unit: str | None = ...,
    encoding: str | None = ...,
    encoding_errors: str | None = ...,
    lines: bool = ...,
    chunksize: None = ...,
    compression: CompressionOptions = ...,
    nrows: int | None = ...,
    storage_options: StorageOptions = ...,
    dtype_backend: DtypeBackend | lib.NoDefault = ...,
    engine: JSONEngine = ...,
) -> Series: ...


@overload
def read_json(
    source: FilePath | ReadBuffer[str] | ReadBuffer[bytes],
    /,
    *,
    orient: str | None = ...,
    typ: Literal["frame"] = ...,
    dtype: DtypeArg | None = ...,
    convert_axes: bool | None = ...,
    convert_dates: bool | list[str] | lib.NoDefault = ...,
    keep_default_dates: bool | lib.NoDefault = ...,
    precise_float: bool = ...,
    date_unit: str | None = ...,
    encoding: str | None = ...,
    encoding_errors: str | None = ...,
    lines: bool = ...,
    chunksize: None = ...,
    compression: CompressionOptions = ...,
    nrows: int | None = ...,
    storage_options: StorageOptions = ...,
    dtype_backend: DtypeBackend | lib.NoDefault = ...,
    engine: JSONEngine = ...,
) -> DataFrame: ...


@set_module("pandas")
@deprecate_first_arg_keyword(Pandas4Warning, "path_or_buf")
def read_json(
    source: FilePath | ReadBuffer[str] | ReadBuffer[bytes],
    /,
    *,
    orient: str | None = None,
    typ: Literal["frame", "series"] = "frame",
    dtype: DtypeArg | None = None,
    convert_axes: bool | None = None,
    convert_dates: bool | list[str] | lib.NoDefault = lib.no_default,
    keep_default_dates: bool | lib.NoDefault = lib.no_default,
    precise_float: bool = True,
    date_unit: str | None = None,
    encoding: str | None = None,
    encoding_errors: str | None = "strict",
    lines: bool = False,
    chunksize: int | None = None,
    compression: CompressionOptions = "infer",
    nrows: int | None = None,
    storage_options: StorageOptions | None = None,
    dtype_backend: DtypeBackend | lib.NoDefault = lib.no_default,
    engine: JSONEngine = "ujson",
) -> DataFrame | Series | JsonReader[Any]:
    """
    Convert a JSON string to pandas object.

    This method reads JSON files or JSON-like data and converts them into pandas
    objects. It supports a variety of input formats, including line-delimited JSON,
    compressed files, and various data representations (table, records, index-based,
    etc.). When `chunksize` is specified, an iterator is returned instead of loading
    the entire data into memory.

    Parameters
    ----------
    source : a str path, path object or file-like object
        Any valid string path is acceptable. The string could be a URL. Valid
        URL schemes include http, ftp, s3, and file. For file URLs, a host is
        expected. A local file could be:
        ``file://localhost/path/to/table.json``.

        Certain URL schemes may require additional packages. For example, S3
        URLs require the ``s3fs`` library. See
        :ref:`install.optional_dependencies` for a full list.

        If you want to pass in a path object, pandas accepts any
        ``os.PathLike``.

        By file-like object, we refer to objects with a ``read()`` method,
        such as a file handle (e.g. via builtin ``open`` function)
        or ``StringIO``.

        .. versionchanged:: 3.2.0

            Renamed from ``path_or_buf``. Passing it by keyword is deprecated.

    orient : str, optional
        Indication of expected JSON string format.
        Compatible JSON strings can be produced by ``to_json()`` with a
        corresponding orient value.
        When ``typ == 'frame'``, the set of possible orients is:

        - ``'split'`` : dict like
          ``{index -> [index], columns -> [columns], data -> [values]}``
        - ``'records'`` : list like
          ``[{column -> value}, ... , {column -> value}]``
        - ``'index'`` : dict like ``{index -> {column -> value}}``
        - ``'columns'`` : dict like ``{column -> {index -> value}}``
        - ``'values'`` : just the values array
        - ``'table'`` : dict like ``{'schema': {schema}, 'data': {data}}``

        When ``typ == 'series'``, the shapes differ, since a Series has no
        columns:

        - ``'split'`` : dict like
          ``{name -> name, index -> [index], data -> [values]}``
        - ``'records'`` : list like ``[value, ... , value]``
        - ``'index'`` : dict like ``{index -> value}``

        The allowed and default values depend on the value
        of the `typ` parameter.

        * when ``typ == 'series'``,

          - allowed orients are ``{'split','records','index'}``
          - default is ``'index'``
          - The Series index must be unique for orient ``'index'``.

        * when ``typ == 'frame'``,

          - allowed orients are ``{'split','records','index',
            'columns','values', 'table'}``
          - default is ``'columns'``
          - The DataFrame index must be unique for orients ``'index'`` and
            ``'columns'``.
          - The DataFrame columns must be unique for orients ``'index'``,
            ``'columns'``, and ``'records'``.

    typ : {'frame', 'series'}, default 'frame'
        The type of object to recover.

    dtype : bool or dict, default None
        If True, infer dtypes; if a dict of column to dtype, then use those;
        if False, then don't infer dtypes at all, applies only to the data.

        For all ``orient`` values except ``'table'``, default is True.

    convert_axes : bool, default None
        Try to convert the axes to the proper dtypes.

        For all ``orient`` values except ``'table'``, default is True.

    convert_dates : bool or list of str, default True
        If True then default datelike columns may be converted (depending on
        keep_default_dates).
        If False, no dates will be converted.
        If a list of column names, then those columns will be converted and
        default datelike columns may also be converted (depending on
        keep_default_dates).

        .. deprecated:: 3.1.0
            Pass ``dtype=False`` to disable type conversion, or parse date
            columns with :func:`~pandas.to_datetime` after reading.

    keep_default_dates : bool, default True
        If parsing dates (convert_dates is not False), then try to parse the
        default datelike columns.
        A column label is datelike if

        * it ends with ``'_at'``,

        * it ends with ``'_time'``,

        * it begins with ``'timestamp'``,

        * it is ``'modified'``, or

        * it is ``'date'``.

        .. deprecated:: 3.1.0
            Pass ``dtype=False`` to disable type conversion, or parse date
            columns with :func:`~pandas.to_datetime` after reading.

    precise_float : bool, default True
        Parse floating point values to the closest representable value. Set to
        False to use the less precise method that was the default before
        pandas 3.2.

        .. versionchanged:: 3.2.0
            The default changed from False to True.

    date_unit : str, default None
        The timestamp unit to detect if converting dates. The default behaviour
        is to try and detect the correct precision, but if this is not desired
        then pass one of 's', 'ms', 'us' or 'ns' to force parsing only seconds,
        milliseconds, microseconds or nanoseconds respectively.

    encoding : str, default is 'utf-8'
        The encoding to use to decode py3 bytes.

    encoding_errors : str, optional, default "strict"
        How encoding errors are treated. `List of possible values
        <https://docs.python.org/3/library/codecs.html#error-handlers>`_ .

    lines : bool, default False
        Read the file as a json object per line.

    chunksize : int, optional
        Return JsonReader object for iteration.
        See the `line-delimited json docs
        <https://pandas.pydata.org/docs/user_guide/io.html#line-delimited-json>`_
        for more information on ``chunksize``.
        This can only be passed if `lines=True`.
        If this is None, the file will be read into memory all at once.

    compression : str or dict, default 'infer'
        For on-the-fly decompression of on-disk data. If 'infer' and 'source' is
        path-like, then detect compression from the following extensions: '.gz',
        '.bz2', '.zip', '.xz', '.zst', '.tar', '.tar.gz', '.tar.xz' or '.tar.bz2'
        (otherwise no compression).
        If using 'zip' or 'tar', the ZIP file must contain only one data file to be
        read in.
        Set to ``None`` for no decompression.
        Can also be a dict with key ``'method'`` set
        to one of {``'zip'``, ``'gzip'``, ``'bz2'``, ``'zstd'``, ``'xz'``, ``'tar'``}
        and other key-value pairs are forwarded to
        ``zipfile.ZipFile``, ``gzip.GzipFile``,
        ``bz2.BZ2File``, ``zstandard.ZstdDecompressor``, ``lzma.LZMAFile`` or
        ``tarfile.TarFile``, respectively.
        As an example, the following could be passed for Zstandard decompression using a
        custom compression dictionary:
        ``compression={'method': 'zstd', 'dict_data': my_compression_dict}``.

    nrows : int, optional
        The number of lines from the line-delimited jsonfile that has to be read.
        This can only be passed if `lines=True`.
        If this is None, all the rows will be returned.

    storage_options : dict, optional
        Extra options that make sense for a particular storage connection, e.g.
        host, port, username, password, etc. For HTTP(S) URLs the key-value pairs
        are forwarded to ``urllib.request.Request`` as header options. For other
        URLs (e.g. starting with "s3://", and "gcs://") the key-value pairs are
        forwarded to ``fsspec.open``. Please see ``fsspec`` and ``urllib`` for more
        details, and for more examples on storage options refer to the
        `remote file storage options guide
        <https://pandas.pydata.org/docs/user_guide/io.html?
        highlight=storage_options#reading-writing-remote-files>`_.

    dtype_backend : {'numpy_nullable', 'pyarrow'}
        Back-end data type applied to the resultant :class:`DataFrame`
        (still experimental). If not specified, the default behavior
        is to not use nullable data types. If specified, the behavior
        is as follows:

        * ``"numpy_nullable"``: returns nullable-dtype-backed :class:`DataFrame`
        * ``"pyarrow"``: returns pyarrow-backed nullable
          :class:`ArrowDtype` :class:`DataFrame`

        With ``engine="c"``, this also applies to the index.

        .. versionadded:: 2.0

    engine : {"ujson", "pyarrow", "c"}, default "ujson"
        Parser engine to use. The ``"pyarrow"`` engine is only available when
        ``lines=True``, and only supports ``typ="frame"`` with default parsing
        options; passing an option it cannot apply (for example ``convert_dates``,
        ``date_unit``, ``precise_float``, ``encoding``, or a non-``ArrowDtype``
        ``dtype``) raises ``ValueError``.

        The ``"c"`` engine is faster than ``"ujson"``. It raises ``ValueError``
        for invalid JSON that ``"ujson"`` accepts, such as numbers with leading zeros,
        but reads ``NaN``, ``Infinity``, and ``-Infinity``. It does not support
        ``precise_float=False``. See :ref:`json_engine_migration_guide` for all
        differences from ``"ujson"``.

        .. versionadded:: 2.0

        .. versionchanged:: 3.2.0
            Added the ``"c"`` engine.

    Returns
    -------
    Series, DataFrame, or pandas.api.typing.JsonReader
        A JsonReader is returned when ``chunksize`` is not ``0`` or ``None``.
        Otherwise, the type returned depends on the value of ``typ``.

    See Also
    --------
    DataFrame.to_json : Convert a DataFrame to a JSON string.
    Series.to_json : Convert a Series to a JSON string.
    json_normalize : Normalize semi-structured JSON data into a flat table.

    Notes
    -----
    Specific to ``orient='table'``, if a :class:`DataFrame` with a literal
    :class:`Index` name of `index` gets written with :func:`to_json`, the
    subsequent read operation will incorrectly set the :class:`Index` name to
    ``None``. This is because `index` is also used by :func:`DataFrame.to_json`
    to denote a missing :class:`Index` name, and the subsequent
    :func:`read_json` operation cannot distinguish between the two. The same
    limitation is encountered with a :class:`MultiIndex` and any names
    beginning with ``'level_'``.

    Examples
    --------
    >>> from io import StringIO
    >>> df = pd.DataFrame(
    ...     [["a", "b"], ["c", "d"]],
    ...     index=["row 1", "row 2"],
    ...     columns=["col 1", "col 2"],
    ... )

    Encoding/decoding a Dataframe using ``'split'`` formatted JSON:

    >>> df.to_json(orient="split")
    '{"columns":["col 1","col 2"],"index":["row 1","row 2"],"data":[["a","b"],["c","d"]]}'

    >>> pd.read_json(StringIO(_), orient="split")  # noqa: F821
          col 1 col 2
    row 1     a     b
    row 2     c     d

    Encoding/decoding a Dataframe using ``'index'`` formatted JSON:

    >>> df.to_json(orient="index")
    '{"row 1":{"col 1":"a","col 2":"b"},"row 2":{"col 1":"c","col 2":"d"}}'

    >>> pd.read_json(StringIO(_), orient="index")  # noqa: F821
          col 1 col 2
    row 1     a     b
    row 2     c     d

    Encoding/decoding a Dataframe using ``'records'`` formatted JSON.
    Note that index labels are not preserved with this encoding.

    >>> df.to_json(orient="records")
    '[{"col 1":"a","col 2":"b"},{"col 1":"c","col 2":"d"}]'

    >>> pd.read_json(StringIO(_), orient="records")  # noqa: F821
      col 1 col 2
    0     a     b
    1     c     d

    Encoding with Table Schema

    >>> df.to_json(orient="table")
    '{"schema":{"fields":[{"name":"index","type":"string","extDtype":"str"},{"name":"col 1","type":"string","extDtype":"str"},{"name":"col 2","type":"string","extDtype":"str"}],"primaryKey":["index"],"pandas_version":"1.4.0"},"data":[{"index":"row 1","col 1":"a","col 2":"b"},{"index":"row 2","col 1":"c","col 2":"d"}]}'

    The following example uses ``dtype_backend="numpy_nullable"``

    >>> data = '''{"index": {"0": 0, "1": 1},
    ...        "a": {"0": 1, "1": null},
    ...        "b": {"0": 2.5, "1": 4.5},
    ...        "c": {"0": true, "1": false},
    ...        "d": {"0": "a", "1": "b"},
    ...        "e": {"0": 1577.2, "1": 1577.1}}'''
    >>> pd.read_json(StringIO(data), dtype_backend="numpy_nullable")
       index     a    b      c  d       e
    0      0     1  2.5   True  a  1577.2
    1      1  <NA>  4.5  False  b  1577.1
    """  # noqa: E501
    valid_orients = (None, "split", "records", "index", "columns", "values", "table")
    if orient not in valid_orients:
        raise ValueError(f"orient must be one of {valid_orients}, got {orient!r}")
    if orient == "table" and dtype:
        raise ValueError("cannot pass both dtype and orient='table'")
    if orient == "table" and convert_axes:
        raise ValueError("cannot pass both convert_axes and orient='table'")

    check_dtype_backend(dtype_backend)

    if engine == "pyarrow":
        # Validate before dtype/convert_axes are resolved from None to True
        # below, so an explicitly-passed value can be told apart from the
        # default.
        _validate_pyarrow_engine_options(
            typ=typ,
            dtype=dtype,
            convert_axes=convert_axes,
            convert_dates=convert_dates,
            keep_default_dates=keep_default_dates,
            precise_float=precise_float,
            date_unit=date_unit,
            encoding=encoding,
            encoding_errors=encoding_errors,
            compression=compression,
            storage_options=storage_options,
        )

    if convert_dates is not lib.no_default:
        warnings.warn(
            "The 'convert_dates' keyword in read_json is deprecated and will be "
            "removed in a future version. Pass dtype=False to disable type "
            "conversion, or parse date columns with pd.to_datetime after reading.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
    else:
        convert_dates = True

    if keep_default_dates is not lib.no_default:
        warnings.warn(
            "The 'keep_default_dates' keyword in read_json is deprecated and will "
            "be removed in a future version. Pass dtype=False to disable type "
            "conversion, or parse date columns with pd.to_datetime after reading.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
    else:
        keep_default_dates = True

    if dtype is None and orient != "table":
        # error: Incompatible types in assignment (expression has type "bool", variable
        # has type "Union[ExtensionDtype, str, dtype[Any], Type[str], Type[float],
        # Type[int], Type[complex], Type[bool], Type[object], Dict[Hashable,
        # Union[ExtensionDtype, Union[str, dtype[Any]], Type[str], Type[float],
        # Type[int], Type[complex], Type[bool], Type[object]]], None]")
        dtype = True  # type: ignore[assignment]
    if convert_axes is None and orient != "table":
        convert_axes = True

    json_reader = JsonReader(
        source,
        orient=orient,
        typ=typ,
        dtype=dtype,
        convert_axes=convert_axes,
        convert_dates=convert_dates,
        keep_default_dates=keep_default_dates,
        precise_float=precise_float,
        date_unit=date_unit,
        encoding=encoding,
        lines=lines,
        chunksize=chunksize,
        compression=compression,
        nrows=nrows,
        storage_options=storage_options,
        encoding_errors=encoding_errors,
        dtype_backend=dtype_backend,
        engine=engine,
    )

    if chunksize:
        return json_reader
    else:
        return json_reader.read()


@set_module("pandas.api.typing")
class JsonReader(abc.Iterator[DataFrame | Series], Generic[FrameSeriesStrT]):
    """
    JsonReader provides an interface for reading in a JSON file.

    If initialized with ``lines=True`` and ``chunksize``, can be iterated over
    ``chunksize`` lines at a time. Otherwise, calling ``read`` reads in the
    whole document.

    A ``JsonReader`` is returned by :func:`~pandas.read_json` when
    ``chunksize`` is passed; it is not usually instantiated directly.

    Parameters
    ----------
    filepath_or_buffer : a str path, path object or file-like object
        Any valid string path is acceptable. The string could be a URL. Valid
        URL schemes include http, ftp, s3, and file. pandas accepts any
        ``os.PathLike``, or file-like object with a ``read()`` method, such
        as a file handle or ``StringIO``.
    orient : str
        Indication of expected JSON string format. Compatible JSON strings
        can be produced by ``to_json()`` with a corresponding orient value.
        See :func:`~pandas.read_json` for the set of possible orients.
    typ : {"frame", "series"}
        The type of object to recover.
    dtype : bool or dict
        If True, infer dtypes; if a dict of column to dtype, then use those;
        if False, then don't infer dtypes at all, applies only to the data.
    convert_axes : bool or None
        Try to convert the axes to the proper dtypes.
    convert_dates : bool or list of str
        If True then default datelike columns may be converted (depending on
        ``keep_default_dates``). If False, no dates will be converted. If a
        list of column names, then those columns will be converted and
        default datelike columns may also be converted (depending on
        ``keep_default_dates``).
    keep_default_dates : bool
        If parsing dates (``convert_dates`` is not False), then try to parse
        the default datelike columns. See :func:`~pandas.read_json` for the
        criteria used to determine whether a column label is datelike.
    precise_float : bool
        Parse floating point values to the closest representable value.
    date_unit : str or None
        The timestamp unit to detect if converting dates. The default
        behaviour is to try and detect the correct precision, but if this
        is not desired then pass one of 's', 'ms', 'us' or 'ns' to force
        parsing only seconds, milliseconds, microseconds or nanoseconds
        respectively.
    encoding : str or None
        The encoding to use to decode py3 bytes.
    lines : bool
        Read the file as a json object per line.
    chunksize : int or None
        Return a ``JsonReader`` for iteration, yielding ``chunksize`` lines
        at a time. Can only be passed if ``lines=True``. If this is None,
        the file will be read into memory all at once.
    compression : str or dict
        For on-the-fly decompression of on-disk data, see
        :func:`~pandas.read_json` for the accepted values.
    nrows : int or None
        The number of lines from the line-delimited json file that has to
        be read. Can only be passed if ``lines=True``. If this is None, all
        the rows will be returned.
    storage_options : dict, optional
        Extra options that make sense for a particular storage connection,
        e.g. host, port, username, password, etc. See
        :func:`~pandas.read_json` for more details.
    encoding_errors : str, optional, default "strict"
        How encoding errors are treated. `List of possible values
        <https://docs.python.org/3/library/codecs.html#error-handlers>`_ .
    dtype_backend : {"numpy_nullable", "pyarrow"}
        Back-end data type applied to the resultant :class:`DataFrame`
        (still experimental). See :func:`~pandas.read_json` for more
        details.
    engine : {"ujson", "pyarrow", "c"}, default "ujson"
        Parser engine to use. See :func:`~pandas.read_json` for the
        restrictions on the ``"pyarrow"`` and ``"c"`` engines.

    See Also
    --------
    read_json : Convert a JSON string to pandas object.

    Examples
    --------
    >>> from io import StringIO
    >>> df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
    >>> reader = pd.read_json(
    ...     StringIO(df.to_json(orient="records", lines=True)),
    ...     lines=True,
    ...     chunksize=1,
    ... )
    >>> for chunk in reader:
    ...     print(chunk)
       a  b
    0  1  3
       a  b
    1  2  4
    """

    def __init__(
        self,
        filepath_or_buffer,
        orient,
        typ: FrameSeriesStrT,
        dtype,
        convert_axes: bool | None,
        convert_dates,
        keep_default_dates: bool,
        precise_float: bool,
        date_unit,
        encoding,
        lines: bool,
        chunksize: int | None,
        compression: CompressionOptions,
        nrows: int | None,
        storage_options: StorageOptions | None = None,
        encoding_errors: str | None = "strict",
        dtype_backend: DtypeBackend | lib.NoDefault = lib.no_default,
        engine: JSONEngine = "ujson",
    ) -> None:
        self.orient = orient
        self.typ = typ
        self.dtype = dtype
        self.convert_axes = convert_axes
        self.convert_dates = convert_dates
        self.keep_default_dates = keep_default_dates
        self.precise_float = precise_float
        self.date_unit = date_unit
        self.encoding = encoding
        self.engine = engine
        self.compression = compression
        self.storage_options = storage_options
        self.lines = lines
        self.chunksize = chunksize
        self.nrows_seen = 0
        self.nrows = nrows
        self.encoding_errors = encoding_errors
        self.handles: IOHandles[str] | None = None
        self.dtype_backend = dtype_backend

        if self.engine not in {"pyarrow", "ujson", "c"}:
            raise ValueError(
                f"The engine type {self.engine} is currently not supported."
            )
        if self.engine == "c" and not self.precise_float:
            raise ValueError("precise_float=False is not supported with the 'c' engine")
        if self.chunksize is not None:
            self.chunksize = validate_integer("chunksize", self.chunksize, 1)
            if not self.lines:
                raise ValueError("chunksize can only be passed if lines=True")
            if self.engine == "pyarrow":
                raise ValueError(
                    "currently pyarrow engine doesn't support chunksize parameter"
                )
        if self.nrows is not None:
            self.nrows = validate_integer("nrows", self.nrows, 0)
            if not self.lines:
                raise ValueError("nrows can only be passed if lines=True")
            if self.engine == "pyarrow":
                raise NotImplementedError(
                    "currently pyarrow engine doesn't support nrows parameter"
                )
        if self.engine == "pyarrow":
            if not self.lines:
                raise ValueError(
                    "currently pyarrow engine only supports "
                    "the line-delimited JSON format"
                )
            self.data = filepath_or_buffer
        else:
            data = self._get_data_from_filepath(filepath_or_buffer)
            # If self.chunksize, we prepare the data for the `__next__` method.
            # Otherwise, we read it into memory for the `read` method.
            if self.chunksize is None and self.nrows is None:
                with self:
                    self.data = data.read()
            else:
                self.data = data

    def _get_data_from_filepath(self, filepath_or_buffer):
        """
        The function read_json accepts three input types:
            1. filepath (string-like)
            2. file-like object (e.g. open file object, StringIO)
        """
        filepath_or_buffer = stringify_path(filepath_or_buffer)
        self.handles = get_handle(
            filepath_or_buffer,
            "r",
            encoding=self.encoding,
            compression=self.compression,
            storage_options=self.storage_options,
            errors=self.encoding_errors,
        )
        filepath_or_buffer = self.handles.handle
        return filepath_or_buffer

    def _combine_lines(self, lines) -> str | LineBatches:
        """
        Combines a list of JSON objects into one JSON object.

        With the "c" engine, the result is split into several JSON arrays, since the
        size of one is limited.
        """
        if self.engine == "c":
            return LineBatches(lines)
        return (
            f"[{','.join([line for line in (line.strip() for line in lines) if line])}]"
        )

    @overload
    def read(self: JsonReader[Literal["frame"]]) -> DataFrame: ...

    @overload
    def read(self: JsonReader[Literal["series"]]) -> Series: ...

    @overload
    def read(self: JsonReader[Literal["frame", "series"]]) -> DataFrame | Series: ...

    def read(self) -> DataFrame | Series:
        """
        Read the whole JSON input into a pandas object.

        Unlike iterating over the reader, this reads the entire underlying
        JSON input in a single call, regardless of whether ``chunksize``
        was specified when this reader was created.

        Returns
        -------
        DataFrame or Series
            The parsed pandas object, depending on the ``typ`` passed when
            this reader was created.

        See Also
        --------
        read_json : Convert a JSON string to pandas object.

        Examples
        --------
        >>> from io import StringIO
        >>> df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
        >>> reader = pd.read_json(
        ...     StringIO(df.to_json(orient="records", lines=True)),
        ...     lines=True,
        ...     chunksize=2,
        ... )
        >>> reader.read()
           a  b
        0  1  3
        1  2  4
        """
        obj: DataFrame | Series
        with self:
            if self.engine == "pyarrow":
                obj = self._read_pyarrow()
            else:
                obj = self._read_text()

        return obj

    def _read_pyarrow(self) -> DataFrame:
        """
        Read JSON using the pyarrow engine.
        """
        pyarrow_json = import_optional_dependency("pyarrow.json")
        options = None

        if isinstance(self.dtype, dict):
            pa = import_optional_dependency("pyarrow")
            fields = []
            for field, dtype in self.dtype.items():
                pd_dtype = pandas_dtype(dtype)
                if isinstance(pd_dtype, ArrowDtype):
                    fields.append((field, pd_dtype.pyarrow_dtype))

            schema = pa.schema(fields)
            options = pyarrow_json.ParseOptions(
                explicit_schema=schema, unexpected_field_behavior="infer"
            )

        pa_table = pyarrow_json.read_json(self.data, parse_options=options)
        df = arrow_table_to_pandas(pa_table, dtype_backend=self.dtype_backend)

        return df

    def _read_text(self) -> DataFrame | Series:
        """
        Read JSON using the ujson or c engine.
        """
        obj: DataFrame | Series
        if self.lines:
            if self.chunksize:
                chunks = list(self)
                if chunks:
                    obj = concat(chunks)
                else:
                    obj = self._get_object_parser(self._combine_lines([]))
            elif self.nrows is not None:
                lines = list(islice(self.data, self.nrows))
                lines_json = self._combine_lines(lines)
                obj = self._get_object_parser(lines_json)
            else:
                data = ensure_str(self.data)
                data_lines = data.split("\n")
                obj = self._get_object_parser(self._combine_lines(data_lines))
        else:
            obj = self._get_object_parser(self.data)
        if self.dtype_backend is not lib.no_default:
            with option_context("future.distinguish_nan_and_na", False):
                return obj.convert_dtypes(dtype_backend=self.dtype_backend)
        else:
            return obj

    def _get_object_parser(self, json: str | LineBatches) -> DataFrame | Series:
        """
        Parses a json document into a pandas object.
        """
        typ = self.typ
        dtype = self.dtype
        kwargs = {
            "orient": self.orient,
            "dtype": self.dtype,
            "convert_axes": self.convert_axes,
            "convert_dates": self.convert_dates,
            "keep_default_dates": self.keep_default_dates,
            "precise_float": self.precise_float,
            "date_unit": self.date_unit,
            "dtype_backend": self.dtype_backend,
            "engine": self.engine,
        }
        if typ == "frame":
            return FrameParser(json, **kwargs).parse()
        elif typ == "series":
            if not isinstance(dtype, bool):
                kwargs["dtype"] = dtype
            return SeriesParser(json, **kwargs).parse()
        else:
            raise ValueError(f"{typ=} must be 'frame' or 'series'.")

    def close(self) -> None:
        """
        Close the underlying file handle, if one was opened by the reader.

        If an open stream or file-like object was passed to the reader
        rather than a path, it is left open and this method does not
        close it.

        See Also
        --------
        read_json : Convert a JSON string to pandas object.

        Examples
        --------
        >>> from io import StringIO
        >>> df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
        >>> reader = pd.read_json(
        ...     StringIO(df.to_json(orient="records", lines=True)),
        ...     lines=True,
        ...     chunksize=1,
        ... )
        >>> reader.close()
        """
        if self.handles is not None:
            self.handles.close()

    def __iter__(self) -> Self:
        return self

    @overload
    def __next__(self: JsonReader[Literal["frame"]]) -> DataFrame: ...

    @overload
    def __next__(self: JsonReader[Literal["series"]]) -> Series: ...

    @overload
    def __next__(
        self: JsonReader[Literal["frame", "series"]],
    ) -> DataFrame | Series: ...

    def __next__(self) -> DataFrame | Series:
        chunk_size: int | None
        if self.nrows is not None:
            remaining = self.nrows - self.nrows_seen
            if remaining <= 0:
                self.close()
                raise StopIteration
            if self.chunksize is None:
                chunk_size = remaining
            else:
                chunk_size = min(self.chunksize, remaining)
        else:
            chunk_size = self.chunksize

        lines = list(islice(self.data, chunk_size))
        if not lines:
            self.close()
            raise StopIteration

        try:
            lines_json = self._combine_lines(lines)
            obj = self._get_object_parser(lines_json)

            # Make sure that the returned objects have the right index.
            obj.index = range(self.nrows_seen, self.nrows_seen + len(obj))
            self.nrows_seen += len(obj)
        except Exception as ex:
            self.close()
            raise ex

        if self.dtype_backend is not lib.no_default:
            with option_context("future.distinguish_nan_and_na", False):
                return obj.convert_dtypes(dtype_backend=self.dtype_backend)
        else:
            return obj

    def __enter__(self) -> Self:
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: TracebackType | None,
    ) -> None:
        self.close()


class Parser:
    _split_keys: tuple[str, ...]
    _default_orient: str

    _STAMP_UNITS = ("s", "ms", "us", "ns")
    _MIN_STAMPS = {
        "s": 31536000,
        "ms": 31536000000,
        "us": 31536000000000,
        "ns": 31536000000000000,
    }
    json: str | LineBatches

    def __init__(
        self,
        json: str | LineBatches,
        orient,
        dtype: DtypeArg | None = None,
        convert_axes: bool = True,
        convert_dates: bool | list[str] = True,
        keep_default_dates: bool = False,
        precise_float: bool = True,
        date_unit=None,
        dtype_backend: DtypeBackend | lib.NoDefault = lib.no_default,
        engine: JSONEngine = "ujson",
    ) -> None:
        self.json = json
        self.engine = engine

        if orient is None:
            orient = self._default_orient

        self.orient = orient

        self.dtype = dtype

        if date_unit is not None:
            date_unit = date_unit.lower()
            if date_unit not in self._STAMP_UNITS:
                raise ValueError(f"date_unit must be one of {self._STAMP_UNITS}")
            self.min_stamp = self._MIN_STAMPS[date_unit]
        else:
            self.min_stamp = self._MIN_STAMPS["s"]

        self.precise_float = precise_float
        self.convert_axes = convert_axes
        self.convert_dates = convert_dates
        self.date_unit = date_unit
        self.keep_default_dates = keep_default_dates
        self.dtype_backend = dtype_backend

    @final
    def check_keys_split(self, decoded: dict[str, Any]) -> None:
        """
        Checks that dict has only the appropriate keys for orient='split'.
        """
        bad_keys = set(decoded.keys()).difference(set(self._split_keys))
        if bad_keys:
            bad_keys_joined = ", ".join(bad_keys)
            raise ValueError(f"JSON data had unexpected key(s): {bad_keys_joined}")

    @final
    def parse(self) -> DataFrame | Series:
        obj = self._parse()

        if self.convert_axes:
            obj = self._convert_axes(obj)
        obj = self._try_convert_types(obj)
        return obj

    def _parse(self) -> DataFrame | Series:
        raise AbstractMethodError(self)

    @final
    def _convert_axes(self, obj: DataFrame | Series) -> DataFrame | Series:
        """
        Try to convert axes.
        """
        for axis_name in obj._AXIS_ORDERS:
            # the "ujson" engine ignores dtype_backend for the index
            use_backend = axis_name == "index" and self._use_c_backend
            ax = obj._get_axis(axis_name)
            if self.engine == "c" and isinstance(ax, MultiIndex):
                # with the "ujson" engine the levels are wrong (GH#26692), and
                # continuing raises for them
                continue
            ser = Series(ax, dtype=ax.dtype, copy=False)
            # to_json writes an NA label as the key "<NA>"; orient="split" has no
            #  keys. If every label is "<NA>", nothing shows they are not strings.
            if self.orient != "split" and is_string_dtype(ser.dtype):
                is_na = ser == "<NA>"
                if is_na.any() and not is_na.all():
                    ser = ser.mask(is_na)
                    # the date conversion below would read "2020" as a date
                    numeric = self._labels_to_numeric(ser)
                    if numeric is not None:
                        if use_backend:
                            numeric = self._convert_index_dtype(numeric, is_na)
                        else:
                            # float64 would lose NA and round large integers
                            numeric = numeric.astype(object)
                            numeric[is_na] = NA
                        setattr(obj, axis_name, Index(numeric, copy=False))
                        continue
            new_ser, result = self._try_convert_data(
                name=axis_name,
                data=ser,
                use_dtypes=False,
                convert_dates=True,
                is_axis=True,
            )
            if not result:
                new_ser = Series(ax, dtype=ax.dtype, copy=False)
            if use_backend and not isinstance(ax, RangeIndex):
                new_ser = self._convert_index_dtype(new_ser)
                result = True
            if result:
                new_axis = Index(new_ser, dtype=new_ser.dtype, copy=False)
                setattr(obj, axis_name, new_axis)
        return obj

    @property
    def _texts(self) -> Iterable[str]:
        """
        The JSON for the ``"c"`` engine, more than one text for JSON Lines.
        """
        if isinstance(self.json, LineBatches):
            return self.json
        return [ensure_str(self.json)]

    def _loads(self) -> Any:
        """
        Parse the JSON into Python objects with the ``"c"`` engine.
        """
        if isinstance(self.json, LineBatches):
            return self.json.loads()
        return json_reader.loads(ensure_str(self.json))

    @property
    def _use_c_backend(self) -> bool:
        """
        Whether ``dtype_backend`` is used with the ``"c"`` engine, which applies it
        to the index and keeps integers with missing values exact.
        """
        return self.engine == "c" and self.dtype_backend is not lib.no_default

    @staticmethod
    def _labels_to_numeric(labels: Series) -> Series | None:
        """
        Convert string labels, some of them missing, to numbers.

        Integers are returned as ``Int64`` or ``UInt64``, other numbers as
        ``float64``. Returns None if a label is not a number.
        """
        for dtype, masked_dtype in [("int64", "Int64"), ("uint64", "UInt64")]:
            try:
                ints = labels.dropna().astype(dtype)
            except (TypeError, ValueError, OverflowError):
                continue
            return ints.astype(masked_dtype).reindex(labels.index)
        try:
            return labels.astype("float64")
        except (TypeError, ValueError):
            return None

    def _convert_index_dtype(
        self, labels: Series, is_na: Series | None = None
    ) -> Series:
        """
        Convert index labels to ``dtype_backend``.

        ``is_na`` is where the key is ``"<NA>"``, None if there is no such key.
        """
        if labels.dtype != "float64":
            with option_context("future.distinguish_nan_and_na", False):
                return labels.convert_dtypes(dtype_backend=self.dtype_backend)

        # convert_dtypes would turn whole numbers into integers
        values = labels.to_numpy(copy=True)
        if is_nan_na() or self.orient == "split":
            # orient="split" writes both NaN and NA as null
            mask = np.isnan(values)
        elif is_na is not None:
            mask = is_na.to_numpy(dtype=bool)
        else:
            mask = np.zeros(len(values), dtype=bool)
        if self.dtype_backend == "pyarrow":
            import pyarrow as pa

            return Series(ArrowExtensionArray(pa.array(values, mask=mask)))
        return Series(FloatingArray(values, mask))

    def _try_convert_types(self, obj):
        raise AbstractMethodError(self)

    @final
    def _try_convert_data(
        self,
        name: Hashable,
        data: Series,
        use_dtypes: bool = True,
        convert_dates: bool | list[str] = True,
        is_axis: bool = False,
    ) -> tuple[Series, bool]:
        """
        Try to parse a Series into a column by inferring dtype.
        """
        org_data = data
        # don't try to coerce, unless a force conversion
        if use_dtypes:
            if not self.dtype:
                # fillna would discard the non-NaN part of a complex value
                if data.dtype.kind == "c" or all(notna(data)):
                    return data, False

                filled = data.fillna(np.nan)

                return filled, True
            # error: Non-overlapping identity check (left operand type: "ExtensionDtype
            # | str | dtype[Any] | type[object] | Mapping[Hashable, ExtensionDtype
            # | str | dtype[Any] | type[str] | type[complex] | type[bool]
            # | type[object]]", right operand type: "Literal[True]")
            elif self.dtype is True:  # type: ignore[comparison-overlap]
                pass
            elif not _should_convert_dates(
                convert_dates, self.keep_default_dates, name
            ):
                # convert_dates takes precedence over columns listed in dtypes
                dtype = (
                    self.dtype.get(name) if isinstance(self.dtype, dict) else self.dtype
                )
                if dtype is not None:
                    try:
                        return data.astype(dtype), True
                    except (TypeError, ValueError):
                        return data, False

        if convert_dates:
            new_data = self._try_convert_to_date(data)
            if new_data is not data:
                return new_data, True

        converted = False
        if self.dtype_backend is not lib.no_default and not is_axis:
            # Fall through for conversion later on
            return data, True
        elif is_string_dtype(data.dtype):
            # try float
            try:
                data = data.astype("float64")
                converted = True
            except (TypeError, ValueError, OverflowError):
                pass

        if data.dtype.kind == "f" and data.dtype != "float64":
            # coerce floats to 64
            try:
                data = data.astype("float64")
                converted = True
            except (TypeError, ValueError):
                pass

        # don't coerce 0-len data
        if len(data) and data.dtype in ("float", "object"):
            # coerce ints if we can
            try:
                new_data = org_data.astype("int64")
                if (new_data == data).all():
                    data = new_data
                    converted = True
            except (TypeError, ValueError, OverflowError):
                pass

        if data.dtype == "int" and data.dtype != "int64":
            # coerce ints to 64
            try:
                data = data.astype("int64")
                converted = True
            except (TypeError, ValueError):
                pass

        # if we have an index, we want to preserve dtypes
        if isinstance(name, str) and name == "index" and len(data):
            if self.orient == "split":
                return data, False

        return data, converted

    @final
    def _try_convert_to_date(self, data: Series) -> Series:
        """
        Try to parse an ndarray like into a date column.

        Try to coerce object in epoch/iso formats and integer/float in epoch
        formats.
        """
        # no conversion on empty
        if not len(data):
            return data

        new_data = data

        if new_data.dtype == "object" or new_data.dtype == "string":  # noqa: PLR1714
            try:
                new_data = data.astype("int64")
            except OverflowError:
                return data
            except (TypeError, ValueError):
                pass

        # ignore numbers that are out of range
        if issubclass(new_data.dtype.type, np.number):
            in_range = (
                isna(new_data._values)
                | (new_data > self.min_stamp)
                | (new_data._values == iNaT)
            )
            if not in_range.all():
                return data

        if new_data.dtype == "string" or (
            # object-dtype strings, e.g. with future.infer_string disabled
            new_data.dtype == object
            and lib.is_string_array(np.asarray(new_data), skipna=True)
        ):
            for format in (None, "ISO8601", "mixed"):
                converted = None
                with warnings.catch_warnings(record=True) as record:
                    warnings.simplefilter("always")
                    try:
                        converted = to_datetime(new_data, errors="raise", format=format)
                    except Exception:
                        pass
                if converted is None:
                    continue
                if format != "ISO8601" and _is_default_filled(converted):
                    # only a strict ISO8601 parse proves a year-1 result came
                    #  from the strings themselves rather than from dateutil's
                    #  defaults, so keep looking
                    continue
                _reemit_parse_warnings(record, ignore_user_warnings=True)
                return converted
        else:
            # numeric or mixed objects
            date_units = (self.date_unit,) if self.date_unit else self._STAMP_UNITS
            converted = None
            in_ns_bounds = False
            for date_unit in date_units:
                with warnings.catch_warnings(record=True) as record:
                    warnings.simplefilter("always")
                    try:
                        # In case of multiple possible units, infer the likely unit
                        # based on the first unit for which the parsed dates fit
                        # within the nanoseconds bounds
                        # -> do as_unit cast to ensure OutOfBounds error
                        converted = to_datetime(
                            new_data, errors="raise", unit=date_unit
                        )
                        _ = converted.dt.as_unit("ns")
                        in_ns_bounds = True
                    except (
                        OutOfBoundsDatetime,
                        ValueError,
                        OverflowError,
                        TypeError,
                    ):
                        pass
                if converted is not None and in_ns_bounds:
                    _reemit_parse_warnings(record)
                    data = converted
                    break
            else:
                if converted is not None and not _is_default_filled(converted):
                    # all units failed to cast to ns (eg with mixed string / int)
                    # but to_datetime still returned a result -> use this this
                    # result (with the last unit) and re-emit any warning
                    _reemit_parse_warnings(record)
                    data = converted
        return data


def _is_default_filled(converted: Series) -> bool:
    """
    Whether a speculative string date parse only succeeded by filling in defaults.

    GH#63473: ``to_datetime`` falls back to ``dateutil`` for strings it cannot
    match against a format, and ``dateutil`` takes the year absent from the
    string from ``datetime(1, 1, 1)``. Strings like ``"Jan"`` or ``"1st"`` parse
    that way, so accepting the result would silently turn ordinary labels into
    year 1 timestamps. Strings carrying only a time of day are filled from
    *today* instead and so are not caught here.

    A year-1 result is genuine when the strings parse under a strict ISO8601
    format, which rejects ``"Jan"`` outright; the string-column caller accepts
    those by also trying ``format="ISO8601"``.
    """
    if converted.dtype.kind != "M":
        # defensive; the parses attempted above all give datetime64
        return False
    return bool((converted.dt.year == 1).any())


def _reemit_parse_warnings(
    record: list[warnings.WarningMessage],
    *,
    ignore_user_warnings: bool = False,
) -> None:
    """
    Re-emit the warnings captured from a date parse ``_try_convert_to_date`` may
    discard.

    GH#50907: it parses the same values several ways and keeps at most one
    result. The quarterly-string deprecation asks the user to change a call, so
    it may only be emitted for the parse whose result they actually receive.
    Unrelated warnings keep the visibility they had before.
    """
    for warning in record:
        if ignore_user_warnings and issubclass(warning.category, UserWarning):
            # "Could not infer format", incorrectly raised for non-date strings
            continue
        warnings.warn(
            warning.message,
            warning.category,
            stacklevel=find_stack_level(),
        )


class SeriesParser(Parser):
    _default_orient = "index"
    _split_keys = ("name", "index", "data")

    def _parse(self) -> Series:
        if self.engine == "c":
            ser = read_series(self._texts, self.orient, self._use_c_backend)
            if ser is not None:
                return ser
            data = self._loads()
            if (
                self.orient == "split"
                and isinstance(data, dict)
                and isinstance(data.get("index"), list)
            ):
                data["index"] = split_index(data["index"])
        else:
            data = ujson_loads(self.json, precise_float=self.precise_float)

        if self.orient == "split":
            decoded = {str(k): v for k, v in data.items()}
            self.check_keys_split(decoded)
            return Series(**decoded)
        return Series(data)

    def _try_convert_types(self, obj: Series) -> Series:
        # unlike frame columns, there is no name to suggest dates, and
        #  all-missing values are no evidence of them (GH#35464)
        convert_dates = False if obj.isna().all() else self.convert_dates
        obj, _ = self._try_convert_data("data", obj, convert_dates=convert_dates)
        return obj


class FrameParser(Parser):
    _default_orient = "columns"
    _split_keys = ("columns", "index", "data")

    def _parse(self) -> DataFrame:
        orient = self.orient

        if self.engine == "c":
            if orient == "table":
                table = read_table(self._texts)
                if table is not None:
                    return parse_table_schema(*table, self.precise_float)
            else:
                df = read_frame(self._texts, orient, self._use_c_backend)
                if df is not None:
                    return df
            data = self._loads()
            if isinstance(data, list):
                data = normalize_rows(data)
            elif orient == "index" and isinstance(data, dict):
                rows = fill_null_rows(list(data.values()))
                data = dict(zip(data, rows, strict=True))
            elif orient in ("split", "table") and isinstance(data, dict):
                if isinstance(data.get("data"), list):
                    data["data"] = normalize_rows(data["data"])
                if orient == "split" and isinstance(data.get("index"), list):
                    data["index"] = split_index(data["index"])
        else:
            data = ujson_loads(self.json, precise_float=self.precise_float)

        if orient == "split":
            decoded = {str(k): v for k, v in data.items()}
            self.check_keys_split(decoded)
            decoded["columns"] = split_columns(decoded["columns"])
            return DataFrame(dtype=None, **decoded)
        elif orient == "index":
            return DataFrame.from_dict(data, dtype=None, orient="index")
        elif orient == "table":
            return parse_table_schema(
                data["schema"], DataFrame(data["data"]), self.precise_float
            )
        else:
            # includes orient == "columns"
            return DataFrame(data, dtype=None)

    def _try_convert_types(self, obj: DataFrame) -> DataFrame:
        arrays = []
        for col_label, series in obj.items():
            result, _ = self._try_convert_data(
                col_label,
                series,
                convert_dates=_should_convert_dates(
                    self.convert_dates,
                    keep_default_dates=self.keep_default_dates,
                    col=col_label,
                ),
            )
            arrays.append(result.array)
        return DataFrame._from_arrays(
            arrays, obj.columns, obj.index, verify_integrity=False
        )


def _should_convert_dates(
    convert_dates: bool | list[str],
    keep_default_dates: bool,
    col: Hashable,
) -> bool:
    """
    Return bool whether a DataFrame column should be cast to datetime.
    """
    if convert_dates is False:
        # convert_dates=True means follow keep_default_dates
        return False
    elif not isinstance(convert_dates, bool) and col in set(convert_dates):
        return True
    elif not keep_default_dates:
        return False
    elif not isinstance(col, str):
        return False
    col_lower = col.lower()
    if (
        col_lower.endswith(("_at", "_time"))
        or col_lower in {"modified", "date", "datetime"}
        or col_lower.startswith("timestamp")
    ):
        return True
    return False
