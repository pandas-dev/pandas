"""orc compat"""

from __future__ import annotations

import io
from typing import (
    TYPE_CHECKING,
    Any,
    Literal,
)

from pandas._libs import lib
from pandas.compat._optional import import_optional_dependency
from pandas.errors import Pandas4Warning
from pandas.util._decorators import (
    deprecate_first_arg_keyword,
    set_module,
)
from pandas.util._validators import check_dtype_backend

from pandas.core.indexes.api import default_index

from pandas.io._util import (
    arrow_table_to_pandas,
    suppress_pyarrow_values_warning,
)
from pandas.io.common import (
    get_handle,
    is_fsspec_url,
    stringify_path,
)

if TYPE_CHECKING:
    import fsspec
    import pyarrow.fs

    from pandas._typing import (
        DtypeBackend,
        FilePath,
        ReadBuffer,
        WriteBuffer,
    )

    from pandas.core.frame import DataFrame


@set_module("pandas")
@deprecate_first_arg_keyword(Pandas4Warning, "path")
def read_orc(
    source: FilePath | ReadBuffer[bytes],
    /,
    columns: list[str] | None = None,
    dtype_backend: DtypeBackend | lib.NoDefault = lib.no_default,
    filesystem: pyarrow.fs.FileSystem | fsspec.spec.AbstractFileSystem | None = None,
    **kwargs: Any,
) -> DataFrame:
    """
    Load an ORC object from the file path, returning a DataFrame.

    This function requires the `pyarrow <https://arrow.apache.org/docs/python/>`_
    library.

    ORC is a columnar storage format
    that provides efficient compression and fast retrieval for analytical workloads.
    It allows reading specific columns, handling different filesystem
    types (such as local storage, cloud storage via fsspec, or pyarrow filesystem),
    and supports different data type backends, including `numpy_nullable` and `pyarrow`.

    Parameters
    ----------
    source : str, path object, or file-like object
        String, path object (implementing ``os.PathLike[str]``), or file-like
        object implementing a binary ``read()`` function. The string could be a URL.
        Valid URL schemes include http, ftp, s3, and file. For file URLs, a host is
        expected. A local file could be:
        ``file://localhost/path/to/table.orc``.

        Certain URL schemes may require additional packages. For example, S3
        URLs require the ``s3fs`` library. See
        `Optional dependencies
        <https://pandas.pydata.org/docs/getting_started/install.html#install-optional-dependencies>`__
        for a full list.

        .. versionchanged:: 3.2.0

            Renamed from ``path``. Passing it by keyword is deprecated.
    columns : list, default None
        If not None, only these columns will be read from the file.
        Output always follows the ordering of the file and not the columns list.
        This mirrors the original behaviour of
        :external+pyarrow:py:meth:`pyarrow.orc.ORCFile.read`.
    dtype_backend : {'numpy_nullable', 'pyarrow'}
        Back-end data type applied to the resultant :class:`DataFrame`
        (still experimental). If not specified, the default behavior
        is to not use nullable data types. If specified, the behavior
        is as follows:

        * ``"numpy_nullable"``: returns nullable-dtype-backed :class:`DataFrame`
        * ``"pyarrow"``: returns pyarrow-backed nullable
          :class:`ArrowDtype` :class:`DataFrame`

        .. versionadded:: 2.0

    filesystem : fsspec or pyarrow filesystem, default None
        Filesystem object to use when reading the orc file.

        .. versionadded:: 2.1.0

    **kwargs
        Any additional kwargs are passed to pyarrow.

    Returns
    -------
    DataFrame
        DataFrame based on the ORC file.

    See Also
    --------
    read_csv : Read a comma-separated values (csv) file into a pandas DataFrame.
    read_excel : Read an Excel file into a pandas DataFrame.
    read_spss : Read an SPSS file into a pandas DataFrame.
    read_sas : Load a SAS file into a pandas DataFrame.
    read_feather : Load a feather-format object into a pandas DataFrame.

    Notes
    -----
    Before using this function you should read the `user guide about ORC
    <https://pandas.pydata.org/docs/user_guide/io.html#io-orc>`__
    and `install optional dependencies
    <https://pandas.pydata.org/docs/getting_started/install.html#install-warn-orc>`__.

    If ``source`` is a URI scheme pointing to a local or remote file (e.g. "s3://"),
    a ``pyarrow.fs`` filesystem will be attempted to read the file. You can also pass a
    pyarrow or fsspec filesystem object into the filesystem keyword to override this
    behavior.

    Examples
    --------
    >>> result = pd.read_orc("example_pa.orc")  # doctest: +SKIP
    """
    # we require a newer version of pyarrow than we support for orc

    orc = import_optional_dependency("pyarrow.orc")

    check_dtype_backend(dtype_backend)

    if filesystem is not None:
        # open the path only through the given filesystem (GH#58746)
        pa_table = orc.read_table(
            source=stringify_path(source),
            columns=columns,
            filesystem=filesystem,
            **kwargs,
        )
        return arrow_table_to_pandas(pa_table, dtype_backend=dtype_backend)

    with get_handle(source, "rb", is_text=False) as handles:
        orc_source = handles.handle
        if is_fsspec_url(source):
            pa = import_optional_dependency("pyarrow")
            pa_fs = import_optional_dependency("pyarrow.fs")
            try:
                filesystem, orc_source = pa_fs.FileSystem.from_uri(source)
            except (TypeError, pa.ArrowInvalid):
                pass

        pa_table = orc.read_table(
            source=orc_source, columns=columns, filesystem=filesystem, **kwargs
        )
    return arrow_table_to_pandas(pa_table, dtype_backend=dtype_backend)


def to_orc(
    df: DataFrame,
    path: FilePath | WriteBuffer[bytes] | None = None,
    *,
    engine: Literal["pyarrow"] = "pyarrow",
    index: bool | None = None,
    engine_kwargs: dict[str, Any] | None = None,
) -> bytes | None:
    """
    Write a DataFrame to the ORC format.

    Parameters
    ----------
    df : DataFrame
        The dataframe to be written to ORC. Raises NotImplementedError
        if dtype of one or more columns is category, unsigned integers,
        intervals, periods or sparse.
    path : str, file-like object or None, default None
        If a string, it will be used as the root directory path
        when writing a partitioned dataset. By file-like object,
        we refer to objects with a write() method, such as a file handle
        (e.g. via builtin open function). If path is None,
        a bytes object is returned.

        The string could be a URL. Valid URL schemes include http, ftp, s3,
        gs, and file. For file URLs, a host is expected. A local file could be:
        ``file://localhost/path/to/table.orc``. A remote example could be:
        ``s3://bucket/path/to/table.orc``.

        Certain URL schemes may require additional packages. For example, S3
        URLs require the ``s3fs`` library. See
        `Optional dependencies
        <https://pandas.pydata.org/docs/getting_started/install.html#install-optional-dependencies>`__
        for a full list.
    engine : str, default 'pyarrow'
        ORC library to use.
    index : bool, optional
        If ``True``, include the dataframe's index(es) in the file output. If
        ``False``, they will not be written to the file.
        If ``None``, similar to ``infer`` the dataframe's index(es)
        will be saved. However, instead of being saved as values,
        the RangeIndex will be stored as a range in the metadata so it
        doesn't require much space and is faster. Other indexes will
        be included as columns in the file output.
    engine_kwargs : dict[str, Any] or None, default None
        Additional keyword arguments passed to :func:`pyarrow.orc.write_table`.

    Returns
    -------
    bytes if no path argument is provided else None

    Raises
    ------
    NotImplementedError
        Dtype of one or more columns is category, unsigned integers, interval,
        period or sparse.
    ValueError
        engine is not pyarrow.

    Notes
    -----
    * Before using this function you should read the
      `user guide about ORC
      <https://pandas.pydata.org/docs/user_guide/io.html#io-orc>`__ and
      `install optional dependencies
      <https://pandas.pydata.org/docs/getting_started/install.html#install-warn-orc>`__.
    * This function requires `pyarrow <https://arrow.apache.org/docs/python/>`_
      library.
    * For supported dtypes please refer to `supported ORC features in Arrow
      <https://arrow.apache.org/docs/cpp/orc.html#data-types>`__.
    * Currently timezones in datetime columns are not preserved when a
      dataframe is converted into ORC files.
    """
    if index is None:
        index = df.index.names[0] is not None
    if engine_kwargs is None:
        engine_kwargs = {}

    # validate index
    # --------------

    # validate that we have only a default index
    # raise on anything else as we don't serialize the index

    if not df.index.equals(default_index(len(df))):
        raise ValueError(
            "orc does not support serializing a non-default index for the index; "
            "you can .reset_index() to make the index into column(s)"
        )

    if df.index.name is not None:
        raise ValueError("orc does not serialize index meta-data on a default index")

    if engine != "pyarrow":
        raise ValueError("engine must be 'pyarrow'")
    pa = import_optional_dependency("pyarrow")
    orc = import_optional_dependency("pyarrow.orc")

    was_none = path is None
    if was_none:
        path = io.BytesIO()
    assert path is not None  # For mypy
    with get_handle(path, "wb", is_text=False) as handles:
        try:
            with suppress_pyarrow_values_warning():
                table = pa.Table.from_pandas(df, preserve_index=index)
            orc.write_table(table, handles.handle, **engine_kwargs)
        except (TypeError, pa.ArrowNotImplementedError) as e:
            raise NotImplementedError(
                "The dtype of one or more columns is not supported yet."
            ) from e

    if was_none:
        assert isinstance(path, io.BytesIO)  # For mypy
        return path.getvalue()
    return None
