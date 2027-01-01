from __future__ import annotations

from collections import defaultdict
from typing import (
    TYPE_CHECKING,
    Any,
)
import warnings

import numpy as np

from pandas._libs import (
    lib,
    parsers,
)
from pandas.compat._optional import import_optional_dependency
from pandas.errors import DtypeWarning
from pandas.util._exceptions import find_stack_level

from pandas.core.dtypes.common import pandas_dtype
from pandas.core.dtypes.concat import (
    concat_compat,
    union_categoricals,
)
from pandas.core.dtypes.dtypes import CategoricalDtype

from pandas.core.arrays.arrow.array import ArrowExtensionArray
from pandas.core.arrays.string_ import StringDtype
from pandas.core.arrays.string_arrow import ArrowStringArray
from pandas.core.indexes.api import ensure_index_from_sequences

from pandas.io.common import (
    ReplayHandle,
    can_rewind,
    dedup_names,
    is_potential_multi_index,
    rewound,
)
from pandas.io.parsers.base_parser import (
    ParserBase,
    ParserError,
    date_converter,
    evaluate_callable_usecols,
    is_index_col,
    validate_parse_dates_presence,
)

if TYPE_CHECKING:
    from collections.abc import (
        Hashable,
        Mapping,
        Sequence,
    )
    from typing import IO

    from pandas._typing import (
        AnyArrayLike,
        ArrayLike,
        DtypeArg,
        DtypeObj,
        ReadCsvBuffer,
        SequenceT,
    )

    from pandas import (
        Index,
        MultiIndex,
    )


class CParserWrapper(ParserBase):
    low_memory: bool
    _reader: parsers.TextReader
    _exhausted: bool
    # When False, _read_arrays() leaves deferred string columns as raw pending
    # handles for the caller to materialize (one chunked ExtensionArray per
    # column, e.g. post-gather in a parallel read).
    wrap_deferred: bool = True

    def __init__(self, src: ReadCsvBuffer[str], **kwds) -> None:
        super().__init__(kwds)
        self.kwds = kwds
        kwds = kwds.copy()

        self.low_memory = kwds.pop("low_memory", False)
        self._exhausted = False

        # #2442
        kwds["allow_leading_cols"] = self.index_col is not False

        # GH20529, validate usecol arg before TextReader
        kwds["usecols"] = self.usecols

        # Have to pass int, would break tests using TextReader directly otherwise :(
        kwds["on_bad_lines"] = self.on_bad_lines.value

        for key in (
            "storage_options",
            "encoding",
            "memory_map",
            "compression",
        ):
            kwds.pop(key, None)

        kwds["dtype"] = ensure_dtype_objs(kwds.get("dtype", None))
        if "dtype_backend" not in kwds or kwds["dtype_backend"] is lib.no_default:
            kwds["dtype_backend"] = "numpy"
        if kwds["dtype_backend"] == "pyarrow":
            # Fail here loudly instead of in cython after reading
            import_optional_dependency("pyarrow")
        # Kept so a low_memory read can re-read diverged columns; see
        # _reread_diverged.  A caller can hand over a handle it has already
        # advanced, so the re-read starts where this read began, not at byte 0.
        self._reader_kwds = kwds
        self._src: ReadCsvBuffer[str] | IO[Any]
        self._src_start: int | None
        if isinstance(src, ReplayHandle):
            # sep=None sniffed the first lines; replay the handle underneath
            self._src, self._src_start = src.handle, src.start
        else:
            self._src = src
            try:
                self._src_start = src.tell()
            except (AttributeError, OSError, ValueError):
                self._src_start = None
        self._reader = parsers.TextReader(src, **kwds)
        # Let the pyarrow string fast path return raw pending-column handles;
        # _read_arrays() wraps them into one ExtensionArray per column at the end.
        self._reader.defer_pa_wrap = True

        self.unnamed_cols = self._reader.unnamed_cols

        passed_names = self.names is None

        if self._reader.header is None:
            self.names = None
        else:
            # index_col counts positions within usecols, but the header rows
            # cover every column of the file
            file_index_col = None
            if (
                len(self._reader.header) > 1
                and self.usecols_dtype == "integer"
                and self.index_col is not None
            ):
                used = sorted(self.usecols)
                if (
                    used[0] >= 0
                    and used[-1] < len(self._reader.header[0])
                    and all(ic < len(used) for ic in self.index_col)
                ):
                    file_index_col = [used[ic] for ic in self.index_col]
            (
                self.names,
                self.index_names,
                self.col_names,
                passed_names,
            ) = self._extract_multi_indexer_columns(
                self._reader.header,
                self.index_names,
                passed_names,
                index_col=file_index_col,
            )

        if self.names is None:
            self.names = list(range(self._reader.table_width))

        # gh-9755
        #
        # need to set orig_names here first
        # so that proper indexing can be done
        # with _set_noconvert_columns
        #
        # once names has been filtered, we will
        # then set orig_names again to names
        self.orig_names = self.names[:]

        if self.usecols:
            usecols = evaluate_callable_usecols(self.usecols, self.orig_names)

            # GH 14671
            # assert for mypy, orig_names is List or None, None would error in issubset
            assert self.orig_names is not None
            if self.usecols_dtype == "string" and not set(usecols).issubset(
                self.orig_names
            ):
                self._validate_usecols_names(usecols, self.orig_names)

            if len(self.names) > len(usecols):
                self.names = [
                    n
                    for i, n in enumerate(self.names)
                    if (i in usecols or n in usecols)
                ]

            if len(self.names) < len(usecols):
                self._validate_usecols_names(
                    usecols,
                    self.names,
                )

        validate_parse_dates_presence(self.parse_dates, self.names)
        self._set_noconvert_columns()

        self.orig_names = self.names

        if self._reader.leading_cols == 0 and is_index_col(self.index_col):
            (
                index_names,
                self.names,
                self.index_col,
            ) = self._clean_index_names(
                self.names,
                self.index_col,
            )

            if self.index_names is None:
                self.index_names = index_names

        if self._reader.header is None and not passed_names:
            assert self.index_names is not None
            self.index_names = [None] * len(self.index_names)

        self._implicit_index = self._reader.leading_cols > 0

    def close(self) -> None:
        # close handles opened by C parser
        try:
            self._reader.close()
        except ValueError:
            pass

    def _set_noconvert_columns(self) -> None:
        """
        Set the columns that should not undergo dtype conversions.

        Currently, any column that is involved with date parsing will not
        undergo such conversions.
        """
        assert self.orig_names is not None
        # error: Cannot determine type of 'names'

        # much faster than using orig_names.index(x) xref GH#44106
        names_dict = {x: i for i, x in enumerate(self.orig_names)}  # pyright: ignore[reportOptionalIterable]
        col_indices = [names_dict[x] for x in self.names]  # pyright: ignore[reportOptionalIterable]
        noconvert_columns = self._set_noconvert_dtype_columns(
            col_indices,
            self.names,
        )
        for col in noconvert_columns:
            self._reader.set_noconvert(col)

        # Mark parse_dates columns so the C parser can try to emit datetime64
        # directly, skipping the Python-str ndarray round-trip. In low_memory
        # mode the C parser keeps raw-byte receipts per chunk so a fallback in
        # any chunk restores the whole column to the object-string path.
        # With a list parse_dates, noconvert_columns is exactly the resolved
        # parse_dates targets (integer colspecs usecols-relative, matching
        # _do_date_conversions).
        # Not with implicit-index files (leading_cols > 0): noconvert indices
        # are not shifted by leading_cols, so the fastpath gate in
        # _convert_tokens cannot line up with them.
        if isinstance(self.parse_dates, list) and self._reader.leading_cols == 0:
            for col_idx in noconvert_columns:
                name = self.orig_names[col_idx]
                require_consistent = self._parse_dates_fastpath_strictness(name)
                if require_consistent is not None:
                    self._reader.set_datetime_convert(col_idx, require_consistent)

    def _parse_dates_fastpath_strictness(self, name: Hashable) -> bool | None:
        """
        Decide whether a parse_dates column is a candidate for the direct
        char-buffer -> datetime64 fastpath, returning None if not, otherwise
        whether the fastpath must require a single consistent format.

        With date_format=None, to_datetime infers one format from the first
        value and rejects rows that deviate, so the fastpath must do the same;
        with date_format="ISO8601" mixed ISO8601 layouts are allowed.
        """
        if self.dayfirst:
            return None
        date_format = self.date_format
        if isinstance(date_format, dict):
            date_format = date_format.get(name)
        if date_format is None:
            return True
        if date_format == "ISO8601":
            return False
        # If a specific format is supplied, let the existing path handle it.
        # A future extension could detect ISO-shaped formats here.
        return None

    def _low_memory_column_labels(
        self, chunks: list[dict[int, ArrayLike]]
    ) -> dict[int, Hashable]:
        """
        Map the field positions ``read_low_memory`` keys its chunks by to labels.

        The positions are those of the source row, so they skip whatever
        ``usecols`` dropped and start past a leading implicit index column.
        ``orig_names`` holds exactly the named columns that remain, in the same
        order, which is how ``read`` renames these keys further down.  A leading
        implicit index column has no name of its own and maps to ``None``.
        """
        assert self.orig_names is not None
        positions = sorted(chunks[0])
        named = dict(
            zip(
                positions[self._reader.leading_cols :],
                self.orig_names,
                strict=False,
            )
        )
        return {position: named.get(position) for position in positions}

    def _reread_diverged(
        self, chunks: list[dict[int, ArrayLike]], nrows: int | None
    ) -> dict[int, ArrayLike]:
        """
        Re-read the columns whose low_memory chunks inferred different dtypes.

        Each chunk infers its dtype on its own, and concatenating chunks that
        disagree can lose precision (int64 and uint64 give float64) or mix
        ``1`` and ``"1"`` in one object column (GH#68706).  Converting those
        columns over the whole read gives what ``low_memory=False`` gives.

        Returns the re-read columns keyed by field position.  Columns left out,
        e.g. because the source cannot be replayed, are concatenated as before,
        with the mixed-types warning where that gives ``object``.
        """
        # A later chunk of an iterating read does not start where the source
        # did, so replaying the source would splice in the wrong rows.
        if len(chunks) < 2 or not self._first_chunk or self._src_start is None:
            return {}
        if callable(self._reader_kwds.get("skiprows")):
            # it may not pick the same rows twice, e.g. random sampling
            return {}
        diverged = [
            key
            for key in chunks[0]
            if _chunk_dtypes_diverge([chunk[key] for chunk in chunks])
        ]
        if not diverged:
            return {}
        src = self._src
        if not can_rewind(src):
            return {}
        try:
            with rewound(src, self._src_start):
                # The first pass already reported anything this one would warn
                # about, e.g. a bad line, including in a multi-row header.
                reader = parsers.TextReader(src, **self._reader_kwds, warning_sink=[])
                reader.convert_only = set(diverged)
                try:
                    result = reader.read(nrows)
                finally:
                    reader.close()
        except OSError:
            return {}
        nrows_read = sum(len(next(iter(chunk.values()))) for chunk in chunks)
        if any(len(values) != nrows_read for values in result.values()):
            # the source changed between the passes, e.g. a log being appended to
            return {}
        return result

    def _read_arrays(
        self,
        nrows: int | None = None,
    ) -> tuple[
        Index | MultiIndex | None,
        Sequence[Hashable] | MultiIndex,
        Mapping[Hashable, AnyArrayLike],
    ]:
        index: Index | MultiIndex | None
        column_names: Sequence[Hashable] | MultiIndex
        if self._exhausted:
            # Exhausting the reader closed it, so calling into the C reader
            # again would raise instead of signalling the end of the data.
            raise StopIteration
        try:
            if self.low_memory:
                chunks = self._reader.read_low_memory(nrows)
                labels = self._low_memory_column_labels(chunks)
                rereads = self._reread_diverged(chunks, nrows)
                for chunk in chunks:
                    for key in rereads:
                        del chunk[key]
                # destructive to chunks
                data = _concatenate_chunks(chunks, labels)
                data.update(rereads)
                # GH#56044 category-dtype inference is deferred until after
                #  concatenation so all chunks agree
                self._reader._maybe_infer_categoricals(data)
            else:
                data = self._reader.read(nrows)
                if self.wrap_deferred:
                    data = {
                        key: _wrap_deferred_pa(values) for key, values in data.items()
                    }
        except StopIteration:
            if self._first_chunk:
                self._first_chunk = False
                # assert for mypy, orig_names is List or None, None would error in
                # list(...) in dedup_names
                assert self.orig_names is not None
                names = dedup_names(
                    self.orig_names,
                    is_potential_multi_index(self.orig_names, self.index_col),
                )
                index, columns, col_dict = self._get_empty_meta(
                    names,
                    dtype=self.dtype,
                )
                # error: Incompatible types in assignment (expression has type
                # "list[Hashable] | MultiIndex", variable has type "list[Hashable]")
                columns = self._maybe_make_multi_index_columns(  # type: ignore[assignment]
                    columns, self.col_names
                )

                columns = _filter_usecols(self.usecols, columns)
                columns_set = set(columns)

                col_dict = {k: v for k, v in col_dict.items() if k in columns_set}

                return index, columns, col_dict

            else:
                self._exhausted = True
                self.close()
                raise

        # Done with first read, next time raise StopIteration
        self._first_chunk = False

        names = self.names

        if self._reader.leading_cols:
            # implicit index, no index names
            arrays = []

            if self.index_col and self._reader.leading_cols != len(self.index_col):
                raise ParserError(
                    "Could not construct index. Requested to use "
                    f"{len(self.index_col)} number of columns, but "
                    f"{self._reader.leading_cols} left to parse."
                )

            for i in range(self._reader.leading_cols):
                if self.index_col is None:
                    values = data.pop(i)
                else:
                    values = data.pop(self.index_col[i])

                if self._should_parse_dates(i):
                    values = date_converter(
                        values,
                        col=(
                            self.index_names[i]
                            if self.index_names is not None
                            else None
                        ),
                        dayfirst=self.dayfirst,
                        cache_dates=self.cache_dates,
                        date_format=self.date_format,
                    )
                arrays.append(values)

            index = ensure_index_from_sequences(arrays)

            names = _filter_usecols(self.usecols, names)

            names = dedup_names(names, is_potential_multi_index(names, self.index_col))

            # rename dict keys
            data_tups = sorted(data.items())
            data = {k: v for k, (i, v) in zip(names, data_tups, strict=True)}

            date_data = self._do_date_conversions(names, data)

            # maybe create a mi on the columns
            column_names = self._maybe_make_multi_index_columns(names, self.col_names)

        else:
            # rename dict keys
            data_tups = sorted(data.items())

            # ugh, mutation

            # assert for mypy, orig_names is List or None, None would error in list(...)
            assert self.orig_names is not None
            names = list(self.orig_names)
            names = dedup_names(names, is_potential_multi_index(names, self.index_col))

            names = _filter_usecols(self.usecols, names)

            # columns as list
            alldata = [x[1] for x in data_tups]
            if self.usecols is None:
                self._check_data_length(names, alldata)

            data = {k: v for k, (i, v) in zip(names, data_tups, strict=False)}

            date_data = self._do_date_conversions(names, data)
            index, column_names = self._make_index(alldata, names)

        return index, column_names, date_data


def _filter_usecols(usecols, names: SequenceT) -> SequenceT | list[Hashable]:
    # hackish
    usecols = evaluate_callable_usecols(usecols, names)
    if usecols is not None and len(names) != len(usecols):
        return [name for i, name in enumerate(names) if i in usecols or name in usecols]
    return names


def _pa_arrays_to_ea(arrs) -> ArrayLike:
    """
    Build one ExtensionArray from the pending string columns returned by
    the deferred TextReader string fast path (``defer_pa_wrap``).

    The fast path emits ``large_string`` for the default string dtype and
    ``string`` for ``dtype_backend="pyarrow"``, so the arrow type determines
    the target ExtensionArray.
    """
    import pyarrow as pa

    chunked = pa.chunked_array([pending.materialize() for pending in arrs])
    if pa.types.is_large_string(chunked.type):
        return ArrowStringArray(chunked, dtype=StringDtype(na_value=np.nan))
    return ArrowExtensionArray(chunked)


def _wrap_deferred_pa(values):
    """Wrap a pending string column from the deferred fast path; pass through
    everything else."""
    if isinstance(values, parsers._PendingStringColumn):
        return _pa_arrays_to_ea([values])
    return values


def _harmonize_empty_categories(arrs: list[ArrayLike]) -> list[ArrayLike]:
    """
    Give chunks that inferred no categories the others' categories dtype.

    GH#56044 a chunk that is entirely NA yields empty object-dtype categories
    where a populated chunk yields string ones, which union_categoricals
    rejects.  When every chunk is empty there is nothing to match, so an
    all-NA column keeps its object categories.
    """
    populated = {arr.categories.dtype for arr in arrs if len(arr.categories)}  # type: ignore[union-attr]
    if len(populated) != 1:
        return arrs
    cat_dtype = populated.pop()
    return [
        arr
        if len(arr.categories)  # type: ignore[union-attr]
        else arr.set_categories(arr.categories.astype(cat_dtype))  # type: ignore[union-attr]
        for arr in arrs
    ]


def _chunk_dtypes_diverge(arrs: list[ArrayLike]) -> bool:
    """
    Whether concatenating these chunks of one column can differ from
    converting the column in one pass; see CParserWrapper._reread_diverged.
    """
    dtypes = {arr.dtype for arr in arrs}
    if len(dtypes) == 1:
        return False
    if any(isinstance(dtype, CategoricalDtype) for dtype in dtypes):
        # union_categoricals reconciles these; see _concatenate_chunks
        return False
    # An all-NA chunk infers float64, which concatenates with text chunks to
    # what one pass gives; re-reading for it would double peak memory.
    rest = [
        arr for arr in arrs if not (arr.dtype == np.float64 and np.isnan(arr).all())
    ]
    if (
        rest
        and len({arr.dtype for arr in rest}) == 1
        and all(
            isinstance(arr.dtype, StringDtype)
            or (
                isinstance(arr, np.ndarray)
                and arr.dtype == object
                and lib.is_string_array(arr, skipna=True)
            )
            for arr in rest
        )
    ):
        return False
    # Signed ints next to floats concatenate to the float a one-pass read gives.
    return not all(dtype.kind in "if" for dtype in dtypes)


def _concatenate_chunks(
    chunks: list[dict[int, ArrayLike]],
    column_names: Sequence[Hashable] | Mapping[int, Hashable],
    warn_mixed: bool = True,
) -> dict[Any, ArrayLike]:
    """
    Concatenate chunks of data read with low_memory=True.

    The tricky part is handling Categoricals, where different chunks
    may have different inferred categories.

    ``column_names`` names the keys of ``chunks`` for the mixed-dtype warning,
    so it has to be indexable by whatever those keys are: the low_memory reader
    keys its chunks by field position and passes a mapping keyed the same way,
    while the parallel reader keys its own by name.

    ``warn_mixed=False`` suppresses the mixed-dtype warning; the parallel
    reader gathers byte-range chunks (not low_memory row chunks), so a
    column's cross-chunk dtype has already been reconciled by the caller.
    """
    names = list(chunks[0].keys())
    warning_columns = []

    result: dict[Any, ArrayLike] = {}
    for name in names:
        arrs = [chunk.pop(name) for chunk in chunks]

        # The homogeneous case (every chunk a pending string column from the
        # deferred fast path) combines zero-copy into a single chunked
        # ExtensionArray; mixed cases (e.g. earlier chunks inferred numeric)
        # wrap each pending column and fall through to the regular concat
        # below.
        if isinstance(arrs[0], parsers._PendingStringColumn):
            if all(isinstance(arr, parsers._PendingStringColumn) for arr in arrs):
                result[name] = _pa_arrays_to_ea(arrs)
                continue
            arrs = [_wrap_deferred_pa(arr) for arr in arrs]
        elif any(isinstance(arr, parsers._PendingStringColumn) for arr in arrs):
            arrs = [_wrap_deferred_pa(arr) for arr in arrs]

        # Check each arr for consistent types.
        dtypes = {a.dtype for a in arrs}
        non_cat_dtypes = {x for x in dtypes if not isinstance(x, CategoricalDtype)}

        dtype = dtypes.pop()
        if isinstance(dtype, CategoricalDtype):
            arrs = _harmonize_empty_categories(arrs)
            result[name] = union_categoricals(arrs, sort_categories=False)  # type: ignore[arg-type]
        else:
            result[name] = concat_compat(arrs)
            if len(non_cat_dtypes) > 1 and result[name].dtype == np.dtype(object):
                warning_columns.append((name, column_names[name]))

    if warning_columns and warn_mixed:
        warning_names = ", ".join(
            [
                f"{position}: {label}" if label is not None else f"{position}"
                for position, label in warning_columns
            ]
        )
        warning_message = " ".join(
            [
                f"Columns ({warning_names}) have mixed types. "
                f"Specify dtype option on import or set low_memory=False."
            ]
        )
        warnings.warn(warning_message, DtypeWarning, stacklevel=find_stack_level())
    return result


def ensure_dtype_objs(
    dtype: DtypeArg | dict[Hashable, DtypeArg] | None,
) -> DtypeObj | dict[Hashable, DtypeObj] | None:
    """
    Ensure we have either None, a dtype object, or a dictionary mapping to
    dtype objects.
    """
    if isinstance(dtype, defaultdict):
        # "None" not callable  [misc]
        default_dtype = pandas_dtype(dtype.default_factory())  # type: ignore[misc]
        dtype_converted: defaultdict[Hashable, DtypeObj] = defaultdict(
            lambda: default_dtype
        )
        for key in dtype.keys():
            dtype_converted[key] = pandas_dtype(dtype[key])
        return dtype_converted
    elif isinstance(dtype, dict):
        return {k: pandas_dtype(dtype[k]) for k in dtype}
    elif dtype is not None:
        return pandas_dtype(dtype)
    return dtype
