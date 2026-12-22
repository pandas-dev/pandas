"""
Module for formatting output data into CSV files.
"""

from __future__ import annotations

from collections.abc import (
    Callable,
    Hashable,
    Iterable,
    Iterator,
    Sequence,
)
import csv as csvlib
import os
from typing import (
    TYPE_CHECKING,
    Any,
    cast,
)

import numpy as np

from pandas._libs import (
    lib,
    writers as libwriters,
)
from pandas._libs.tslibs import get_resolution
from pandas.util._decorators import cache_readonly

from pandas.core.dtypes.generic import (
    ABCCategoricalIndex,
    ABCDatetimeIndex,
    ABCIndex,
    ABCMultiIndex,
    ABCPeriodIndex,
    ABCTimedeltaIndex,
)
from pandas.core.dtypes.missing import notna

from pandas.core.arrays import (
    Categorical,
    DatetimeArray,
    TimedeltaArray,
)
from pandas.core.indexes.api import Index

from pandas.io.common import get_handle

if TYPE_CHECKING:
    from pandas._libs.tslibs import Timestamp
    from pandas._typing import (
        ArrayLike,
        Axes,
        CompressionOptions,
        FilePath,
        FloatFormatType,
        IndexLabel,
        SequenceNotStr,
        StorageOptions,
        WriteBuffer,
        npt,
    )

    from pandas.io.formats.format import DataFrameFormatter


_DEFAULT_CHUNKSIZE_CELLS = 100_000

ChunkFormatter = Callable[[slice], "npt.NDArray[np.object_]"]


def _is_blank(val: object) -> bool:
    return val is None or (isinstance(val, str) and not val)


class CSVFormatter:
    cols: npt.NDArray[np.object_]

    def __init__(
        self,
        formatter: DataFrameFormatter,
        path_or_buf: FilePath | WriteBuffer[str] | WriteBuffer[bytes] = "",
        sep: str = ",",
        cols: Axes | None = None,
        index_label: IndexLabel | None = None,
        mode: str = "w",
        encoding: str | None = None,
        errors: str = "strict",
        compression: CompressionOptions = "infer",
        quoting: int | None = None,
        lineterminator: str | None = "\n",
        chunksize: int | None = None,
        quotechar: str | None = '"',
        date_format: str | None = None,
        doublequote: bool = True,
        escapechar: str | None = None,
        storage_options: StorageOptions | None = None,
    ) -> None:
        self.fmt = formatter

        self.obj = self.fmt.frame

        self.filepath_or_buffer = path_or_buf
        self.encoding = encoding
        self.compression: CompressionOptions = compression
        self.mode = mode
        self.storage_options = storage_options

        self.sep = sep
        self.index_label = self._initialize_index_label(index_label)
        self.errors = errors
        self.quoting = quoting or csvlib.QUOTE_MINIMAL
        self.doublequote = doublequote
        self.escapechar = escapechar
        self.quotechar = self._initialize_quotechar(quotechar)
        self.lineterminator = lineterminator or os.linesep
        self.date_format = date_format
        self.cols = self._initialize_columns(cols)
        self.chunksize = self._initialize_chunksize(chunksize)

    @property
    def na_rep(self) -> str:
        na_rep = self.fmt.na_rep
        assert na_rep is not lib.no_default  # to_csv always passes na_rep
        return na_rep

    @property
    def float_format(self) -> FloatFormatType | None:
        return self.fmt.float_format

    @property
    def decimal(self) -> str:
        return self.fmt.decimal

    @property
    def header(self) -> bool | SequenceNotStr[str]:
        return self.fmt.header

    @property
    def index(self) -> bool:
        return self.fmt.index

    def _initialize_index_label(self, index_label: IndexLabel | None) -> IndexLabel:
        if index_label is not False:
            if index_label is None:
                return self._get_index_label_from_obj()
            elif not isinstance(index_label, (list, tuple, np.ndarray, ABCIndex)):
                # given a string for a DF with Index
                return [index_label]
        return index_label

    def _get_index_label_from_obj(self) -> Sequence[Hashable]:
        if isinstance(self.obj.index, ABCMultiIndex):
            return self._get_index_label_multiindex()
        else:
            return self._get_index_label_flat()

    def _get_index_label_multiindex(self) -> Sequence[Hashable]:
        return [name or "" for name in self.obj.index.names]

    def _get_index_label_flat(self) -> Sequence[Hashable]:
        index_label = self.obj.index.name
        return [""] if index_label is None else [index_label]

    def _initialize_quotechar(self, quotechar: str | None) -> str | None:
        if self.quoting != csvlib.QUOTE_NONE or self.escapechar is not None:
            # prevents crash in _csv
            return quotechar
        return None

    @property
    def has_mi_columns(self) -> bool:
        return bool(isinstance(self.obj.columns, ABCMultiIndex))

    def _initialize_columns(
        self, cols: Iterable[Hashable] | None
    ) -> npt.NDArray[np.object_]:
        # validate mi options
        if self.has_mi_columns:
            if cols is not None:
                msg = "cannot specify cols with a MultiIndex on the columns"
                raise TypeError(msg)

        if cols is not None:
            self.obj = self.obj.loc[:, list(cols)]

        # update columns to include possible multiplicity of dupes
        # and make sure cols is just a list of labels
        new_cols = self.obj.columns
        return new_cols._get_values_for_csv(**self._number_format)

    def _initialize_chunksize(self, chunksize: int | None) -> int:
        if chunksize is None:
            return (_DEFAULT_CHUNKSIZE_CELLS // (len(self.cols) or 1)) or 1
        return int(chunksize)

    @property
    def _number_format(self) -> dict[str, Any]:
        """Dictionary used for storing number formatting settings."""
        return {
            "na_rep": self.na_rep,
            "float_format": self.float_format,
            "date_format": self.date_format,
            "quoting": self.quoting,
            "decimal": self.decimal,
        }

    @cache_readonly
    def data_index(self) -> Index:
        data_index = self.obj.index
        if (
            isinstance(data_index, (ABCDatetimeIndex, ABCPeriodIndex))
            and self.date_format is not None
        ):
            # Preserve PeriodIndex warnings and platform-specific early-year output.
            use_scalar = isinstance(data_index, ABCPeriodIndex)
            if isinstance(data_index, ABCDatetimeIndex) and data_index.unit != "ns":
                use_scalar = cast("Timestamp", data_index.min()).year < 1000
            if use_scalar:
                data_index = Index(
                    [
                        x.strftime(self.date_format) if notna(x) else ""
                        for x in data_index
                    ]
                )
            else:
                data_index = Index(
                    data_index._get_values_for_csv(
                        date_format=self.date_format, na_rep=""
                    )
                )
        elif isinstance(data_index, ABCMultiIndex):
            data_index = data_index.remove_unused_levels()
        return data_index

    @property
    def nlevels(self) -> int:
        if self.index:
            return getattr(self.data_index, "nlevels", 1)
        else:
            return 0

    @property
    def _has_aliases(self) -> bool:
        return isinstance(self.header, (tuple, list, np.ndarray, ABCIndex))

    @property
    def _need_to_save_header(self) -> bool:
        return bool(self._has_aliases or self.header)

    @property
    def write_cols(self) -> SequenceNotStr[Hashable]:
        if self._has_aliases:
            assert not isinstance(self.header, bool)
            if len(self.header) != len(self.cols):
                raise ValueError(
                    f"Writing {len(self.cols)} cols but got {len(self.header)} aliases"
                )
            return self.header
        else:
            # self.cols is an ndarray derived from Index._get_values_for_csv,
            #  so its entries are strings, i.e. hashable
            return cast("SequenceNotStr[Hashable]", self.cols)

    @property
    def encoded_labels(self) -> list[Hashable]:
        encoded_labels: list[Hashable] = []

        if self.index and self.index_label:
            assert isinstance(self.index_label, Sequence)
            encoded_labels = list(self.index_label)

        if not self.has_mi_columns or self._has_aliases:
            encoded_labels += list(self.write_cols)

        return encoded_labels

    def save(self) -> None:
        """
        Create the writer & save.
        """
        # apply compression and byte/text conversion
        with get_handle(
            self.filepath_or_buffer,
            self.mode,
            encoding=self.encoding,
            errors=self.errors,
            compression=self.compression,
            storage_options=self.storage_options,
        ) as handles:
            # Note: self.encoding is irrelevant here
            # error: Argument "quoting" to "writer" has incompatible type "int";
            # expected "Literal[0, 1, 2, 3]"
            self.writer = csvlib.writer(
                handles.handle,
                lineterminator=self.lineterminator,
                delimiter=self.sep,
                quoting=self.quoting,  # type: ignore[arg-type]
                doublequote=self.doublequote,
                escapechar=self.escapechar,
                quotechar=self.quotechar,
            )

            self._save()

    def _save(self) -> None:
        if self._need_to_save_header:
            self._save_header()
        self._save_body()

    def _save_header(self) -> None:
        if not self.has_mi_columns or self._has_aliases:
            self.writer.writerow(self.encoded_labels)
        else:
            for row in self._generate_multiindex_header_rows():
                self.writer.writerow(row)

    def _generate_multiindex_header_rows(self) -> Iterator[list[Hashable]]:
        columns = self.obj.columns
        for i in range(columns.nlevels):
            # we need at least 1 index column to write our col names
            col_line = []
            if self.index:
                # name is the first column
                col_line.append(columns.names[i])

                if isinstance(self.index_label, list) and len(self.index_label) > 1:
                    col_line.extend([""] * (len(self.index_label) - 1))

            col_line.extend(columns._get_level_values(i))
            yield col_line

        if self.encoded_labels and set(self.encoded_labels) != {""}:
            yield self.encoded_labels + [""] * len(columns)
        elif self.index and self._first_row_reads_as_index_line():
            # Otherwise skip the all-blank index line, unless read_csv would
            # then take the first data row for it (GH#21995).
            yield [""] * len(col_line)

    def _first_row_reads_as_index_line(self) -> bool:
        # Mirrors read_csv, which takes the line after a multi-row header as
        # index names when it has at least as many blanks as non-index fields.
        if len(self.obj) == 0:
            return False
        res = self.obj.iloc[:1]._get_values_for_csv(**self._number_format)
        num_blank = sum(_is_blank(arr[0]) for arr in res._iter_column_arrays())
        index_values = self.data_index[:1]._get_values_for_csv(**self._number_format)
        if self.nlevels > 1:
            num_blank += sum(_is_blank(val) for val in index_values[0])
        else:
            num_blank += _is_blank(index_values[0])
        return len(res.columns) <= num_blank

    def _get_chunk_formatter(self, values: ArrayLike) -> ChunkFormatter | None:
        """
        Return a callable formatting ``values[slicer]`` the way ``values`` as a whole
        would be formatted, or None if per-chunk formatting already gives that result.

        datetime64 and timedelta64 values choose their string format from the whole
        array they are given, so formatting chunk by chunk can mix formats within a
        column (GH#55481).
        """
        if isinstance(values, Categorical) and values.categories.dtype.kind in "Mm":
            # the same values get_values_for_csv formats (GH#40754), NaT for missing
            values = values.to_dense()

        if isinstance(values, TimedeltaArray):
            # date_format does not apply to timedelta64
            from pandas.io.formats.format import get_format_timedelta64

            # the format is fixed from the whole array here
            formatter = np.frompyfunc(get_format_timedelta64(values, self.na_rep), 1, 1)
            ndarray = values._ndarray
            return lambda slicer: formatter(ndarray[slicer])

        if not isinstance(values, DatetimeArray) or self.date_format is not None:
            # an explicit date_format does not depend on the data
            return None

        # the default format depends only on the resolution of the values (and
        #  whether they are tz-aware), so fix it from the whole column
        resolution = get_resolution(values.asi8, tz=values.tz, reso=values._creso)
        na_rep = self.na_rep
        return lambda slicer: values[slicer]._format_native_types(
            na_rep=na_rep, resolution=resolution
        )

    def _save_body(self) -> None:
        nrows = len(self.data_index)
        chunks = (nrows // self.chunksize) + 1

        # GH#55481: when writing in more than one chunk, fix the datetime64 and
        #  timedelta64 formats from the whole column instead of each chunk
        col_formatters: dict[int, ChunkFormatter] = {}
        index_formatter = None
        if nrows > self.chunksize:
            for i, values in enumerate(self.obj._iter_column_arrays()):
                formatter = self._get_chunk_formatter(values)
                if formatter is not None:
                    col_formatters[i] = formatter
            if self.nlevels != 0 and isinstance(
                self.data_index,
                (ABCCategoricalIndex, ABCDatetimeIndex, ABCTimedeltaIndex),
            ):
                # other indexes do not need it, and a RangeIndex would be materialized
                index_formatter = self._get_chunk_formatter(self.data_index._values)

        for i in range(chunks):
            start_i = i * self.chunksize
            end_i = min(start_i + self.chunksize, nrows)
            if start_i >= end_i:
                break
            self._save_chunk(start_i, end_i, col_formatters, index_formatter)

    def _save_chunk(
        self,
        start_i: int,
        end_i: int,
        col_formatters: dict[int, ChunkFormatter] | None = None,
        index_formatter: ChunkFormatter | None = None,
    ) -> None:
        # create the data for a chunk
        slicer = slice(start_i, end_i)

        if col_formatters:
            ncols = len(self.obj.columns)
            others = [i for i in range(ncols) if i not in col_formatters]
            res = self.obj.iloc[slicer, others]._get_values_for_csv(
                **self._number_format
            )
            other_data = res._iter_column_arrays()
            data = [
                col_formatters[i](slicer) if i in col_formatters else next(other_data)
                for i in range(ncols)
            ]
        else:
            df = self.obj.iloc[slicer]
            res = df._get_values_for_csv(**self._number_format)
            data = list(res._iter_column_arrays())

        ix: np.ndarray
        if index_formatter is not None:
            ix = index_formatter(slicer)
        elif self.nlevels != 0:
            ix = self.data_index[slicer]._get_values_for_csv(**self._number_format)
        else:
            ix = np.empty(end_i - start_i)
        libwriters.write_csv_rows(
            data,
            ix,
            self.nlevels,
            self.cols,
            self.writer,
        )
