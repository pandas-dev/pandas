from typing import TYPE_CHECKING

from pandas._typing import (
    AggFuncType,
    AlignJoin,
    AnyAll,
    AnyArrayLike,
    ArrayLike,
    AstypeArg,
    Axes,
    Axis,
    ColspaceArgType,
    CompressionOptions,
    CorrelationMethod,
    CSVEngine,
    DropKeep,
    Dtype,
    DtypeArg,
    DtypeBackend,
    DtypeObj,
    ExcelWriterIfSheetExists,
    ExcelWriterMergeCells,
    FilePath,
    FillnaOptions,
    FloatFormatType,
    FormattersType,
    FromDictOrient,
    HTMLEngine,
    IgnoreRaise,
    IndexLabel,
    InterpolateOptions,
    IntervalClosedType,
    IntervalLeftRight,
    JoinHow,
    JoinValidate,
    JSONEngine,
    JSONSerializable,
    ListLike,
    MergeHow,
    MergeValidate,
    NaPosition,
    NsmallestNlargestKeep,
    OpenFileErrors,
    Ordered,
    ParquetCompressionOptions,
    QuantileInterpolation,
    ReadBuffer,
    ReadCsvBuffer,
    ReadPickleBuffer,
    ReindexMethod,
    Scalar,
    ScalarIndexer,
    SequenceIndexer,
    SequenceNotStr,
    SliceType,
    SortKind,
    StorageOptions,
    Suffixes,
    TakeIndexer,
    TimeAmbiguous,
    TimedeltaConvertibleTypes,
    TimeGrouperOrigin,
    TimeNonexistent,
    TimestampConvertibleTypes,
    TimeUnit,
    ToStataByteorder,
    ToTimestampHow,
    UpdateJoin,
    UsecolsArgType,
    WindowingRankType,
    WriteBuffer,
    WriteExcelBuffer,
    XMLEngine,
)

__all__ = [
    "AggFuncType",
    "AlignJoin",
    "AnyAll",
    "AnyArrayLike",
    "ArrayLike",
    "AstypeArg",
    "Axes",
    "Axis",
    "CSVEngine",
    "ColspaceArgType",
    "CompressionOptions",
    "CorrelationMethod",
    "DropKeep",
    "Dtype",
    "DtypeArg",
    "DtypeBackend",
    "DtypeObj",
    "ExcelWriterIfSheetExists",
    "ExcelWriterMergeCells",
    "FilePath",
    "FillnaOptions",
    "FloatFormatType",
    "FormattersType",
    "FromDictOrient",
    "HTMLEngine",
    "IgnoreRaise",
    "IndexLabel",
    "InterpolateOptions",
    "IntervalClosedType",
    "IntervalLeftRight",
    "JSONEngine",
    "JSONSerializable",
    "JoinHow",
    "JoinValidate",
    "ListLike",
    "MergeHow",
    "MergeValidate",
    "NaPosition",
    "NsmallestNlargestKeep",
    "OpenFileErrors",
    "Ordered",
    "ParquetCompressionOptions",
    "QuantileInterpolation",
    "ReadBuffer",
    "ReadCsvBuffer",
    "ReadPickleBuffer",
    "ReindexMethod",
    "Scalar",
    "ScalarIndexer",
    "SequenceIndexer",
    "SequenceNotStr",
    "SliceType",
    "SortKind",
    "StorageOptions",
    "Suffixes",
    "TakeIndexer",
    "TimeAmbiguous",
    "TimeGrouperOrigin",
    "TimeNonexistent",
    "TimeUnit",
    "TimedeltaConvertibleTypes",
    "TimestampConvertibleTypes",
    "ToStataByteorder",
    "ToTimestampHow",
    "UpdateJoin",
    "UsecolsArgType",
    "WindowingRankType",
    "WriteBuffer",
    "WriteExcelBuffer",
    "XMLEngine",
]

if TYPE_CHECKING:
    # GH#72566 annotating with a deprecated name has to keep working until it is
    # removed. Binding these unconditionally would make them public again.
    HTMLFlavors = HTMLEngine
    XMLParsers = XMLEngine
else:
    # would otherwise land in the public namespace; see test_api_typing_aliases
    del TYPE_CHECKING

    def __getattr__(name: str) -> object:
        deprecated = {"HTMLFlavors": "HTMLEngine", "XMLParsers": "XMLEngine"}
        if name in deprecated:
            # imported here rather than at module level, which would expose
            # them as pandas.api.typing.aliases attributes
            import warnings

            from pandas.errors import Pandas4Warning

            new = deprecated[name]
            warnings.warn(
                f"pandas.api.typing.aliases.{name} is deprecated and will be "
                f"removed in a future version. Use "
                f"pandas.api.typing.aliases.{new} instead.",
                Pandas4Warning,
                stacklevel=2,
            )
            return globals()[new]
        raise AttributeError(
            f"module 'pandas.api.typing.aliases' has no attribute '{name}'"
        )
