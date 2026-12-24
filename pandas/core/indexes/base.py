from __future__ import annotations

from collections import abc
from copy import deepcopy
from datetime import (
    datetime,
    tzinfo,
)
import functools
from itertools import zip_longest
import operator
import os
import reprlib
import sys
from typing import (
    TYPE_CHECKING,
    Any,
    ClassVar,
    Literal,
    NoReturn,
    Self,
    SupportsIndex,
    cast,
    final,
    overload,
)
import warnings

import numpy as np

from pandas._config import (
    is_nan_na,
    using_string_dtype,
)
from pandas._config.config import _global_config as config

from pandas._libs import (
    NaT,
    algos as libalgos,
    index as libindex,
    lib,
    writers,
)
from pandas._libs.internals import BlockValuesRefs
import pandas._libs.join as libjoin
from pandas._libs.lib import (
    is_datetime_array,
    no_default,
)
from pandas._libs.missing import (
    NA,
    checknull,
    is_matching_na,
)
from pandas._libs.tslibs import (
    Period,
    Timestamp,
    tz_compare,
)
from pandas._libs.tslibs.parsing import parse_datetime_string_with_reso
from pandas.compat.numpy import function as nv
from pandas.errors import (
    DuplicateLabelError,
    InvalidIndexError,
    Pandas4Warning,
)
from pandas.util._decorators import (
    cache_readonly,
    deprecate_nonkeyword_arguments,
    set_module,
)
from pandas.util._exceptions import (
    find_stack_level,
    rewrite_exception,
)
from pandas.util._validators import (
    validate_min_count,
    validate_scalar_ascending,
)

from pandas.core.dtypes.astype import (
    astype_array,
    astype_is_view,
)
from pandas.core.dtypes.cast import (
    LossySetitemError,
    can_hold_element,
    common_dtype_categorical_compat,
    construct_1d_object_array_from_listlike,
    find_result_type,
    infer_dtype_from,
    maybe_unbox_numpy_scalar,
    np_can_hold_element,
)
from pandas.core.dtypes.common import (
    ensure_int64,
    ensure_object,
    ensure_platform_int,
    is_any_real_numeric_dtype,
    is_bool_dtype,
    is_ea_or_datetimelike_dtype,
    is_float,
    is_hashable,
    is_integer,
    is_iterator,
    is_list_like,
    is_numeric_dtype,
    is_object_dtype,
    is_scalar,
    is_signed_integer_dtype,
    is_string_dtype,
    needs_i8_conversion,
    pandas_dtype,
    validate_all_hashable,
)
from pandas.core.dtypes.concat import concat_compat
from pandas.core.dtypes.dtypes import (
    ArrowDtype,
    CategoricalDtype,
    DatetimeTZDtype,
    ExtensionDtype,
    IntervalDtype,
    PeriodDtype,
    SparseDtype,
)
from pandas.core.dtypes.generic import (
    ABCCategoricalIndex,
    ABCDataFrame,
    ABCDatetimeIndex,
    ABCIntervalIndex,
    ABCMultiIndex,
    ABCPeriodIndex,
    ABCRangeIndex,
    ABCSeries,
    ABCTimedeltaIndex,
)
from pandas.core.dtypes.inference import is_dict_like
from pandas.core.dtypes.missing import (
    array_equivalent,
    is_valid_na_for_dtype,
    isna,
)

from pandas.core import (
    arraylike,
    nanops,
    ops,
)
from pandas.core.accessor import Accessor
import pandas.core.algorithms as algos
from pandas.core.array_algos.putmask import validate_putmask
from pandas.core.arrays import (
    ArrowExtensionArray,
    BaseMaskedArray,
    Categorical,
    DatetimeArray,
    ExtensionArray,
    PeriodArray,
    TimedeltaArray,
)
from pandas.core.arrays.floating import FloatingDtype
from pandas.core.arrays.string_ import (
    StringArray,
    StringDtype,
)
from pandas.core.base import (
    IndexOpsMixin,
    PandasObject,
)
import pandas.core.common as com
from pandas.core.construction import (
    ensure_wrapped_if_datetimelike,
    extract_array,
    sanitize_array,
    warn_compound_dtype,
    warn_non_native_byteorder,
)
from pandas.core.indexers import (
    disallow_ndim_indexing,
    is_valid_positional_slice,
)
from pandas.core.indexes.frozen import FrozenList
from pandas.core.missing import clean_reindex_fill_method
from pandas.core.ops import get_op_result_name
from pandas.core.sorting import (
    ensure_key_mapped,
    get_group_index_sorter,
    nargsort,
)
from pandas.core.strings.accessor import StringMethods

from pandas.io.formats.printing import (
    PrettyDict,
    default_pprint,
    format_object_summary,
    get_adjustment,
)

if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Hashable,
        Iterable,
        Mapping,
        Sequence,
    )

    from pandas._typing import (
        AnyAll,
        ArrayLike,
        Axes,
        Axis,
        AxisInt,
        DropKeep,
        Dtype,
        DtypeObj,
        F,
        Frequency,
        IgnoreRaise,
        IndexLabel,
        IndexT,
        JoinHow,
        Level,
        NaPosition,
        ReindexMethod,
        Shape,
        SliceType,
        npt,
    )

    from pandas import (
        CategoricalIndex,
        DataFrame,
        MultiIndex,
        Series,
    )
    from pandas.core.arrays import IntervalArray

__all__ = ["Index"]

str_t = str

_dtype_obj = np.dtype("object")


def validate_keep(keep: DropKeep) -> None:
    if not (lib.is_bool(keep) and not keep) and (
        not isinstance(keep, str) or keep not in ("first", "last")
    ):
        raise ValueError('keep must be either "first", "last" or False')


_masked_engines = {
    "Complex128": libindex.MaskedComplex128Engine,
    "Complex64": libindex.MaskedComplex64Engine,
    "Float64": libindex.MaskedFloat64Engine,
    "Float32": libindex.MaskedFloat32Engine,
    "UInt64": libindex.MaskedUInt64Engine,
    "UInt32": libindex.MaskedUInt32Engine,
    "UInt16": libindex.MaskedUInt16Engine,
    "UInt8": libindex.MaskedUInt8Engine,
    "Int64": libindex.MaskedInt64Engine,
    "Int32": libindex.MaskedInt32Engine,
    "Int16": libindex.MaskedInt16Engine,
    "Int8": libindex.MaskedInt8Engine,
    "boolean": libindex.MaskedBoolEngine,
    "double[pyarrow]": libindex.MaskedFloat64Engine,
    "float64[pyarrow]": libindex.MaskedFloat64Engine,
    "float32[pyarrow]": libindex.MaskedFloat32Engine,
    "float[pyarrow]": libindex.MaskedFloat32Engine,
    "uint64[pyarrow]": libindex.MaskedUInt64Engine,
    "uint32[pyarrow]": libindex.MaskedUInt32Engine,
    "uint16[pyarrow]": libindex.MaskedUInt16Engine,
    "uint8[pyarrow]": libindex.MaskedUInt8Engine,
    "int64[pyarrow]": libindex.MaskedInt64Engine,
    "int32[pyarrow]": libindex.MaskedInt32Engine,
    "int16[pyarrow]": libindex.MaskedInt16Engine,
    "int8[pyarrow]": libindex.MaskedInt8Engine,
    "bool[pyarrow]": libindex.MaskedBoolEngine,
}


def _maybe_return_indexers(meth: F) -> F:
    """
    Decorator to simplify 'return_indexers' checks in Index.join.
    """

    @functools.wraps(meth)
    def join(
        self: Index,
        other: Index,
        *,
        how: JoinHow = "left",
        level: Level | None = None,
        return_indexers: bool = False,
        sort: bool = False,
    ) -> Index | tuple[Index, npt.NDArray[np.intp] | None, npt.NDArray[np.intp] | None]:
        join_index, lidx, ridx = meth(self, other, how=how, level=level, sort=sort)
        if not return_indexers:
            return join_index

        if lidx is not None:
            lidx = ensure_platform_int(lidx)
        if ridx is not None:
            ridx = ensure_platform_int(ridx)
        return join_index, lidx, ridx

    return cast("F", join)


def _new_Index(cls: type[Index], d: dict[str, Any]) -> Index:
    """
    This is called upon unpickling, rather than the default which doesn't
    have arguments and breaks __new__.
    """
    # required for backward compat, because PI can't be instantiated with
    # ordinals through __new__ GH #13277
    d["copy"] = False
    if issubclass(cls, ABCPeriodIndex):
        from pandas.core.indexes.period import _new_PeriodIndex

        return _new_PeriodIndex(cls, **d)  # type: ignore[no-untyped-call]  # ty: ignore[unsound-return]

    if issubclass(cls, ABCMultiIndex):
        if "labels" in d and "codes" not in d:
            # GH#23752 "labels" kwarg has been replaced with "codes"
            d["codes"] = d.pop("labels")

        # Since this was a valid MultiIndex at pickle-time, we don't need to
        #  check validty at un-pickle time.
        d["verify_integrity"] = False

    elif "dtype" not in d and "data" in d:
        # Prevent Index.__new__ from conducting inference;
        #  "data" key not in RangeIndex
        d["dtype"] = d["data"].dtype
    return cls.__new__(cls, **d)


@set_module("pandas")
class Index(IndexOpsMixin, PandasObject):
    """
    Immutable sequence used for indexing and alignment.

    The basic object storing axis labels for all pandas objects.

    .. versionchanged:: 2.0.0

       Index can hold all numpy numeric dtypes (except float16). Previously only
       int64/uint64/float64 dtypes were accepted.

    Parameters
    ----------
    data : array-like (1-dimensional)
        An array-like structure containing the data for the index. This could be a
        Python list, a NumPy array, or a pandas Series.
    dtype : str, numpy.dtype, or ExtensionDtype, optional
        Data type for the output Index. If not specified, this will be
        inferred from `data`.
        See the :ref:`user guide <basics.dtypes>` for more usages.
    copy : bool, default None
        Whether to copy input data, only relevant for array, Series, and Index
        inputs (for other input, e.g. a list, a new array is created anyway).
        Defaults to True for array input and False for Index/Series.
        Set to False to avoid copying array input at your own risk (if you
        know the input data won't be modified elsewhere).
        Set to True to force copying Series/Index input up front.
    name : object
        Name to be stored in the index. If a MultiIndex is created, a tuple
        with one name per level.
    tupleize_cols : bool, default True
        When True, a non-empty list (or other non-array iterable) of tuples
        becomes a MultiIndex, unless ``dtype`` is an extension or datetime-like
        dtype.

    See Also
    --------
    RangeIndex : Index implementing a monotonic integer range.
    CategoricalIndex : Index of :class:`Categorical` s.
    MultiIndex : A multi-level, or hierarchical Index.
    IntervalIndex : An Index of :class:`Interval` s.
    DatetimeIndex : Index of datetime64 data.
    TimedeltaIndex : Index of timedelta64 data.
    PeriodIndex : Index of Period data.

    Notes
    -----
    An Index instance can **only** contain hashable objects.
    An Index instance *can not* hold numpy float16 dtype.

    NumPy arrays with ``dtype=object`` are handled like other list-like inputs:
    pandas may infer a more specific dtype (for example ``str`` for an array of
    Python strings) instead of preserving NumPy object dtype. Values that
    NumPy already stores in a dedicated dtype (such as ``int64`` integers) are
    not altered in the same way. To force object dtype, pass ``dtype=object``.

    Examples
    --------
    >>> pd.Index([1, 2, 3])
    Index([1, 2, 3], dtype='int64')

    >>> pd.Index(list("abc"))
    Index(['a', 'b', 'c'], dtype='str')

    >>> pd.Index([1, 2, 3], dtype="uint8")
    Index([1, 2, 3], dtype='uint8')

    >>> pd.Index([("a", 1), ("b", 2)], name=("letter", "number"))
    MultiIndex([('a', 1),
                ('b', 2)],
               names=['letter', 'number'])
    """

    # similar to __array_priority__, positions Index after Series and DataFrame
    #  but before ExtensionArray.  Should NOT be overridden by subclasses.
    __pandas_priority__ = 2000

    # Cython methods; see github.com/cython/cython/issues/2647
    #  for why we need to wrap these instead of making them class attributes
    # Moreover, cython will choose the appropriate-dtyped sub-function
    #  given the dtypes of the passed arguments

    @final
    def _left_indexer_unique(self, other: Self) -> npt.NDArray[np.intp]:
        # Caller is responsible for ensuring other.dtype == self.dtype
        sv = self._get_join_target()
        ov = other._get_join_target()
        # similar but not identical to ov.searchsorted(sv)
        return libjoin.left_join_indexer_unique(sv, ov)

    @final
    def _left_indexer(
        self, other: Self
    ) -> tuple[ArrayLike, npt.NDArray[np.intp], npt.NDArray[np.intp]]:
        # Caller is responsible for ensuring other.dtype == self.dtype
        sv = self._get_join_target()
        ov = other._get_join_target()
        joined_ndarray, lidx, ridx = libjoin.left_join_indexer(sv, ov)
        joined = self._from_join_target(joined_ndarray)
        return joined, lidx, ridx

    @final
    def _inner_indexer(
        self, other: Self
    ) -> tuple[ArrayLike, npt.NDArray[np.intp], npt.NDArray[np.intp]]:
        # Caller is responsible for ensuring other.dtype == self.dtype
        sv = self._get_join_target()
        ov = other._get_join_target()
        joined_ndarray, lidx, ridx = libjoin.inner_join_indexer(sv, ov)
        joined = self._from_join_target(joined_ndarray)
        return joined, lidx, ridx

    @final
    def _outer_indexer(
        self, other: Self
    ) -> tuple[ArrayLike, npt.NDArray[np.intp], npt.NDArray[np.intp]]:
        # Caller is responsible for ensuring other.dtype == self.dtype
        sv = self._get_join_target()
        ov = other._get_join_target()
        joined_ndarray, lidx, ridx = libjoin.outer_join_indexer(sv, ov)
        joined = self._from_join_target(joined_ndarray)
        return joined, lidx, ridx

    _typ: str = "index"  # ty: ignore[invalid-type-form]
    _data: ExtensionArray | np.ndarray
    _data_cls: type[ExtensionArray] | tuple[type[np.ndarray], type[ExtensionArray]] = (
        np.ndarray,
        ExtensionArray,
    )
    _id: object | None = None
    _name: Hashable = None
    # MultiIndex.levels previously allowed setting the index name. We
    # don't allow this anymore, and raise if it happens rather than
    # failing silently.
    _no_setting_name: bool = False
    _comparables: list[str] = ["name"]  # ty: ignore[invalid-type-form]
    _attributes: list[str] = ["name"]  # ty: ignore[invalid-type-form]

    @cache_readonly
    def _can_hold_strings(self) -> bool:
        return not is_numeric_dtype(self.dtype)

    _engine_types: dict[np.dtype | ExtensionDtype, type[libindex.IndexEngine]] = {
        np.dtype(np.int8): libindex.Int8Engine,
        np.dtype(np.int16): libindex.Int16Engine,
        np.dtype(np.int32): libindex.Int32Engine,
        np.dtype(np.int64): libindex.Int64Engine,
        np.dtype(np.uint8): libindex.UInt8Engine,
        np.dtype(np.uint16): libindex.UInt16Engine,
        np.dtype(np.uint32): libindex.UInt32Engine,
        np.dtype(np.uint64): libindex.UInt64Engine,
        np.dtype(np.float32): libindex.Float32Engine,
        np.dtype(np.float64): libindex.Float64Engine,
        np.dtype(np.complex64): libindex.Complex64Engine,
        np.dtype(np.complex128): libindex.Complex128Engine,
    }

    @property
    def _engine_type(
        self,
    ) -> type[libindex.IndexEngine | libindex.ExtensionEngine]:
        return self._engine_types.get(self.dtype, libindex.ObjectEngine)

    # whether we support partial string indexing. Overridden
    # in DatetimeIndex and PeriodIndex
    _supports_partial_string_indexing = False

    _accessors = {"str"}

    str = Accessor("str", StringMethods)

    _references: BlockValuesRefs | None = None

    # --------------------------------------------------------------------
    # Constructors

    def __new__(
        cls,
        data: Any,
        dtype: Dtype | None = None,
        copy: bool | None = None,
        name: Hashable = None,
        tupleize_cols: bool = True,
    ) -> Self:
        from pandas.core.indexes.range import RangeIndex

        name = maybe_extract_name(name, data, cls)

        if dtype is not None:
            dtype = pandas_dtype(dtype)
            if dtype.kind == "V" and not isinstance(dtype, ExtensionDtype):
                # match the Series and DataFrame constructors
                raise NotImplementedError(
                    "compound dtypes are not implemented in the Index constructor"
                )

        data_dtype = getattr(data, "dtype", None)

        refs = None
        if not copy and isinstance(data, (ABCSeries, Index)):  # ty: ignore[truthiness-test-of-none-union]
            refs = data._references

        # GH 63306, GH 63388
        data, copy = cls._maybe_copy_array_input(data, copy, dtype)

        # range
        if isinstance(data, (range, RangeIndex)):
            result = RangeIndex(start=data, copy=bool(copy), name=name)
            if dtype is not None:
                return result.astype(dtype, copy=False)  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]
            # error: Incompatible return value type (got "MultiIndex",
            # expected "Self")
            return result  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]

        elif is_ea_or_datetimelike_dtype(dtype):
            # non-EA dtype indexes have special casting logic, so we punt here
            if isinstance(data, (set, frozenset)):
                data = list(data)

        elif is_ea_or_datetimelike_dtype(data_dtype):
            pass

        elif isinstance(data, (np.ndarray, ABCMultiIndex)):
            if isinstance(data, ABCMultiIndex):
                data = data._values

            if data.dtype.names is not None:
                warn_compound_dtype()
            if data.dtype.kind not in "iufcbmM":
                # GH#11836 we need to avoid having numpy coerce
                # things that look like ints/floats to ints unless
                # they are actually ints, e.g. '0' and 0.0
                # should not be coerced
                data = com.asarray_tuplesafe(data, dtype=_dtype_obj)
        elif isinstance(data, (ABCSeries, Index)):
            # GH 56244: Avoid potential inference on object types
            pass
        elif is_scalar(data):
            raise cls._raise_scalar_data_error(data)
        elif hasattr(data, "__array__"):
            return cls(np.asarray(data), dtype=dtype, copy=copy, name=name)
        elif not is_list_like(data) and not isinstance(data, memoryview):
            # 2022-11-16 the memoryview check is only necessary on some CI
            #  builds, not clear why
            raise cls._raise_scalar_data_error(data)

        else:
            if tupleize_cols:
                # GH21470: convert iterable to list before determining if empty
                if is_iterator(data):
                    data = list(data)

                if data and all(isinstance(e, tuple) for e in data):
                    # we must be all tuples, otherwise don't construct
                    # 10697
                    from pandas.core.indexes.multi import MultiIndex

                    # error: Incompatible return value type (got "MultiIndex",
                    # expected "Self")
                    return MultiIndex.from_tuples(  # type: ignore[return-value]
                        data,
                        # error: Argument "names" to "from_tuples" of "MultiIndex"
                        # has incompatible type "Hashable"; expected
                        # "Sequence[Hashable] | None"
                        names=name,  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]
                    )  # ty: ignore[invalid-explicit-return]
            # other iterable of some kind

            if not isinstance(data, (list, tuple)):
                # we allow set/frozenset, which Series/sanitize_array does not, so
                #  cast to list here
                data = list(data)
            if len(data) == 0:
                # unlike Series, we default to object dtype:
                data = np.array(data, dtype=object)

            if len(data) and isinstance(data[0], tuple):
                # Ensure we get 1-D array of tuples instead of 2D array.
                data = com.asarray_tuplesafe(data, dtype=_dtype_obj)

        try:
            arr = sanitize_array(data, None, dtype=dtype, copy=bool(copy))
        except ValueError as err:
            if "index must be specified when data is not list-like" in str(err):
                raise cls._raise_scalar_data_error(data) from err
            if "Data must be 1-dimensional" in str(err):
                raise ValueError("Index data must be 1-dimensional") from err
            raise
        arr = ensure_wrapped_if_datetimelike(arr)  # type: ignore[no-untyped-call]

        klass = cls._dtype_to_subclass(arr.dtype)

        arr = klass._ensure_array(arr, arr.dtype, copy=False)
        out = klass._simple_new(arr, name, refs=refs)
        # Preserve freq when wrapping a DatetimeIndex/TimedeltaIndex input,
        # since _simple_new doesn't copy Index-level attributes like _freq.
        if isinstance(data, (ABCDatetimeIndex, ABCTimedeltaIndex)) and isinstance(
            out, (ABCDatetimeIndex, ABCTimedeltaIndex)
        ):
            out._freq = data._freq
        return out  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]

    @classmethod
    def _ensure_array(cls, data: ArrayLike, dtype: DtypeObj, copy: bool) -> ArrayLike:
        """
        Ensure we have a valid array to pass to _simple_new.
        """
        if data.ndim > 1:
            # GH#13601, GH#20285, GH#27125
            raise ValueError("Index data must be 1-dimensional")
        elif dtype == np.float16:
            # float16 not supported (no indexing engine)
            raise NotImplementedError("float16 indexes are not supported")
        if isinstance(data, np.ndarray):
            warn_non_native_byteorder(data)

        if copy:
            # asarray_tuplesafe does not always copy underlying data,
            #  so need to make sure that this happens
            data = data.copy()
        return data

    @final
    @classmethod
    def _dtype_to_subclass(cls, dtype: DtypeObj) -> type[Index]:
        # Delay import for perf. https://github.com/pandas-dev/pandas/pull/31423

        if isinstance(dtype, ExtensionDtype):
            return dtype.index_class

        if dtype.kind == "M":
            from pandas import DatetimeIndex

            return DatetimeIndex

        elif dtype.kind == "m":
            from pandas import TimedeltaIndex

            return TimedeltaIndex

        elif dtype.kind == "O":
            # NB: assuming away MultiIndex
            return Index

        elif issubclass(dtype.type, str) or is_numeric_dtype(dtype):
            return Index

        if dtype.kind == "S":
            raise TypeError("Index does not support numpy fixed-width string dtypes")

        raise NotImplementedError(dtype)

    # NOTE for new Index creation:

    # - _simple_new: It returns new Index with the same type as the caller.
    #   All metadata (such as name) must be provided by caller's responsibility.
    #   Using _shallow_copy is recommended because it fills these metadata
    #   otherwise specified.

    # - _shallow_copy: It returns new Index with the same type (using
    #   _simple_new), but fills caller's metadata otherwise specified. Passed
    #   kwargs will overwrite corresponding metadata.

    # See each method's docstring.

    @classmethod
    def _simple_new(
        cls,
        values: ArrayLike,
        name: Hashable | None = None,
        refs: BlockValuesRefs | None = None,
    ) -> Self:
        """
        We require that we have a dtype compat for the values. If we are passed
        a non-dtype compat, then coerce using the constructor.

        Must be careful not to recurse.
        """
        assert isinstance(values, cls._data_cls), type(values)

        result = object.__new__(cls)
        result._data = values
        result._name = name
        result._cache = {}
        result._reset_identity()
        if refs is not None:
            result._references = refs
        else:
            result._references = BlockValuesRefs()
        result._references.add_index_reference(result)

        return result

    @classmethod
    def _with_infer(cls, *args: Any, **kwargs: Any) -> Self:
        """
        Constructor that uses the 1.0.x behavior inferring numeric dtypes
        for ndarray[object] inputs.
        """
        result = cls(*args, **kwargs)

        if result.dtype == _dtype_obj and not result._is_multi:
            # error: Argument 1 to "maybe_convert_objects" has incompatible type
            # "Union[ExtensionArray, ndarray[Any, Any]]"; expected
            # "ndarray[Any, Any]"
            values = lib.maybe_convert_objects(result._values)  # type: ignore[arg-type]  # ty: ignore[no-matching-overload]
            if values.dtype.kind in "iufb":
                return Index(values, name=result.name, copy=False)  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]

        return result

    @cache_readonly
    def _constructor(self) -> type[Self]:
        return type(self)

    @final
    def _maybe_check_unique(self) -> None:
        """
        Check that an Index has no duplicates.

        This is typically only called via
        `NDFrame.flags.allows_duplicate_labels.setter` when it's set to
        True (duplicates aren't allowed).

        Raises
        ------
        DuplicateLabelError
            When the index is not unique.
        """
        if not self.is_unique:
            msg = """Index has duplicates."""
            duplicates = self._format_duplicate_message()
            msg += f"\n{duplicates}"

            raise DuplicateLabelError(msg)

    @final
    def _format_duplicate_message(self) -> DataFrame:
        """
        Construct the DataFrame for a DuplicateLabelError.

        This returns a DataFrame indicating the labels and positions
        of duplicates in an index. This should only be called when it's
        already known that duplicates are present.

        Examples
        --------
        >>> idx = pd.Index(["a", "b", "a"])
        >>> idx._format_duplicate_message()
            positions
        label
        a        [0, 2]
        """
        from pandas import Series

        duplicates = self[self.duplicated(keep="first")].unique()
        assert len(duplicates)

        out = (
            Series(np.arange(len(self)), copy=False)
            .groupby(self, observed=False)
            .agg(list)[duplicates]
        )
        if self._is_multi:
            # test_format_duplicate_labels_message_multi
            # error: "Type[Index]" has no attribute "from_tuples"  [attr-defined]
            out.index = type(self).from_tuples(out.index)  # type: ignore[attr-defined]  # ty: ignore[invalid-assignment, missing-attribute, missing-union-attribute]

        if self.nlevels == 1:
            out = out.rename_axis("label")  # ty: ignore[missing-union-attribute]
        return out.to_frame(name="positions")  # ty: ignore[missing-union-attribute, unsound-return]

    # --------------------------------------------------------------------
    # Index Internals Methods

    def _shallow_copy(self, values: ArrayLike, name: Hashable = no_default) -> Self:
        """
        Create a new Index with the same class as the caller, don't copy the
        data, use the same object attributes with passed in attributes taking
        precedence.

        *this is an internal non-public method*

        Parameters
        ----------
        values : the values to create the new Index, optional
        name : Label, defaults to self.name
        """
        name = self._name if name is no_default else name

        return self._simple_new(values, name=name, refs=self._references)

    def _view(self) -> Self:
        """
        fastpath to make a shallow copy, i.e. new object with same data.
        """
        result = self._simple_new(self._values, name=self._name, refs=self._references)

        result._cache = self._cache
        return result

    @final
    def _rename(self, name: Hashable) -> Self:
        """
        fastpath for rename if new name is already validated.
        """
        result = self._view()
        result._name = name
        return result

    @final
    def is_(self, other: Index) -> bool:
        """
        More flexible, faster check like ``is`` but that works through views.

        Note: this is *not* the same as ``Index.identical()``, which checks
        that metadata is also the same.

        Parameters
        ----------
        other : Index
            Other Index to compare against.

        Returns
        -------
        bool
            True if both have same underlying data, False otherwise.

        See Also
        --------
        Index.identical : Works like ``Index.is_`` but also checks metadata.

        Examples
        --------
        >>> idx1 = pd.Index(["1", "2", "3"])
        >>> idx1.is_(idx1.view())
        True

        >>> idx1.is_(idx1.copy())
        False
        """
        if self is other:
            return True
        elif not hasattr(other, "_id"):
            return False
        elif self._id is None or other._id is None:
            return False
        else:
            return self._id is other._id

    @final
    def _reset_identity(self) -> None:
        """
        Initializes or resets ``_id`` attribute with new object.
        """
        self._id = object()

    @final
    def _cleanup(self) -> None:
        if "_engine" in self._cache:
            self._engine.clear_mapping()  # type: ignore[no-untyped-call]

    @cache_readonly
    def _engine(
        self,
    ) -> libindex.IndexEngine | libindex.ExtensionEngine | libindex.MaskedIndexEngine:
        # For base class (object dtype) we get ObjectEngine
        dtype = self.dtype
        target_values = self._get_engine_target()

        if isinstance(dtype, ArrowDtype) and dtype.kind in "Mm":
            import pyarrow as pa

            values = self._values
            pa_type = values._pa_array.type  # type: ignore[union-attr]  # ty: ignore[missing-attribute]
            if pa.types.is_timestamp(pa_type):
                target_values = values._to_datetimearray()  # type: ignore[union-attr]  # ty: ignore[missing-attribute]
                return libindex.DatetimeEngine(target_values._ndarray)
            elif pa.types.is_duration(pa_type):
                target_values = values._to_timedeltaarray()  # type: ignore[union-attr]  # ty: ignore[missing-attribute]
                return libindex.TimedeltaEngine(target_values._ndarray)

        if isinstance(target_values, ExtensionArray):
            if isinstance(target_values, (BaseMaskedArray, ArrowExtensionArray)):
                try:
                    return _masked_engines[target_values.dtype.name](target_values)
                except KeyError:
                    # Not supported yet e.g. decimal
                    pass
            elif self._engine_type is libindex.ObjectEngine:
                return libindex.ExtensionEngine(target_values)

        # to avoid a reference cycle, bind `target_values` to a local variable, so
        # `self` is not passed into the lambda.
        if target_values.dtype == bool:
            return libindex.BoolEngine(target_values)  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]
        elif target_values.dtype == np.complex64:
            return libindex.Complex64Engine(target_values)  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]
        elif target_values.dtype == np.complex128:
            return libindex.Complex128Engine(target_values)  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]
        elif needs_i8_conversion(dtype):
            # We need to keep M8/m8 dtype when initializing the Engine,
            #  but don't want to change _get_engine_target bc it is used
            #  elsewhere
            # error: Item "ExtensionArray" of "Union[ExtensionArray,
            # ndarray[Any, Any]]" has no attribute "_ndarray"  [union-attr]
            target_values = self._data._ndarray  # type: ignore[union-attr]  # ty: ignore[missing-attribute]
        elif isinstance(dtype, StringDtype):
            return libindex.StringObjectEngine(target_values, dtype.na_value)

        # error: Argument 1 to "ExtensionEngine" has incompatible type
        # "ndarray[Any, Any]"; expected "ExtensionArray"
        return self._engine_type(target_values)  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]

    @final
    @cache_readonly
    def _dir_additions_for_owner(self) -> set[str_t]:
        """
        Add the string-like labels to the owner dataframe/series dir output.

        If this is a MultiIndex, it's first level values are used.
        """
        max_items = config["display"]["max_dir_items"]
        # GH#18587 avoid hashing the entire Index in the common case where
        # only the first ``max_items`` unique values are needed. Examining a
        # bounded prefix suffices when it already contains enough uniques;
        # otherwise fall back to the full unique() call.
        if max_items is not None and len(self) > max_items * 10:
            prefix_uniq = self[: max_items * 10].unique(level=0)
            if len(prefix_uniq) >= max_items:
                return {
                    c
                    for c in prefix_uniq[:max_items]
                    if isinstance(c, str) and c.isidentifier()
                }
        return {
            c
            for c in self.unique(level=0)[:max_items]
            if isinstance(c, str) and c.isidentifier()
        }

    # --------------------------------------------------------------------
    # Array-Like Methods

    # ndarray compat
    def __len__(self) -> int:
        """
        Return the length of the Index.
        """
        return len(self._data)

    def __array__(
        self, dtype: npt.DTypeLike | None = None, copy: bool | None = None
    ) -> np.ndarray:
        """
        The array interface, return my values.
        """
        if copy is None:
            # Note, that the if branch exists for NumPy 1.x support
            return np.asarray(self._data, dtype=dtype)

        return np.array(self._data, dtype=dtype, copy=copy)

    def __array_ufunc__(
        self, ufunc: np.ufunc, method: str_t, *inputs: Any, **kwargs: Any
    ) -> Any:
        result = arraylike.dispatch_where_only_ufunc(
            self, ufunc, method, *inputs, **kwargs
        )
        if result is not NotImplemented:
            return result

        if any(isinstance(other, (ABCSeries, ABCDataFrame)) for other in inputs):
            return NotImplemented

        # self._values only reaches the ExtensionArray guard when it is an EA, so a
        #  bool Index against datetimelike data needs this here
        ops.disallow_datetimelike_logical_ufunc(ufunc, inputs)

        result = arraylike.maybe_dispatch_ufunc_to_dunder_op(
            self, ufunc, method, *inputs, **kwargs
        )
        if result is not NotImplemented:
            return result

        if "out" in kwargs:
            # e.g. test_dti_isub_tdi
            return arraylike.dispatch_ufunc_with_out(
                self, ufunc, method, *inputs, **kwargs
            )

        if method == "reduce" and not (
            # Index.sum/prod reject numpy-only keywords such as dtype, GH#50021
            ufunc in (np.add, np.multiply)
            and any(val is not None for key, val in kwargs.items() if key != "axis")
        ):
            result = arraylike.dispatch_reduction_ufunc(
                self, ufunc, method, *inputs, **kwargs
            )
            if result is not NotImplemented:
                return result

        new_inputs = [x if x is not self else x._values for x in inputs]
        result = getattr(ufunc, method)(*new_inputs, **kwargs)
        if ufunc.nout == 2:
            # i.e. np.divmod, np.modf, np.frexp
            return tuple(self.__array_wrap__(x) for x in result)
        elif method == "reduce":
            result = lib.item_from_zerodim(result)
            return maybe_unbox_numpy_scalar(result, object_with_dtype=self)
        elif is_scalar(result):
            # e.g. matmul
            return maybe_unbox_numpy_scalar(result, object_with_dtype=self)

        if result.dtype == np.float16:
            result = result.astype(np.float32)

        return self.__array_wrap__(result)

    @final
    def __array_wrap__(
        self,
        result: np.ndarray,
        context: tuple[Any, ...] | None = None,
        return_scalar: bool = False,
    ) -> Any:
        """
        Gets called after a ufunc and other functions e.g. np.split.
        """
        result = lib.item_from_zerodim(result)  # type: ignore[assignment]  # ty: ignore[invalid-assignment]
        if np.ndim(result) > 1:
            # Reached in plotting tests with e.g. np.nonzero(index)
            return result

        return Index(result, name=self.name)

    @cache_readonly
    def dtype(self) -> DtypeObj:
        """
        Return the dtype object of the underlying data.

        The dtype describes the type of elements stored in the Index, such as
        ``int64``, ``float64``, ``object``, or an extension dtype.

        See Also
        --------
        Index.inferred_type: Return a string of the type inferred from the values.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3])
        >>> idx
        Index([1, 2, 3], dtype='int64')
        >>> idx.dtype
        dtype('int64')
        """
        return self._data.dtype

    @final
    def ravel(self, order: str_t = "C") -> Self:
        """
        Return a view on self.

        Since Index objects are one-dimensional, this simply returns a view
        of the original Index unchanged.

        Parameters
        ----------
        order : {'K', 'A', 'C', 'F'}, default 'C'
            Specify the memory layout of the view. This parameter is not
            implemented currently.

        Returns
        -------
        Index
            A view on self.

        See Also
        --------
        numpy.ndarray.ravel : Return a flattened array.

        Examples
        --------
        >>> s = pd.Series([1, 2, 3], index=["a", "b", "c"])
        >>> s.index.ravel()
        Index(['a', 'b', 'c'], dtype='str')
        """
        return self[:]  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]

    def view(self, cls: npt.DTypeLike | None = None) -> Index:
        """
        Return a view of the Index with the specified dtype or a new Index instance.

        This method returns a view of the calling Index object if no arguments are
        provided. If a dtype is specified through the `cls` argument, it attempts
        to return a view of the Index with the specified dtype. Note that viewing
        the Index as a different dtype reinterprets the underlying data, which can
        lead to unexpected results for non-numeric or incompatible dtype conversions.

        Parameters
        ----------
        cls : data-type or ndarray sub-class, optional
            Data-type descriptor of the returned view, e.g., float32 or int16.
            Omitting it results in the view having the same data-type as `self`.
            This argument can also be specified as an ndarray sub-class,
            e.g., np.int64 or np.float32 which then specifies the type of
            the returned object.

        Returns
        -------
        Index or ndarray
            A view of the Index. If `cls` is None, the returned object is an Index
            view with the same dtype as the calling object. If a numeric `cls` is
            specified an ndarray view with the new dtype is returned.

        Raises
        ------
        ValueError
            If attempting to change to a dtype in a way that is not compatible with
            the original dtype's memory layout, for example, viewing an 'int64' Index
            as 'str'.

        See Also
        --------
        Index.copy : Returns a copy of the Index.
        numpy.ndarray.view : Returns a new view of array with the same data.

        Examples
        --------
        >>> idx = pd.Index([-1, 0, 1])
        >>> idx.view()
        Index([-1, 0, 1], dtype='int64')

        >>> idx.view(np.uint64)
        array([18446744073709551615,                    0,                    1],
          dtype=uint64)

        Viewing as 'int32' or 'float32' reinterprets the memory, which may lead to
        unexpected behavior:

        >>> idx.view("float32")
        array([   nan,    nan, 0.e+00, 0.e+00, 1.e-45, 0.e+00], dtype=float32)
        """
        # we need to see if we are subclassing an
        # index type here
        if cls is not None:
            dtype = cls
            if isinstance(cls, str):
                dtype = pandas_dtype(cls)  # type: ignore[assignment]

            if needs_i8_conversion(dtype):  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]
                idx_cls = self._dtype_to_subclass(dtype)  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]
                arr = self.array.view(dtype)  # type: ignore[arg-type]  # ty: ignore[no-matching-overload]
                if isinstance(arr, ExtensionArray):
                    # here we exclude non-supported dt64/td64 dtypes
                    return idx_cls._simple_new(
                        arr, name=self.name, refs=self._references
                    )
                return arr  # type: ignore[return-value]  # ty: ignore[unsound-return]

            result = self._data.view(cls)  # type: ignore[arg-type]  # ty: ignore[no-matching-overload]
        else:
            result = self._view()  # type: ignore[assignment]
        if isinstance(result, Index):
            result._id = self._id
        return result  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]

    def astype(self, dtype: Dtype, copy: bool = True) -> Index:
        """
        Create an Index with values cast to dtypes.

        The class of a new Index is determined by dtype. When conversion is
        impossible, a TypeError exception is raised.

        Parameters
        ----------
        dtype : numpy dtype or pandas type
            Dtype for the result Index.
        copy : bool, default True
            By default, astype always returns a newly allocated object.
            If copy is set to False and internal requirements on dtype are
            satisfied, the original data is used to create a new Index
            or the original Index is returned.

        Returns
        -------
        Index
            Index with values cast to specified dtype.

        See Also
        --------
        Index.dtype: Return the dtype object of the underlying data.
        Index.dtypes: Return the dtype object of the underlying data.
        Index.convert_dtypes: Convert columns to the best possible dtypes.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3])
        >>> idx
        Index([1, 2, 3], dtype='int64')
        >>> idx.astype("float")
        Index([1.0, 2.0, 3.0], dtype='float64')
        """
        if dtype is not None:  # ty: ignore[redundant-condition-strict]
            dtype = pandas_dtype(dtype)

        if self.dtype == dtype:
            # Ensure that self.astype(self.dtype) is self
            return self.copy() if copy else self

        values = self._data
        if isinstance(values, ExtensionArray):
            with rewrite_exception(type(values).__name__, type(self).__name__):
                new_values = values.astype(dtype, copy=copy)

        elif isinstance(dtype, ExtensionDtype):
            cls = dtype.construct_array_type()
            # Note: for RangeIndex and CategoricalDtype self vs self._values
            #  behaves differently here.
            new_values = cls._from_sequence(self, dtype=dtype, copy=copy)

        else:
            # GH#13149 specifically use astype_array instead of astype
            new_values = astype_array(values, dtype=dtype, copy=copy)

        # pass copy=False because any copying will be done in the astype above
        result = Index(new_values, name=self.name, dtype=new_values.dtype, copy=False)
        if (
            not copy
            and self._references is not None
            and astype_is_view(self.dtype, dtype)
        ):
            result._references = self._references
            result._references.add_index_reference(result)
        return result

    def take(
        self,
        indices: Sequence[int] | np.ndarray,
        axis: Axis = 0,
        allow_fill: bool | lib.NoDefault = no_default,
        fill_value: object = no_default,
        **kwargs: Any,
    ) -> Self:
        """
        Return a new Index of the values selected by the indices.

        For internal compatibility with numpy arrays.

        Parameters
        ----------
        indices : array-like
            Indices to be taken.
        axis : {0 or 'index'}, optional
            The axis over which to select values, always 0 or 'index'.
        allow_fill : bool, optional
            How to handle negative values in `indices`.

            * False: negative values in `indices` indicate positional indices
              from the right, matching :func:`numpy.take`.
            * True: negative values in `indices` indicate missing values. ``-1``
              entries are set to ``fill_value`` (using the default NA value of
              the caller's dtype if not supplied). Any other negative values
              raise a ``ValueError``.
            * Not supplied: defaults to ``allow_fill=False`` unless ``fill_value``
              is explicitly provided, in which case fill semantics apply
              (``allow_fill=True``).

        fill_value : scalar, optional
            If fill semantics apply (see ``allow_fill``), indices specified by
            ``-1`` are filled with ``fill_value``. Not specifying ``fill_value``
            or passing ``fill_value=None`` will fill using the default NA value
            of the caller's dtype. If the Index's dtype cannot hold
            ``fill_value``, the result is promoted to a common dtype (e.g. an
            integer Index + ``np.nan`` fill is cast to float, while an integer
            Index + a string fill is cast to object).
        **kwargs
            Required for compatibility with numpy.

        Returns
        -------
        Index
            An index formed of elements at the given indices. Will be the same
            type as self, except for RangeIndex.

        See Also
        --------
        numpy.ndarray.take: Return an array formed from the
            elements of a at the given indices.

        Examples
        --------
        >>> idx = pd.Index(["a", "b", "c"])
        >>> idx.take([2, 2, 1, 2])
        Index(['c', 'c', 'b', 'c'], dtype='str')
        """
        if kwargs:
            nv.validate_take((), kwargs)
        if is_scalar(indices):
            raise TypeError("Expected indices to be array-like")
        indices = ensure_platform_int(indices)

        if allow_fill is no_default:
            if fill_value is None:
                # GH#65210: preserve pre-3.1 wrap behavior for this one case,
                # but warn since the sentinel-based default would otherwise
                # flip it into fill-with-NA semantics.
                warnings.warn(
                    "Passing fill_value=None without allow_fill previously "
                    "used numpy-style wrapping of negative indices. In a "
                    "future version this will trigger fill semantics "
                    "(filling -1 entries with the dtype's NA value). Pass "
                    "allow_fill=False to keep wrapping behavior, or "
                    "allow_fill=True to opt into fill semantics.",
                    Pandas4Warning,
                    stacklevel=find_stack_level(),
                )
                allow_fill = False
            else:
                # Default: opt into fill semantics only if fill_value is
                # explicit.
                allow_fill = fill_value is not no_default

        if allow_fill:
            # Per the ExtensionArray convention, fill_value=None (or unsupplied)
            # falls back to self._na_value.
            if fill_value is no_default or fill_value is None:
                fill_value = self._na_value
            if (indices < -1).any():
                raise ValueError("When allow_fill=True, all indices must be >= -1")
        elif fill_value is no_default:
            # algos.take does not understand the no_default sentinel; it will
            # ignore fill_value anyway since allow_fill is False.
            fill_value = None

        if indices.ndim == 1 and lib.is_range_indexer(indices, len(self)):
            return self.copy()

        values = self._values
        try:
            if isinstance(values, np.ndarray):
                taken = algos.take(
                    values, indices, allow_fill=allow_fill, fill_value=fill_value
                )
            else:
                # algos.take passes 'axis' keyword which not all EAs accept
                taken = values.take(
                    indices, allow_fill=allow_fill, fill_value=fill_value
                )
        except IndexError as err:
            # same wording as Series.take
            raise IndexError("indices are out-of-bounds") from err
        return self._constructor._simple_new(taken, name=self.name)

    def repeat(self, repeats: int | Sequence[int], axis: None = None) -> Self:
        """
        Repeat elements of an Index.

        Returns a new Index where each element of the current Index
        is repeated consecutively a given number of times.

        Parameters
        ----------
        repeats : int or array of ints
            The number of repetitions for each element. This should be a
            non-negative integer. Repeating 0 times will return an empty
            Index.
        axis : None
            Must be ``None``. Has no effect but is accepted for compatibility
            with numpy.

        Returns
        -------
        Index
            Newly created Index with repeated elements.

        See Also
        --------
        Series.repeat : Equivalent function for Series.
        numpy.repeat : Similar method for :class:`numpy.ndarray`.

        Examples
        --------
        >>> idx = pd.Index(["a", "b", "c"])
        >>> idx
        Index(['a', 'b', 'c'], dtype='str')
        >>> idx.repeat(2)
        Index(['a', 'a', 'b', 'b', 'c', 'c'], dtype='str')
        >>> idx.repeat([1, 2, 3])
        Index(['a', 'b', 'b', 'c', 'c', 'c'], dtype='str')
        """
        repeats = ensure_platform_int(repeats)  # type: ignore[assignment]  # ty: ignore[invalid-assignment]
        nv.validate_repeat((), {"axis": axis})
        res_values = self._values.repeat(repeats)

        # _constructor so RangeIndex-> Index with an int64 dtype
        return self._constructor._simple_new(res_values, name=self.name)

    # --------------------------------------------------------------------
    # Copying Methods

    def copy(
        self,
        name: Hashable | None = None,
        deep: bool = False,
    ) -> Self:
        """
        Make a copy of this object.

        Name is set on the new object.

        Parameters
        ----------
        name : Label, optional
            Set name for new object.
        deep : bool, default False
            If True attempts to make a deep copy of the Index.
                Else makes a shallow copy.

        Returns
        -------
        Index
            Index refer to new object which is a copy of this object.

        See Also
        --------
        Index.delete: Make new Index with passed location(-s) deleted.
        Index.drop: Make new Index with passed list of labels deleted.

        Notes
        -----
        In most cases, there should be no functional difference from using
        ``deep``, but if ``deep`` is passed it will attempt to deepcopy.

        Examples
        --------
        >>> idx = pd.Index(["a", "b", "c"])
        >>> new_idx = idx.copy()
        >>> idx is new_idx
        False
        """

        name = self._validate_copy_name(name, deep)
        if deep:
            new_data = self._data.copy()
            new_index = type(self)._simple_new(new_data, name=name)
        else:
            new_index = self._rename(name=name)
        return new_index

    @final
    def _validate_copy_name(self, name: Hashable, deep: bool) -> Hashable:
        """
        Validate the ``name`` passed to ``copy``, defaulting to ``self.name``.
        """
        if name is None:
            return deepcopy(self.name) if deep else self.name
        if is_list_like(name) and not is_hashable(name):
            labels = list(cast("Iterable[Hashable]", name))
            if len(labels) == 1:
                # GH#19171
                warnings.warn(
                    f"Passing a list-like 'name' to {type(self).__name__}.copy is "
                    "deprecated and will raise in a future version. Pass the label "
                    "itself instead.",
                    Pandas4Warning,
                    stacklevel=find_stack_level(),
                )
                name = labels[0]
        validate_all_hashable(name, error_name=f"{type(self).__name__}.name")
        return name

    @final
    def __copy__(self) -> Self:
        return self.copy(deep=False)

    @final
    def __deepcopy__(self, memo: dict[int, Any] | None = None) -> Self:
        """
        Parameters
        ----------
        memo, default None
            Standard signature. Unused
        """
        return self.copy(deep=True)

    # --------------------------------------------------------------------
    # Rendering Methods

    @final
    @reprlib.recursive_repr("...")  # GH#25833
    def __repr__(self) -> str_t:
        """
        Return a string representation for this object.
        """
        klass_name = type(self).__name__
        data = self._format_data()
        attrs = self._format_attrs()

        display_width = config["display"]["width"] or 80
        indent = len(klass_name) + 1  # length of "ClassName("
        indent_str = " " * indent

        # Determine the length of the line where attrs start
        if "\n" in data:
            last_line = data.rsplit("\n", 1)[-1]
            line_len = len(last_line)
        else:
            line_len = indent + len(data)

        adj = get_adjustment()

        # Build the attrs portion with width-aware wrapping.
        # Reserve 1 char for trailing comma when not the last attr.
        parts: list[str_t] = []
        num_attrs = len(attrs)
        for attr_idx, (key, val) in enumerate(attrs):
            attr = f"{key}={val}"
            attr_len = adj.len(attr)
            comma = 1 if attr_idx < num_attrs - 1 else 0
            if not parts:
                # First attr: wrap onto new line if it won't fit on the
                # current line (which already contains data)
                if line_len + attr_len + comma > display_width:
                    parts.append("\n" + indent_str + attr)
                    line_len = indent + attr_len
                else:
                    parts.append(attr)
                    line_len += attr_len
            else:
                sep = ", "
                if line_len + len(sep) + attr_len + comma > display_width:
                    parts.append(",\n" + indent_str + attr)
                    line_len = indent + attr_len
                else:
                    parts.append(sep + attr)
                    line_len += len(sep) + attr_len

        prepr = "".join(parts)
        if prepr.startswith("\n"):
            # First attr wrapped to a new line; strip trailing whitespace
            # from the data portion (e.g. trailing ", " separator)
            data = data.rstrip()
        return f"{klass_name}({data}{prepr})"

    def _formatter_func(self, val: object) -> str_t:
        """
        Return the formatted value.
        """
        if isinstance(val, (float, np.floating)) and np.isnan(val):
            # match the Series/DataFrame repr, GH#64733
            return "NaN"
        elif isinstance(val, (complex, np.complexfloating)):
            return default_pprint(val).replace("nan", "NaN")
        return default_pprint(val)

    @final
    def _format_data(self, name: str_t | None = None) -> str_t:
        """
        Return the formatted data as a unicode string.
        """
        # do we want to justify (only do so for non-objects)
        is_justify = True

        if self.inferred_type == "string":
            is_justify = False
        elif isinstance(self.dtype, CategoricalDtype):
            self = cast("CategoricalIndex", self)
            if is_string_dtype(self.categories.dtype):
                is_justify = False
        elif isinstance(self, ABCRangeIndex):
            # We will do the relevant formatting via attrs
            return ""

        return format_object_summary(
            self,
            self._formatter_func,
            is_justify=is_justify,
            name=name,
            line_break_each_value=self._is_multi,
        )

    def _format_attrs(self) -> list[tuple[str_t, str_t | int | bool | None]]:
        """
        Return a list of tuples of the (attr,formatted_value).
        """
        attrs: list[tuple[str_t, str_t | int | bool | None]] = []

        if not self._is_multi:
            attrs.append(("dtype", f"'{self.dtype}'"))

        if self.name is not None:
            attrs.append(("name", default_pprint(self.name)))
        elif self._is_multi and any(x is not None for x in self.names):
            attrs.append(("names", default_pprint(self.names)))

        max_seq_items = config["display"]["max_seq_items"] or len(self)
        if len(self) > max_seq_items:
            attrs.append(("length", len(self)))
        return attrs

    @final
    def _get_level_names(self) -> range | Sequence[Hashable]:
        """
        Return a name or list of names with None replaced by the level number.
        """
        if self._is_multi:
            return maybe_sequence_to_range(  # type: ignore[return-value]
                [
                    level if name is None else name
                    for level, name in enumerate(self.names)
                ]
            )  # ty: ignore[invalid-explicit-return]
        else:
            return range(1) if self.name is None else [self.name]

    def _mpl_repr(self) -> np.ndarray:
        # how to represent ourselves to matplotlib
        if isinstance(self.dtype, np.dtype) and self.dtype.kind == "M":
            return self.astype(object, copy=False)._values  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]
        elif isinstance(self.dtype, ExtensionDtype):
            values = cast("ExtensionArray", self._values)
            if self.dtype.kind in "mM":
                # e.g. ArrowDtype - relying on default of NaT for those dtypes
                # (explicitly specifying NaT raises an error)
                return values.to_numpy()
            if self.dtype.kind == "O":
                return values.to_numpy(na_value=None)
            if self.hasnans:
                return values.to_numpy(na_value=np.nan)
            else:
                return values.to_numpy()
        return self._values  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]

    _default_na_rep = "NaN"

    @final
    def _format_flat(
        self,
        *,
        include_name: bool,
        formatter: Callable[..., Any] | None = None,
    ) -> list[str_t]:
        """
        Render a string representation of the Index.
        """
        from pandas.io.formats.format import format_name

        header = []
        if include_name:
            header.append(format_name(self.name))

        if formatter is not None:
            return header + list(self.map(formatter))  # ty: ignore[unsound-return]

        return self._format_with_header(header=header, na_rep=self._default_na_rep)

    def _format_with_header(self, *, header: list[str_t], na_rep: str_t) -> list[str_t]:
        from pandas.io.formats.format import format_array

        values = self._values

        if (
            is_object_dtype(values.dtype)
            or is_string_dtype(values.dtype)
            or isinstance(self.dtype, (IntervalDtype, CategoricalDtype))
        ):
            # TODO: why do we need different justify for these cases?
            justify = "all"
        else:
            justify = "left"
        # passing leading_space=False breaks test_format_missing,
        #  test_index_repr_in_frame_with_nan, but would otherwise make
        #  trim_front unnecessary
        formatted = format_array(values, None, justify=justify)
        result = trim_front(formatted)
        return header + result

    def _get_values_for_csv(
        self,
        *,
        na_rep: str_t = "",
        decimal: str_t = ".",
        float_format: str_t | None = None,
        date_format: str_t | None = None,
        quoting: int | None = None,
    ) -> npt.NDArray[np.object_]:
        return get_values_for_csv(
            self._values,
            na_rep=na_rep,
            decimal=decimal,
            float_format=float_format,
            date_format=date_format,
            quoting=quoting,
        )

    def _summary(self, name: str_t | None = None) -> str_t:
        """
        Return a summarized representation.

        Parameters
        ----------
        name : str
            name to use in the summary representation

        Returns
        -------
        String with a summarized representation of the index
        """
        if len(self) > 0:
            head = self[0]
            if hasattr(head, "format") and not isinstance(head, str):
                head = head.format()
            elif needs_i8_conversion(self.dtype) or is_float(head):
                # e.g. Timedelta or NaN, display as values, not quoted
                head = self._formatter_func(head).replace("'", "")
            tail = self[-1]
            if hasattr(tail, "format") and not isinstance(tail, str):
                tail = tail.format()
            elif needs_i8_conversion(self.dtype) or is_float(tail):
                # e.g. Timedelta or NaN, display as values, not quoted
                tail = self._formatter_func(tail).replace("'", "")

            index_summary = f", {head} to {tail}"
        else:
            index_summary = ""

        if name is None:
            name = type(self).__name__
        return f"{name}: {len(self)} entries{index_summary}"

    # --------------------------------------------------------------------
    # Conversion Methods

    def to_flat_index(self) -> Self:
        """
        Return the Index unchanged, since it is already flat.

        An ``Index`` has a single level, so there is nothing to flatten. This
        method exists so that code can call ``to_flat_index`` on any index,
        for example on ``df.columns``, without checking whether it is a
        ``MultiIndex`` first.

        Returns
        -------
        Index
            The caller itself, not a copy.

        See Also
        --------
        MultiIndex.to_flat_index : Convert a MultiIndex to an Index of tuples.

        Examples
        --------
        >>> idx = pd.Index(["a", "b", "c"])
        >>> idx.to_flat_index()
        Index(['a', 'b', 'c'], dtype='str')

        The same call works on a ``MultiIndex``, where it flattens the levels
        into tuples:

        >>> mi = pd.MultiIndex.from_arrays([["a", "b"], [1, 2]])
        >>> mi.to_flat_index()
        Index([('a', 1), ('b', 2)], dtype='object')
        """
        return self

    @final
    def to_series(
        self, index: Axes | None = None, name: Hashable | None = None
    ) -> Series:
        """
        Create a Series with both index and values equal to the index keys.

        Useful with map for returning an indexer based on an index.

        Parameters
        ----------
        index : Index or array-like, optional
            Index of resulting Series. If None, defaults to original index.
        name : str, optional
            Name of resulting Series. If None, defaults to name of original
            index.

        Returns
        -------
        Series
            The dtype will be based on the type of the Index values.

        See Also
        --------
        Index.to_frame : Convert an Index to a DataFrame.
        Series.to_frame : Convert Series to DataFrame.

        Examples
        --------
        >>> idx = pd.Index(["Ant", "Bear", "Cow"], name="animal")

        By default, the original index and original name is reused.

        >>> idx.to_series()
        animal
        Ant      Ant
        Bear    Bear
        Cow      Cow
        Name: animal, dtype: str

        To enforce a new index, specify new labels to ``index``:

        >>> idx.to_series(index=[0, 1, 2])
        0     Ant
        1    Bear
        2     Cow
        Name: animal, dtype: str

        To override the name of the resulting column, specify ``name``:

        >>> idx.to_series(name="zoo")
        animal
        Ant      Ant
        Bear    Bear
        Cow      Cow
        Name: zoo, dtype: str
        """
        from pandas import Series

        if index is None:
            index = self._view()
        if name is None:
            name = self.name

        return Series(self._values.copy(), index=index, name=name)

    def to_frame(
        self, index: bool = True, name: Hashable = lib.no_default
    ) -> DataFrame:
        """
        Create a DataFrame with a column containing the Index.

        This method wraps the Index values into a single-column DataFrame,
        optionally preserving the original Index as the new DataFrame's index.

        Parameters
        ----------
        index : bool, default True
            Set the index of the returned DataFrame as the original Index.

        name : Hashable, defaults to index.name
            The passed name should substitute for the index name (if it has
            one).

        Returns
        -------
        DataFrame
            DataFrame containing the original Index data.

        See Also
        --------
        Index.to_series : Convert an Index to a Series.
        Series.to_frame : Convert Series to DataFrame.

        Examples
        --------
        >>> idx = pd.Index(["Ant", "Bear", "Cow"], name="animal")
        >>> idx.to_frame()
               animal
        animal
        Ant       Ant
        Bear     Bear
        Cow       Cow

        By default, the original Index is reused. To enforce a new Index:

        >>> idx.to_frame(index=False)
            animal
        0   Ant
        1  Bear
        2   Cow

        To override the name of the resulting column, specify `name`:

        >>> idx.to_frame(index=False, name="zoo")
            zoo
        0   Ant
        1  Bear
        2   Cow
        """
        from pandas import DataFrame

        if name is lib.no_default:
            # GH#18484 tuple names are labels, not a passed axis
            result_name = Index(self._get_level_names(), tupleize_cols=False)
        else:
            result_name = Index([name])
        result = DataFrame(self, copy=False)
        result.columns = result_name

        if index:
            result.index = self
        return result

    # --------------------------------------------------------------------
    # Name-Centric Methods

    @property
    def name(self) -> Hashable:
        """
        Return Index or MultiIndex name.

        The name (or label) of an Index provides metadata that can be used
        to identify the axis in DataFrames and Series.

        Returns
        -------
        label (hashable object)
            The name of the Index.

        See Also
        --------
        Index.set_names: Able to set new names partially and by level.
        Index.rename: Able to set new names partially and by level.
        Series.name: Corresponding Series property.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3], name="x")
        >>> idx
        Index([1, 2, 3], dtype='int64',  name='x')
        >>> idx.name
        'x'
        """
        return self._name

    @name.setter
    def name(self, value: Hashable) -> None:
        if self._no_setting_name:
            # Used in MultiIndex.levels to avoid silently ignoring name updates.
            raise RuntimeError(
                "Cannot set name on a level of a MultiIndex. Use "
                "'MultiIndex.set_names' instead."
            )
        maybe_extract_name(value, None, type(self))
        self._name = value

    def _get_default_index_names(
        self,
        names: Sequence[Hashable] | int | str_t | None = None,
        default: Hashable = None,
    ) -> list[Hashable]:
        """
        Get names of index.

        Parameters
        ----------
        names : int, str or 1-dimensional list, default None
            Index names to set.
        default : str
            Default name of index.

        Raises
        ------
        TypeError
            if names not str or list-like
        """
        from pandas.core.indexes.multi import MultiIndex

        if names is not None:
            if isinstance(names, (int, str)):
                names = [names]

        if not isinstance(names, list) and names is not None:
            raise ValueError("Index names must be str or 1-dimensional list")

        if not names:  # ty: ignore[truthiness-test-of-none-union]
            if isinstance(self, MultiIndex):
                names = com.fill_missing_names(self.names)
            else:
                names = [default] if self.name is None else [self.name]

        return names  # ty: ignore[invalid-explicit-return]

    def _get_names(self) -> FrozenList:
        """
        Get names on index.

        This method returns a FrozenList containing the names of the object.
        It's primarily intended for internal use.

        Returns
        -------
        FrozenList
            A FrozenList containing the object's names, contains None if the object
            does not have a name.

        See Also
        --------
        Index.name : Index name as a string, or None for MultiIndex.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3], name="x")
        >>> idx.names
        FrozenList(['x'])

        >>> idx = pd.Index([1, 2, 3], name=("x", "y"))
        >>> idx.names
        FrozenList([('x', 'y')])

        If the index does not have a name set:

        >>> idx = pd.Index([1, 2, 3])
        >>> idx.names
        FrozenList([None])
        """
        return FrozenList((self.name,))

    def _set_names(
        self, values: Sequence[Hashable], *, level: int | Sequence[int] | None = None
    ) -> None:
        """
        Set new names on index. Each name has to be a hashable type.

        Parameters
        ----------
        values : str or sequence
            name(s) to set
        level : int, level name, or sequence of int/level names (default None)
            If the index is a MultiIndex (hierarchical), level(s) to set (None
            for all levels).  Otherwise level must be None

        Raises
        ------
        TypeError if each name is not hashable.
        """
        if not is_list_like(values):
            raise ValueError("Names must be a list-like")
        if len(values) != 1:
            raise ValueError(f"Length of new names must be 1, got {len(values)}")

        # GH 20527
        # All items in 'name' need to be hashable:
        validate_all_hashable(*values, error_name=f"{type(self).__name__}.name")

        self._name = values[0]

    names = property(fset=_set_names, fget=_get_names)

    @overload
    def set_names(
        self,
        names: Hashable | Sequence[Hashable] | dict[Hashable, Hashable],
        *,
        level: Hashable | Sequence[Hashable] | None = ...,
        inplace: Literal[False] = ...,
    ) -> Self: ...

    @overload
    def set_names(
        self,
        names: Hashable | Sequence[Hashable] | dict[Hashable, Hashable],
        *,
        level: Hashable | Sequence[Hashable] | None = ...,
        inplace: Literal[True],
    ) -> None: ...

    @overload
    def set_names(
        self,
        names: Hashable | Sequence[Hashable] | dict[Hashable, Hashable],
        *,
        level: Hashable | Sequence[Hashable] | None = ...,
        inplace: bool = ...,
    ) -> Self | None: ...

    def set_names(
        self,
        names: Hashable | Sequence[Hashable] | dict[Hashable, Hashable],
        *,
        level: Hashable | Sequence[Hashable] | None = None,
        inplace: bool = False,
    ) -> Self | None:
        """
        Set Index or MultiIndex name.

        Able to set new names partially and by level.

        Parameters
        ----------
        names : Hashable or a sequence of the previous or dict-like for MultiIndex
            Name(s) to set.

        level : int, Hashable or a sequence of the previous, optional
            If the index is a MultiIndex and names is not dict-like, level(s) to set
            (None for all levels). Otherwise level must be None.

        inplace : bool, default False
            Modifies the object directly, instead of creating a new Index or
            MultiIndex.

        Returns
        -------
        Index or None
            The same type as the caller or None if ``inplace=True``.

        See Also
        --------
        Index.rename : Able to set new names without level.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3, 4])
        >>> idx
        Index([1, 2, 3, 4], dtype='int64')
        >>> idx.set_names("quarter")
        Index([1, 2, 3, 4], dtype='int64', name='quarter')

        >>> idx = pd.MultiIndex.from_product([["python", "cobra"], [2018, 2019]])
        >>> idx
        MultiIndex([('python', 2018),
                    ('python', 2019),
                    ( 'cobra', 2018),
                    ( 'cobra', 2019)],
                   )
        >>> idx = idx.set_names(["kind", "year"])
        >>> idx.set_names("species", level=0)
        MultiIndex([('python', 2018),
                    ('python', 2019),
                    ( 'cobra', 2018),
                    ( 'cobra', 2019)],
                   names=['species', 'year'])

        When renaming levels with a dict, levels can not be passed.

        >>> idx.set_names({"kind": "snake"})
        MultiIndex([('python', 2018),
                    ('python', 2019),
                    ( 'cobra', 2018),
                    ( 'cobra', 2019)],
                   names=['snake', 'year'])
        """
        if level is not None and not isinstance(self, ABCMultiIndex):
            raise ValueError("Level must be None for non-MultiIndex")

        if level is not None and not is_list_like(level) and is_list_like(names):
            raise TypeError("Names must be a string when a single level is provided.")

        if not is_list_like(names) and level is None and self.nlevels > 1:
            raise TypeError("Must pass list-like as `names`.")

        if is_dict_like(names) and not isinstance(self, ABCMultiIndex):
            raise TypeError("Can only pass dict-like as `names` for MultiIndex.")

        if is_dict_like(names) and level is not None:
            raise TypeError("Can not pass level for dictlike `names`.")

        if isinstance(self, ABCMultiIndex) and is_dict_like(names) and level is None:
            # Transform dict to list of new names and corresponding levels
            level_list: list[int] = []
            names_adjusted: list[Hashable] = []
            for i, name in enumerate(self.names):
                if name in names.keys():  # type: ignore[union-attr]  # ty: ignore[missing-union-attribute]
                    level_list.append(i)
                    names_adjusted.append(names[name])  # type: ignore[index]  # ty: ignore[not-subscriptable]
            level = level_list
            names = names_adjusted

        if not is_list_like(names):
            names = [names]  # type: ignore[assignment]  # ty: ignore[invalid-assignment]
        if level is not None and not is_list_like(level):
            level = [level]  # ty: ignore[invalid-assignment]

        if inplace:
            idx = self
        else:
            idx = self._view()

        idx._set_names(names, level=level)  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]
        if not inplace:
            return idx
        return None

    @overload
    def rename(
        self, name: Hashable | Sequence[Hashable], *, inplace: Literal[False] = ...
    ) -> Self: ...

    @overload
    def rename(
        self, name: Hashable | Sequence[Hashable], *, inplace: Literal[True]
    ) -> None: ...

    def rename(
        self, name: Hashable | Sequence[Hashable], *, inplace: bool = False
    ) -> Self | None:
        """
        Alter Index or MultiIndex name.

        Able to set new names without level. Defaults to returning new index.
        Length of names must match number of levels in MultiIndex.

        Parameters
        ----------
        name : Hashable or a sequence of the previous
            Name(s) to set.
        inplace : bool, default False
            Modifies the object directly, instead of creating a new Index or
            MultiIndex.

        Returns
        -------
        Index or None
            The same type as the caller or None if ``inplace=True``.

        See Also
        --------
        Index.set_names : Able to set new names partially and by level.

        Examples
        --------
        >>> idx = pd.Index(["A", "C", "A", "B"], name="score")
        >>> idx.rename("grade")
        Index(['A', 'C', 'A', 'B'], dtype='str', name='grade')

        >>> idx = pd.MultiIndex.from_product(
        ...     [["python", "cobra"], [2018, 2019]], names=["kind", "year"]
        ... )
        >>> idx
        MultiIndex([('python', 2018),
                    ('python', 2019),
                    ( 'cobra', 2018),
                    ( 'cobra', 2019)],
                   names=['kind', 'year'])
        >>> idx.rename(["species", "year"])
        MultiIndex([('python', 2018),
                    ('python', 2019),
                    ( 'cobra', 2018),
                    ( 'cobra', 2019)],
                   names=['species', 'year'])
        >>> idx.rename("species")
        Traceback (most recent call last):
        TypeError: Must pass list-like as `names`.
        """
        return self.set_names([name], inplace=inplace)

    # --------------------------------------------------------------------
    # Level-Centric Methods

    @property
    def nlevels(self) -> int:
        """
        Number of levels.
        """
        return 1

    def _sort_levels_monotonic(self) -> Self:
        """
        Compat with MultiIndex.
        """
        return self

    @final
    def _validate_index_level(self, level: Level) -> None:
        """
        Validate index level.

        For single-level Index getting level number is a no-op, but some
        verification must be done like in MultiIndex.

        """
        is_level_na = cast("bool", isna(level))
        is_name_na = cast("bool", isna(self.name))
        if is_level_na and is_name_na:
            if is_matching_na(level, self.name):
                return
            raise KeyError(
                f"Requested level ({level}) does not match index name ({self.name})"
            )
        elif is_level_na:
            raise KeyError(
                f"Requested level ({level}) does not match index name ({self.name})"
            )

        if is_integer(level):
            if is_integer(self.name) and level == self.name:
                return
            if level < 0 and level != -1:
                raise IndexError(
                    "Too many levels: Index has only 1 level, "
                    f"{level} is not a valid level number"
                )
            if level > 0:
                raise IndexError(
                    f"Too many levels: Index has only 1 level, not {level + 1}"
                )
            return
        elif level != self.name:
            raise KeyError(
                f"Requested level ({level}) does not match index name ({self.name})"
            )

    def _get_level_number(self, level: Level) -> int:
        self._validate_index_level(level)
        return 0

    def sortlevel(
        self,
        level: Level | None = None,
        ascending: bool | list[bool] = True,
        sort_remaining: bool | None = None,
        na_position: NaPosition = "first",
    ) -> tuple[Self, np.ndarray]:
        """
        For internal compatibility with the Index API.

        Sort the Index. This is for compat with MultiIndex

        Parameters
        ----------
        ascending : bool, default True
            False to sort in descending order
        na_position : {'first' or 'last'}, default 'first'
            Argument 'first' puts NaNs at the beginning, 'last' puts NaNs at
            the end.

            .. versionadded:: 2.1.0

        level, sort_remaining are compat parameters

        Returns
        -------
        Index
        """
        if not isinstance(ascending, (list, bool)):
            raise TypeError(
                "ascending must be a single bool value or"
                "a list of bool values of length 1"
            )

        if isinstance(ascending, list):
            if len(ascending) != 1:
                raise TypeError("ascending must be a list of bool values of length 1")
            ascending = ascending[0]

        if not isinstance(ascending, bool):
            raise TypeError("ascending must be a bool value")

        return self.sort_values(
            return_indexer=True, ascending=ascending, na_position=na_position
        )

    def _get_level_values(self, level: Level) -> Index:
        """
        Return an Index of values for requested level.

        This is primarily useful to get an individual level of values from a
        MultiIndex, but is provided on Index as well for compatibility.

        Parameters
        ----------
        level : int or str
            It is either the integer position or the name of the level.

        Returns
        -------
        Index
            Calling object, as there is only one level in the Index.

        See Also
        --------
        MultiIndex.get_level_values : Get values for a level of a MultiIndex.

        Notes
        -----
        For Index, level should be 0, since there are no multiple levels.

        Examples
        --------
        >>> idx = pd.Index(list("abc"))
        >>> idx
        Index(['a', 'b', 'c'], dtype='str')

        Get level values by supplying `level` as integer:

        >>> idx.get_level_values(0)
        Index(['a', 'b', 'c'], dtype='str')
        """
        self._validate_index_level(level)
        return self

    get_level_values = _get_level_values

    @final
    def droplevel(self, level: IndexLabel = 0) -> Index:
        """
        Return index with requested level(s) removed.

        If resulting index has only 1 level left, the result will be
        of Index type, not MultiIndex. The original index is not modified inplace.

        Parameters
        ----------
        level : int, str, or list-like, default 0
            If a string is given, must be the name of a level
            If list-like, elements must be names or indexes of levels.

        Returns
        -------
        Index or MultiIndex
            Returns an Index or MultiIndex object, depending on the resulting index
            after removing the requested level(s).

        See Also
        --------
        Index.dropna : Return Index without NA/NaN values.

        Examples
        --------
        >>> mi = pd.MultiIndex.from_arrays(
        ...     [[1, 2], [3, 4], [5, 6]], names=["x", "y", "z"]
        ... )
        >>> mi
        MultiIndex([(1, 3, 5),
                    (2, 4, 6)],
                   names=['x', 'y', 'z'])

        >>> mi.droplevel()
        MultiIndex([(3, 5),
                    (4, 6)],
                   names=['y', 'z'])

        >>> mi.droplevel(2)
        MultiIndex([(1, 3),
                    (2, 4)],
                   names=['x', 'y'])

        >>> mi.droplevel("z")
        MultiIndex([(1, 3),
                    (2, 4)],
                   names=['x', 'y'])

        >>> mi.droplevel(["x", "y"])
        Index([5, 6], dtype='int64', name='z')
        """
        if not isinstance(level, (tuple, list)):
            level = [level]

        levnums = sorted((self._get_level_number(lev) for lev in level), reverse=True)

        return self._drop_level_numbers(levnums)

    @final
    def _drop_level_numbers(self, levnums: list[int]) -> Index:
        """
        Drop MultiIndex levels by level _number_, not name.
        """

        if not levnums and not isinstance(self, ABCMultiIndex):
            return self
        if len(levnums) >= self.nlevels:
            raise ValueError(
                f"Cannot remove {len(levnums)} levels from an index with "
                f"{self.nlevels} levels: at least one level must be left."
            )
        # The two checks above guarantee that here self is a MultiIndex
        self = cast("MultiIndex", self)

        new_levels = list(self.levels)
        new_codes = list(self.codes)
        new_names = list(self.names)

        for i in levnums:
            new_levels.pop(i)
            new_codes.pop(i)
            new_names.pop(i)

        return droplevel_result(new_levels, new_codes, new_names)

    # --------------------------------------------------------------------
    # Introspection Methods

    @cache_readonly
    @final
    def _can_hold_na(self) -> bool:
        if isinstance(self.dtype, ExtensionDtype):
            return self.dtype._can_hold_na
        if self.dtype.kind in "iub":
            return False
        return True

    @property
    def is_monotonic_increasing(self) -> bool:
        """
        Return a boolean if the values are equal or increasing.

        A monotonically increasing index has values that are equal to or
        greater than the preceding value. This is useful for checking if
        an index is sorted in non-decreasing order.

        Returns
        -------
        bool

        See Also
        --------
        Index.is_monotonic_decreasing : Check if the values are equal or decreasing.

        Examples
        --------
        >>> pd.Index([1, 2, 3]).is_monotonic_increasing
        True
        >>> pd.Index([1, 2, 2]).is_monotonic_increasing
        True
        >>> pd.Index([1, 3, 2]).is_monotonic_increasing
        False
        """
        if (
            isinstance(self._values, ExtensionArray)
            and self._engine_target_is_object_cast
            and not isinstance(self.dtype, StringDtype)
        ):
            # For custom EAs we use ObjectEngine by default, which gets the EA as
            # object ndarray -> use the EA's implementation directly instead of engine.
            # Strings are excluded, they use StringObjectEngine.
            return self._values._is_monotonic_increasing
        return self._engine.is_monotonic_increasing

    @property
    def is_monotonic_decreasing(self) -> bool:
        """
        Return a boolean if the values are equal or decreasing.

        A monotonically decreasing index has values that are equal to or
        less than the preceding value. This is useful for checking if
        an index is sorted in non-increasing order.

        Returns
        -------
        bool

        See Also
        --------
        Index.is_monotonic_increasing : Check if the values are equal or increasing.

        Examples
        --------
        >>> pd.Index([3, 2, 1]).is_monotonic_decreasing
        True
        >>> pd.Index([3, 2, 2]).is_monotonic_decreasing
        True
        >>> pd.Index([3, 1, 2]).is_monotonic_decreasing
        False
        """
        if (
            isinstance(self._values, ExtensionArray)
            and self._engine_target_is_object_cast
            and not isinstance(self.dtype, StringDtype)
        ):
            # For custom EAs we use ObjectEngine by default, which gets the EA as
            # object ndarray -> use the EA's implementation directly instead of engine.
            # Strings are excluded, they use StringObjectEngine.
            return self._values._is_monotonic_decreasing
        return self._engine.is_monotonic_decreasing

    @final
    @property
    def _is_strictly_monotonic_increasing(self) -> bool:
        """
        Return if the index is strictly monotonic increasing
        (only increasing) values.

        Examples
        --------
        >>> Index([1, 2, 3])._is_strictly_monotonic_increasing
        True
        >>> Index([1, 2, 2])._is_strictly_monotonic_increasing
        False
        >>> Index([1, 3, 2])._is_strictly_monotonic_increasing
        False
        """
        return self.is_unique and self.is_monotonic_increasing

    @final
    @property
    def _is_strictly_monotonic_decreasing(self) -> bool:
        """
        Return if the index is strictly monotonic decreasing
        (only decreasing) values.

        Examples
        --------
        >>> Index([3, 2, 1])._is_strictly_monotonic_decreasing
        True
        >>> Index([3, 2, 2])._is_strictly_monotonic_decreasing
        False
        >>> Index([3, 1, 2])._is_strictly_monotonic_decreasing
        False
        """
        return self.is_unique and self.is_monotonic_decreasing

    @cache_readonly
    def is_unique(self) -> bool:
        """
        Return if the index has unique values.

        The uniqueness check is based on exact equality of values. An index
        with no repeated values returns ``True``, otherwise ``False``.

        Returns
        -------
        bool

        See Also
        --------
        Index.has_duplicates : Inverse method that checks if it has duplicate values.

        Examples
        --------
        >>> idx = pd.Index([1, 5, 7, 7])
        >>> idx.is_unique
        False

        >>> idx = pd.Index([1, 5, 7])
        >>> idx.is_unique
        True

        >>> idx = pd.Index(["Watermelon", "Orange", "Apple", "Watermelon"]).astype(
        ...     "category"
        ... )
        >>> idx.is_unique
        False

        >>> idx = pd.Index(["Orange", "Apple", "Watermelon"]).astype("category")
        >>> idx.is_unique
        True
        """
        return self._engine.is_unique

    @final
    @property
    def has_duplicates(self) -> bool:
        """
        Check if the Index has duplicate values.

        This is the inverse of :attr:`~Index.is_unique`. It returns ``True``
        if any value appears more than once in the index, ``False`` otherwise.

        Returns
        -------
        bool
            Whether or not the Index has duplicate values.

        See Also
        --------
        Index.is_unique : Inverse method that checks if it has unique values.

        Examples
        --------
        >>> idx = pd.Index([1, 5, 7, 7])
        >>> idx.has_duplicates
        True

        >>> idx = pd.Index([1, 5, 7])
        >>> idx.has_duplicates
        False

        >>> idx = pd.Index(["Watermelon", "Orange", "Apple", "Watermelon"]).astype(
        ...     "category"
        ... )
        >>> idx.has_duplicates
        True

        >>> idx = pd.Index(["Orange", "Apple", "Watermelon"]).astype("category")
        >>> idx.has_duplicates
        False
        """
        return not self.is_unique

    @cache_readonly
    def inferred_type(self) -> str_t:
        """
        Return a string of the type inferred from the values.

        This inspects the actual values in the Index to determine their type,
        which may differ from the stored :attr:`~Index.dtype`. For example,
        an object-dtype Index containing only integers returns ``'integer'``.

        See Also
        --------
        Index.dtype : Return the dtype object of the underlying data.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3])
        >>> idx
        Index([1, 2, 3], dtype='int64')
        >>> idx.inferred_type
        'integer'
        """
        return lib.infer_dtype(self._values, skipna=False)

    @cache_readonly
    @final
    def _is_all_dates(self) -> bool:
        """
        Whether or not the index values only consist of dates.
        """
        if needs_i8_conversion(self.dtype):
            return True
        elif self.dtype != _dtype_obj:
            # TODO(ExtensionIndex): 3rd party EA might override?
            # Note: this includes IntervalIndex, even when the left/right
            #  contain datetime-like objects.
            return False
        elif self._is_multi:
            return False
        return is_datetime_array(ensure_object(self._values))  # ty: ignore[unsound-return]

    @final
    @cache_readonly
    def _is_multi(self) -> bool:
        """
        Cached check equivalent to isinstance(self, MultiIndex)
        """
        return isinstance(self, ABCMultiIndex)

    # --------------------------------------------------------------------
    # Pickle Methods

    def __reduce__(self) -> tuple[Any, ...]:
        d = {"data": self._data, "name": self.name}
        return _new_Index, (type(self), d), None

    # --------------------------------------------------------------------
    # Null Handling Methods

    @cache_readonly
    def _na_value(self) -> Hashable:
        """The expected NA value to use with this index."""
        dtype = self.dtype
        if isinstance(dtype, np.dtype):
            if dtype.kind in "mM":
                return NaT
            return np.nan
        return dtype.na_value  # ty: ignore[unsound-return]

    @cache_readonly
    def _isnan(self) -> npt.NDArray[np.bool_]:
        """
        Return if each value is NaN.
        """
        if self._can_hold_na:
            return isna(self)
        else:
            # shouldn't reach to this condition by checking hasnans beforehand
            values = np.empty(len(self), dtype=np.bool_)
            values.fill(False)
            return values

    @cache_readonly
    def hasnans(self) -> bool:
        """
        Return True if there are any NaNs.

        Enables various performance speedups.

        Returns
        -------
        bool

        See Also
        --------
        Index.isna : Detect missing values.
        Index.dropna : Return Index without NA/NaN values.
        Index.fillna : Fill NA/NaN values with the specified value.

        Examples
        --------
        >>> s = pd.Series([1, 2, 3], index=["a", "b", None])
        >>> s
        a    1
        b    2
        None 3
        dtype: int64
        >>> s.index.hasnans
        True
        """
        if self._can_hold_na:
            return bool(self._isnan.any())
        else:
            return False

    @final
    def isna(self) -> npt.NDArray[np.bool_]:
        """
        Detect missing values.

        Return a boolean same-sized object indicating if the values are NA.
        NA values, such as ``None``, :attr:`numpy.NaN` or :attr:`pd.NaT`, get
        mapped to ``True`` values.
        Everything else get mapped to ``False`` values. Characters such as
        empty strings `''` or :attr:`numpy.inf` are not considered NA values.

        Returns
        -------
        numpy.ndarray[bool]
            A boolean array of whether my values are NA.

        See Also
        --------
        Index.notna : Boolean inverse of isna.
        Index.dropna : Omit entries with missing values.
        isna : Top-level isna.
        Series.isna : Detect missing values in Series object.

        Examples
        --------
        Show which entries in a pandas.Index are NA. The result is an
        array.

        >>> idx = pd.Index([5.2, 6.0, np.nan])
        >>> idx
        Index([5.2, 6.0, NaN], dtype='float64')
        >>> idx.isna()
        array([False, False,  True])

        Empty strings are not considered NA values. None is considered an NA
        value.

        >>> idx = pd.Index(["black", "", "red", None])
        >>> idx
        Index(['black', '', 'red', NaN], dtype='str')
        >>> idx.isna()
        array([False, False, False,  True])

        For datetimes, `NaT` (Not a Time) is considered as an NA value.

        >>> idx = pd.DatetimeIndex(
        ...     [pd.Timestamp("1940-04-25"), pd.Timestamp(""), None, pd.NaT]
        ... )
        >>> idx
        DatetimeIndex(['1940-04-25', 'NaT', 'NaT', 'NaT'],
                      dtype='datetime64[us]', freq=None)
        >>> idx.isna()
        array([False,  True,  True,  True])
        """
        return self._isnan

    isnull = isna

    @final
    def notna(self) -> npt.NDArray[np.bool_]:
        """
        Detect existing (non-missing) values.

        Return a boolean same-sized object indicating if the values are not NA.
        Non-missing values get mapped to ``True``. Characters such as empty
        strings ``''`` or :attr:`numpy.inf` are not considered NA values.
        NA values, such as None or :attr:`numpy.NaN`, get mapped to ``False``
        values.

        Returns
        -------
        numpy.ndarray[bool]
            Boolean array to indicate which entries are not NA.

        See Also
        --------
        Index.notnull : Alias of notna.
        Index.isna: Inverse of notna.
        notna : Top-level notna.

        Examples
        --------
        Show which entries in an Index are not NA. The result is an
        array.

        >>> idx = pd.Index([5.2, 6.0, np.nan])
        >>> idx
        Index([5.2, 6.0, NaN], dtype='float64')
        >>> idx.notna()
        array([ True,  True, False])

        Empty strings are not considered NA values. None is considered a NA
        value.

        >>> idx = pd.Index(["black", "", "red", None])
        >>> idx
        Index(['black', '', 'red', NaN], dtype='str')
        >>> idx.notna()
        array([ True,  True,  True, False])
        """
        return ~self.isna()

    notnull = notna

    def fillna(self, value: object) -> Index:
        """
        Fill NA/NaN values with the specified value.

        Returns a new Index with all NA/NaN entries replaced by the given
        scalar value.

        Parameters
        ----------
        value : scalar
            Scalar value to use to fill holes (e.g. 0).
            This value cannot be a list-likes.

        Returns
        -------
        Index
           NA/NaN values replaced with `value`.

        See Also
        --------
        DataFrame.fillna : Fill NaN values of a DataFrame.
        Series.fillna : Fill NaN Values of a Series.

        Examples
        --------
        >>> idx = pd.Index([np.nan, np.nan, 3])
        >>> idx.fillna(0)
        Index([0.0, 0.0, 3.0], dtype='float64')
        """
        if is_list_like(value, allow_sets=False) and not isinstance(value, tuple):
            raise TypeError(f"'value' must be a scalar, passed: {type(value).__name__}")

        if self.hasnans:
            values = self._values
            validate = getattr(values, "_validate_setitem_value", None)
            if validate is not None and not isinstance(self.dtype, np.dtype):
                # GH#25288 can_hold_element is permissive for most ExtensionArrays;
                #  the array's own setitem validation is authoritative.
                try:
                    validate(value)
                    can_hold = True
                except (ValueError, TypeError):
                    can_hold = False
            else:
                can_hold = can_hold_element(values, value)

            if not can_hold and not is_valid_na_for_dtype(value, self.dtype):
                # GH#45153 fillna with incompatible value requiring any
                #  dtype casting is deprecated.
                warnings.warn(
                    f"'{type(value).__name__}' is not supported as a fill "
                    f"value for {self.dtype} dtype. In a future version, "
                    f"calling fillna with an incompatible value will raise. "
                    f"Explicitly cast to a common dtype before filling.",
                    Pandas4Warning,
                    stacklevel=find_stack_level(),
                )
            result = self.putmask(self._isnan, value)
            # no need to care metadata other than name
            # because it can't have freq if it has NaTs
            # _with_infer needed for test_fillna_categorical
            return Index._with_infer(result, name=self.name, copy=False)
        return self._view()

    def dropna(self, how: AnyAll = "any") -> Self:
        """
        Return Index without NA/NaN values.

        Removes missing values from the Index, returning a shorter Index
        containing only non-NA entries.

        Parameters
        ----------
        how : {'any', 'all'}, default 'any'
            If the Index is a MultiIndex, drop the value when any or all levels
            are NaN.

        Returns
        -------
        Index
            Returns an Index object after removing NA/NaN values.

        See Also
        --------
        Index.fillna : Fill NA/NaN values with the specified value.
        Index.isna : Detect missing values.

        Examples
        --------
        >>> idx = pd.Index([1, np.nan, 3])
        >>> idx.dropna()
        Index([1.0, 3.0], dtype='float64')
        """
        if how not in ("any", "all"):
            raise ValueError(f"invalid how option: {how}")

        if self.hasnans:
            res_values = self._values[~self._isnan]
            return type(self)._simple_new(res_values, name=self.name)
        return self._view()

    # --------------------------------------------------------------------
    # Uniqueness Methods

    def unique(self, level: Hashable | None = None) -> Self:
        """
        Return unique values in the index.

        Unique values are returned in order of appearance, this does NOT sort.

        Parameters
        ----------
        level : int or hashable, optional
            Only return values from specified level (for MultiIndex).
            If int, gets the level by integer position, else by level name.

        Returns
        -------
        Index
            Unique values in the index.

        See Also
        --------
        unique : Numpy array of unique values in that column.
        Series.unique : Return unique values of Series object.

        Examples
        --------
        >>> idx = pd.Index([1, 1, 2, 3, 3])
        >>> idx.unique()
        Index([1, 2, 3], dtype='int64')
        """
        if level is not None:
            self._validate_index_level(level)

        if self.is_unique:
            return self._view()

        result = super().unique()  # type: ignore[no-untyped-call]
        return self._shallow_copy(result)

    def drop_duplicates(self, *, keep: DropKeep = "first") -> Self:
        """
        Return Index with duplicate values removed.

        The ``keep`` parameter controls which duplicate values are removed.
        The original Index is not modified.

        Parameters
        ----------
        keep : {'first', 'last', ``False``}, default 'first'
            - 'first' : Drop duplicates except for the first occurrence.
            - 'last' : Drop duplicates except for the last occurrence.
            - ``False`` : Drop all duplicates.

        Returns
        -------
        Index
            A new Index object with the duplicate values removed.

        See Also
        --------
        Series.drop_duplicates : Equivalent method on Series.
        DataFrame.drop_duplicates : Equivalent method on DataFrame.
        Index.duplicated : Related method on Index, indicating duplicate
            Index values.

        Examples
        --------
        Generate a pandas.Index with duplicate values.

        >>> idx = pd.Index(["llama", "cow", "llama", "beetle", "llama", "hippo"])

        The `keep` parameter controls  which duplicate values are removed.
        The value 'first' keeps the first occurrence for each
        set of duplicated entries. The default value of keep is 'first'.

        >>> idx.drop_duplicates(keep="first")
        Index(['llama', 'cow', 'beetle', 'hippo'], dtype='str')

        The value 'last' keeps the last occurrence for each set of duplicated
        entries.

        >>> idx.drop_duplicates(keep="last")
        Index(['cow', 'beetle', 'llama', 'hippo'], dtype='str')

        The value ``False`` discards all sets of duplicated entries.

        >>> idx.drop_duplicates(keep=False)
        Index(['cow', 'beetle', 'hippo'], dtype='str')
        """
        validate_keep(keep)
        if self.is_unique:
            return self._view()

        return super().drop_duplicates(keep=keep)

    @deprecate_nonkeyword_arguments(Pandas4Warning, allowed_args=["self"])
    def duplicated(self, keep: DropKeep = "first") -> npt.NDArray[np.bool_]:
        """
        Indicate duplicate index values.

        Duplicated values are indicated as ``True`` values in the resulting
        array. Either all duplicates, all except the first, or all except the
        last occurrence of duplicates can be indicated.

        Parameters
        ----------
        keep : {'first', 'last', False}, default 'first'
            The value or values in a set of duplicates to mark as missing.

            - 'first' : Mark duplicates as ``True`` except for the first
              occurrence.
            - 'last' : Mark duplicates as ``True`` except for the last
              occurrence.
            - ``False`` : Mark all duplicates as ``True``.

        Returns
        -------
        np.ndarray[bool]
            A numpy array of boolean values indicating duplicate index values.

        See Also
        --------
        Series.duplicated : Equivalent method on pandas.Series.
        DataFrame.duplicated : Equivalent method on pandas.DataFrame.
        Index.drop_duplicates : Remove duplicate values from Index.

        Examples
        --------
        By default, for each set of duplicated values, the first occurrence is
        set to False and all others to True:

        >>> idx = pd.Index(["llama", "cow", "llama", "beetle", "llama"])
        >>> idx.duplicated()
        array([False, False,  True, False,  True])

        which is equivalent to

        >>> idx.duplicated(keep="first")
        array([False, False,  True, False,  True])

        By using 'last', the last occurrence of each set of duplicated values
        is set on False and all others on True:

        >>> idx.duplicated(keep="last")
        array([ True, False,  True, False, False])

        By setting keep on ``False``, all duplicates are True:

        >>> idx.duplicated(keep=False)
        array([ True, False,  True, False,  True])
        """
        validate_keep(keep)
        if self.is_unique:
            # fastpath available bc we are immutable
            return np.zeros(len(self), dtype=bool)
        return self._duplicated(keep=keep)

    # --------------------------------------------------------------------
    # Arithmetic & Logical Methods

    def __iadd__(self, other: object) -> Self:  # type: ignore[misc]
        # alias for __add__
        return self + other

    @final
    def __bool__(self) -> NoReturn:
        raise ValueError(
            f"The truth value of a {type(self).__name__} is ambiguous. "
            "Use a.empty, a.item(), a.any() or a.all(). "
            "If you are combining conditions, use '&', '|' and '~' instead of "
            "'and', 'or' and 'not'."
        )

    # --------------------------------------------------------------------
    # Set Operation Methods

    def _get_reconciled_name_object(self, other: Index) -> Self:
        """
        If the result of a set operation will be self,
        return a shallow copy of self.
        """
        name = get_op_result_name(self, other)  # type: ignore[no-untyped-call]
        if self.name is not name:
            return self.rename(name)
        return self.copy(deep=False)

    @final
    def _validate_sort_keyword(self, sort: bool | None) -> None:
        if sort not in [None, False, True]:
            raise ValueError(
                "The 'sort' keyword only takes the values of "
                f"None, True, or False; {sort} was passed."
            )

    @final
    def _dti_setop_align_tzs(self, other: Index, setop: str_t) -> tuple[Index, Index]:
        """
        With mismatched timezones, cast both to UTC.
        """
        # Caller is responsible for checking
        #  `self.dtype != other.dtype`
        if (
            isinstance(self, ABCDatetimeIndex)
            and isinstance(other, ABCDatetimeIndex)
            and self.tz is not None
            and other.tz is not None
        ):
            # GH#39328, GH#45357, GH#60080
            # If both timezones are the same, no need to convert to UTC
            if self.tz == other.tz:
                return self, other
            else:
                left = self.tz_convert("UTC")
                right = other.tz_convert("UTC")
                return left, right
        return self, other

    @final
    def union(self, other: Axes, sort: bool | None = None) -> Index:
        """
        Form the union of two Index objects.

        If the Index objects are incompatible, both Index objects will be
        cast to dtype('object') first.

        Parameters
        ----------
        other : Index or array-like
            Index or an array-like object containing elements to form the union
            with the original Index.
        sort : bool or None, default None
            Whether to sort the resulting Index.

            * None : Sort the result, except when

              1. `self` and `other` are equal.
              2. `self` or `other` has length 0.
              3. Some values in `self` or `other` cannot be compared.
                 A RuntimeWarning is issued in this case.

            * False : do not sort the result.
            * True : Sort the result (which may raise TypeError).

        Returns
        -------
        Index
            Returns a new Index object with elements from both the original
            Index and the ``other`` Index.

            If either index contains duplicate entries, the result preserves
            duplicates up to the maximum number of occurrences in either index.

        See Also
        --------
        Index.unique : Return unique values in the index.
        Index.intersection : Form the intersection of two Index objects.
        Index.difference : Return a new Index with elements of index not in `other`.

        Examples
        --------
        Union matching dtypes

        >>> idx1 = pd.Index([1, 2, 3, 4])
        >>> idx2 = pd.Index([3, 4, 5, 6])
        >>> idx1.union(idx2)
        Index([1, 2, 3, 4, 5, 6], dtype='int64')

        Union mismatched dtypes

        >>> idx1 = pd.Index(["a", "b", "c", "d"])
        >>> idx2 = pd.Index([1, 2, 3, 4])
        >>> idx1.union(idx2)
        Index(['a', 'b', 'c', 'd', 1, 2, 3, 4], dtype='object')

        Union with duplicate values

        >>> idx1 = pd.Index([1, 2, 2, 3])
        >>> idx2 = pd.Index([3, 3, 4])
        >>> idx1.union(idx2)
        Index([1, 2, 2, 3, 3, 4], dtype='int64')

        MultiIndex case

        >>> idx1 = pd.MultiIndex.from_arrays(
        ...     [[1, 1, 2, 2], ["Red", "Blue", "Red", "Blue"]]
        ... )
        >>> idx1
        MultiIndex([(1,  'Red'),
            (1, 'Blue'),
            (2,  'Red'),
            (2, 'Blue')],
           )
        >>> idx2 = pd.MultiIndex.from_arrays(
        ...     [[3, 3, 2, 2], ["Red", "Green", "Red", "Green"]]
        ... )
        >>> idx2
        MultiIndex([(3,   'Red'),
            (3, 'Green'),
            (2,   'Red'),
            (2, 'Green')],
           )
        >>> idx1.union(idx2)
        MultiIndex([(1,  'Blue'),
            (1,   'Red'),
            (2,  'Blue'),
            (2, 'Green'),
            (2,   'Red'),
            (3, 'Green'),
            (3,   'Red')],
           )
        >>> idx1.union(idx2, sort=False)
        MultiIndex([(1,   'Red'),
            (1,  'Blue'),
            (2,   'Red'),
            (2,  'Blue'),
            (3,   'Red'),
            (3, 'Green'),
            (2, 'Green')],
           )
        """
        self._validate_sort_keyword(sort)
        self._assert_can_do_setop(other)
        other, result_name = self._convert_can_do_setop(other)

        if self.dtype != other.dtype:
            if (
                isinstance(self, ABCMultiIndex)
                and not is_object_dtype(_unpack_nested_dtype(other))
                and len(other) > 0
            ):
                raise NotImplementedError(
                    "Can only union MultiIndex with MultiIndex or Index of tuples, "
                    "try mi.to_flat_index().union(other) instead."
                )
            self, other = self._dti_setop_align_tzs(other, "union")

            dtype = self._find_common_type_compat(other)
            left = self.astype(dtype, copy=False)
            right = other.astype(dtype, copy=False)
            return left.union(right, sort=sort)

        elif not len(other) or self.equals(other):
            # NB: whether this (and the `if not len(self)` check below) come before
            #  or after the dtype equality check above affects the returned dtype
            result = self._get_reconciled_name_object(other)
            if sort is True:
                return result.sort_values()
            return result

        elif not len(self):
            result = other._get_reconciled_name_object(self)
            if sort is True:
                return result.sort_values()
            return result

        union_result = self._union(other, sort=sort)

        return self._wrap_setop_result(other, union_result)

    def _union(self, other: Index, sort: bool | None) -> Index | ArrayLike | MultiIndex:
        """
        Specific union logic should go here. In subclasses, union behavior
        should be overwritten here rather than in `self.union`.

        Parameters
        ----------
        other : Index or array-like
        sort : False or None, default False
            Whether to sort the resulting index.

            * True : sort the result
            * False : do not sort the result.
            * None : sort the result, except when `self` and `other` are equal
              or when the values cannot be compared.

        Returns
        -------
        Index, MultiIndex, or ArrayLike
        """
        lvals = self._values
        rvals = other._values

        if (
            sort in (None, True)
            and (self.is_unique or other.is_unique)
            and self._can_use_libjoin
            and other._can_use_libjoin
        ):
            # Both are monotonic and at least one is unique, so can use outer join
            #  (actually don't need either unique, but without this restriction
            #  test_union_same_value_duplicated_in_both fails)
            try:
                return self._outer_indexer(other)[0]
            except TypeError:
                # incomparable objects; should only be for object dtype
                value_list = list(lvals)

                # worth making this faster? a very unusual case
                value_set = set(lvals)
                value_list.extend(x for x in rvals if x not in value_set)
                # If objects are unorderable, we must have object dtype.
                return np.array(value_list, dtype=object)

        elif not other.is_unique:
            # other has duplicates
            result_dups = algos.union_with_duplicates(self, other)
            return _maybe_try_sort(result_dups, sort)

        # The rest of this method is analogous to Index._intersection_via_get_indexer

        # Self may have duplicates; other already checked as unique
        # find indexes of things in "other" that are not in "self"
        if self._index_as_unique:
            indexer = self.get_indexer(other)
            missing = (indexer == -1).nonzero()[0]
        else:
            missing = algos.unique1d(self.get_indexer_non_unique(other)[1])

        result: Index | MultiIndex | ArrayLike
        if self._is_multi:
            # Preserve MultiIndex to avoid losing dtypes
            result = self.append(other.take(missing))

        elif len(missing) > 0:
            other_diff = rvals.take(missing)
            result = concat_compat((lvals, other_diff))
        else:
            result = lvals

        result = _maybe_try_sort(result, sort)

        return result

    @final
    def _wrap_setop_result(
        self, other: Index, result: Index | ArrayLike | MultiIndex
    ) -> Index:
        name = get_op_result_name(self, other)  # type: ignore[no-untyped-call]
        if isinstance(result, Index):
            if result.name != name:
                result = result.rename(name)
        else:
            result = self._shallow_copy(result, name=name)
        return result

    @final
    def intersection(self, other: Axes, sort: bool | None = False) -> Index:
        # default sort keyword is different here from other setops intentionally
        #  done in GH#25063
        """
        Form the intersection of two Index objects.

        This returns a new Index with elements common to the index and `other`.

        Parameters
        ----------
        other : Index or array-like
            An Index or an array-like object containing elements to form the
            intersection with the original Index.
        sort : True, False or None, default False
            Whether to sort the resulting index.

            * None : sort the result, except when `self` and `other` are equal
              or when the values cannot be compared.
            * False : do not sort the result.
            * True : Sort the result (which may raise TypeError).

        Returns
        -------
        Index
            Returns a new Index object with elements common to both the original Index
            and the `other` Index.

        See Also
        --------
        Index.union : Form the union of two Index objects.
        Index.difference : Return a new Index with elements of index not in other.
        Index.isin : Return a boolean array where the index values are in values.

        Examples
        --------
        >>> idx1 = pd.Index([1, 2, 3, 4])
        >>> idx2 = pd.Index([3, 4, 5, 6])
        >>> idx1.intersection(idx2)
        Index([3, 4], dtype='int64')
        """
        self._validate_sort_keyword(sort)
        self._assert_can_do_setop(other)
        other, result_name = self._convert_can_do_setop(other)

        if self.dtype != other.dtype:
            self, other = self._dti_setop_align_tzs(other, "intersection")

        if self.equals(other):
            if not self.is_unique:
                result = self.unique()._get_reconciled_name_object(other)
            else:
                result = self._get_reconciled_name_object(other)
            if sort is True:
                result = result.sort_values()
            return result

        if len(self) == 0 or len(other) == 0:
            # fastpath; we need to be careful about having commutativity

            if self._is_multi or other._is_multi:
                # _convert_can_do_setop ensures that we have both or neither
                # We retain self.levels
                return self[:0].rename(result_name)

            dtype = self._find_common_type_compat(other)
            if self.dtype == dtype:
                # Slicing allows us to retain DTI/TDI.freq, RangeIndex

                # Note: self[:0] vs other[:0] affects
                #  1) which index's `freq` we get in DTI/TDI cases
                #     This may be a historical artifact, i.e. no documented
                #     reason for this choice.
                #  2) The `step` we get in RangeIndex cases
                if len(self) == 0:
                    return self[:0].rename(result_name)
                else:
                    return other[:0].rename(result_name)

            return Index([], dtype=dtype, name=result_name)

        elif not self._should_compare(other):
            # We can infer that the intersection is empty.
            if isinstance(self, ABCMultiIndex):
                return self[:0].rename(result_name)  # ty: ignore[missing-union-attribute, unsound-return]
            return Index([], name=result_name)

        elif self.dtype != other.dtype:
            dtype = self._find_common_type_compat(other)
            this = self.astype(dtype, copy=False)
            other = other.astype(dtype, copy=False)
            return this.intersection(other, sort=sort)

        result = self._intersection(other, sort=sort)  # type: ignore[assignment]
        return self._wrap_intersection_result(other, result)

    def _intersection(
        self, other: Index, sort: bool | None = False
    ) -> Index | ArrayLike | MultiIndex:
        """
        intersection specialized to the case with matching dtypes.
        """
        if self._can_use_libjoin and other._can_use_libjoin:
            try:
                res_indexer, indexer, _ = self._inner_indexer(other)
            except TypeError:
                # non-comparable; should only be for object dtype
                pass
            else:
                res: ArrayLike
                values = self._values
                if isinstance(values, ArrowExtensionArray) and isinstance(
                    res_indexer, ArrowExtensionArray
                ):
                    # merge output is sorted, so duplicates are adjacent
                    if is_numeric_dtype(self.dtype):
                        taken = res_indexer
                    else:
                        # the join target is lossy for time64[ns]
                        taken = values.take(indexer)
                    fast = taken._unique_by_run_ends()
                    res = taken.unique() if fast is None else fast
                # TODO: algos.unique1d should preserve DTA/TDA
                elif is_numeric_dtype(self.dtype):
                    # This is faster, because Index.unique() checks for uniqueness
                    # before calculating the unique values.
                    res = algos.unique1d(res_indexer)
                else:
                    result = self.take(indexer)
                    res = result.drop_duplicates()  # type: ignore[assignment]  # ty: ignore[invalid-assignment]
                return ensure_wrapped_if_datetimelike(res)  # type: ignore[no-untyped-call]

        res_values = self._intersection_via_get_indexer(other, sort=sort)
        res_values = _maybe_try_sort(res_values, sort)  # type: ignore[assignment]
        return res_values

    def _wrap_intersection_result(
        self, other: Index, result: Index | ArrayLike | MultiIndex
    ) -> Index:
        # We will override for MultiIndex to handle empty results
        return self._wrap_setop_result(other, result)

    @final
    def _intersection_via_get_indexer(
        self, other: Index | MultiIndex, sort: bool | None
    ) -> ArrayLike | MultiIndex:
        """
        Find the intersection of two Indexes using get_indexer.

        Returns
        -------
        np.ndarray or ExtensionArray or MultiIndex
            The returned array will be unique.
        """
        left_unique = self.unique()
        right_unique = other.unique()

        # even though we are unique, we need get_indexer_for for IntervalIndex
        indexer = left_unique.get_indexer_for(right_unique)

        mask = indexer != -1

        taker = indexer.take(mask.nonzero()[0])
        if sort is False:
            # sort bc we want the elements in the same order they are in self
            # unnecessary in the case with sort=None bc we will sort later
            taker = np.sort(taker)

        result: MultiIndex | ExtensionArray | np.ndarray
        if isinstance(left_unique, ABCMultiIndex):
            result = left_unique.take(taker)
        else:
            result = left_unique.take(taker)._values
        return result

    @final
    def difference(self, other: Axes, sort: bool | None = None) -> Index:
        """
        Return a new Index with elements of index not in `other`.

        This is the set difference of two Index objects.

        Parameters
        ----------
        other : Index or array-like
            Index object or an array-like object containing elements to be compared
            with the elements of the original Index.
        sort : bool or None, default None
            Whether to sort the resulting index. By default, the
            values are attempted to be sorted, but any TypeError from
            incomparable elements is caught by pandas.

            * None : Attempt to sort the result, but catch any TypeErrors
              from comparing incomparable elements.
            * False : Do not sort the result.
            * True : Sort the result (which may raise TypeError).

        Returns
        -------
        Index
            Returns a new Index object containing elements that are in the original
            Index but not in the `other` Index.

        See Also
        --------
        Index.symmetric_difference : Compute the symmetric difference of two Index
            objects.
        Index.intersection : Form the intersection of two Index objects.

        Examples
        --------
        >>> idx1 = pd.Index([2, 1, 3, 4])
        >>> idx2 = pd.Index([3, 4, 5, 6])
        >>> idx1.difference(idx2)
        Index([1, 2], dtype='int64')
        >>> idx1.difference(idx2, sort=False)
        Index([2, 1], dtype='int64')
        """
        self._validate_sort_keyword(sort)
        self._assert_can_do_setop(other)
        other, result_name = self._convert_can_do_setop(other)

        # Note: we do NOT call _dti_setop_align_tzs here, as there
        #  is no requirement that .difference be commutative, so it does
        #  not cast to object.

        if self.equals(other):
            # Note: we do not (yet) sort even if sort=None GH#24959
            return self[:0].rename(result_name)

        if len(other) == 0:
            # Note: we do not (yet) sort even if sort=None GH#24959
            result = self.unique().rename(result_name)
            if sort is True:
                return result.sort_values()
            return result

        if not self._should_compare(other):
            # Nothing matches -> difference is everything
            result = self.unique().rename(result_name)
            if sort is True:
                return result.sort_values()
            return result

        result = self._difference(other, sort=sort)
        return self._wrap_difference_result(other, result)

    def _difference(self, other: Index, sort: bool | None) -> Index:
        # overridden by RangeIndex
        this = self
        if isinstance(self, ABCCategoricalIndex) and self.hasnans and other.hasnans:
            this = this.dropna()
        other = other.unique()
        lookup = this
        if (
            this.dtype != other.dtype
            and isinstance(
                other,
                (ABCDatetimeIndex, ABCTimedeltaIndex, ABCPeriodIndex, ABCIntervalIndex),
            )
            # keep the deprecated date-object matching until GH#62158 is enforced
            and not (
                this.inferred_type == "date" and isinstance(other, ABCDatetimeIndex)
            )
        ):
            # Align dtypes first; otherwise get_indexer matches labels the way
            #  .loc does, so e.g. "2022-01" would match Period("2022-01") GH#58971
            dtype = this._find_common_type_compat(other)
            lookup = this.astype(dtype, copy=False)
            other = other.astype(dtype, copy=False)
        the_diff = this[other.get_indexer_for(lookup) == -1]
        the_diff = the_diff if this.is_unique else the_diff.unique()
        the_diff = cast("Index", _maybe_try_sort(the_diff, sort))
        return the_diff

    def _wrap_difference_result(
        self, other: Index, result: Index | ArrayLike | MultiIndex
    ) -> Index:
        # We will override for MultiIndex to handle empty results
        return self._wrap_setop_result(other, result)

    def symmetric_difference(
        self,
        other: Axes,
        result_name: abc.Hashable | None = None,
        sort: bool | None = None,
    ) -> Index:
        """
        Compute the symmetric difference of two Index objects.

        The result contains elements that are in either of the two Index
        objects but not in their intersection. This is the set-theoretic
        symmetric difference, analogous to the ``^`` operator on Python sets.

        Parameters
        ----------
        other : Index or array-like
            Index or an array-like object with elements to compute the symmetric
            difference with the original Index.
        result_name : str
            A string representing the name of the resulting Index, if desired.
        sort : bool or None, default None
            Whether to sort the resulting index. By default, the
            values are attempted to be sorted, but any TypeError from
            incomparable elements is caught by pandas.

            * None : Attempt to sort the result, but catch any TypeErrors
              from comparing incomparable elements.
            * False : Do not sort the result.
            * True : Sort the result (which may raise TypeError).

        Returns
        -------
        Index
            Returns a new Index object containing elements that appear in either the
            original Index or the `other` Index, but not both.

        See Also
        --------
        Index.difference : Return a new Index with elements of index not in other.
        Index.union : Form the union of two Index objects.
        Index.intersection : Form the intersection of two Index objects.

        Notes
        -----
        ``symmetric_difference`` contains elements that appear in either
        ``idx1`` or ``idx2`` but not both. Equivalent to the Index created by
        ``idx1.difference(idx2) | idx2.difference(idx1)`` with duplicates
        dropped.

        Examples
        --------
        >>> idx1 = pd.Index([1, 2, 3, 4])
        >>> idx2 = pd.Index([2, 3, 4, 5])
        >>> idx1.symmetric_difference(idx2)
        Index([1, 5], dtype='int64')
        """
        self._validate_sort_keyword(sort)
        self._assert_can_do_setop(other)
        other, result_name_update = self._convert_can_do_setop(other)
        if result_name is None:
            result_name = result_name_update

        if self.dtype != other.dtype:
            self, other = self._dti_setop_align_tzs(other, "symmetric_difference")

        if not self._should_compare(other):
            return self.union(other, sort=sort).rename(result_name)

        elif self.dtype != other.dtype:
            dtype = self._find_common_type_compat(other)
            this = self.astype(dtype, copy=False)
            that = other.astype(dtype, copy=False)
            return this.symmetric_difference(that, result_name, sort=sort)

        this = self.unique()
        other = other.unique()
        indexer = this.get_indexer_for(other)

        # {this} minus {other}
        common_indexer = indexer.take((indexer != -1).nonzero()[0])
        left_indexer = np.setdiff1d(
            np.arange(this.size), common_indexer, assume_unique=True
        )
        left_diff = this.take(left_indexer)

        # {other} minus {this}
        right_indexer = (indexer == -1).nonzero()[0]
        right_diff = other.take(right_indexer)

        res_values = left_diff.append(right_diff)
        result = _maybe_try_sort(res_values, sort)

        if not self._is_multi:
            return Index(result, name=result_name, dtype=res_values.dtype)
        else:
            left_diff = cast("MultiIndex", left_diff)
            if len(result) == 0:
                # result might be an Index, if other was an Index
                return left_diff.remove_unused_levels().set_names(result_name)
            if not isinstance(result, ABCMultiIndex):
                # other held non-tuple labels, so the result is flat, as in union;
                #  per-level names do not apply to it
                name = None if is_list_like(result_name) else result_name
                return Index(result, name=name)
            return result.set_names(result_name)

    @final
    def _assert_can_do_setop(self, other: Axes) -> bool:
        if not is_list_like(other):
            raise TypeError("Input must be Index or array-like")
        return True

    def _convert_can_do_setop(self, other: Axes) -> tuple[Index, Hashable]:
        if not isinstance(other, Index):
            other = Index(other, name=self.name)
            result_name = self.name
        else:
            result_name = get_op_result_name(self, other)  # type: ignore[no-untyped-call]
        return other, result_name  # ty: ignore[unsound-return]

    # --------------------------------------------------------------------
    # Indexing Methods

    def get_loc(self, key: Hashable) -> int | slice | npt.NDArray[np.bool_]:
        """
        Get integer location, slice or boolean mask for requested label.

        The return type depends on the characteristics of the index: an
        integer for a unique index, a slice for a monotonic index with
        duplicate entries, or a boolean mask for a non-monotonic index
        with duplicates.

        Parameters
        ----------
        key : label
            The key to check its location if it is present in the index.

        Returns
        -------
        int if unique index, slice if monotonic index, else mask
            Integer location, slice or boolean mask.

        See Also
        --------
        Index.get_slice_bound : Calculate slice bound that corresponds to
            given label.
        Index.get_indexer : Computes indexer and mask for new index given
            the current index.
        Index.get_non_unique : Returns indexer and masks for new index given
            the current index.
        Index.get_indexer_for : Returns an indexer even when non-unique.

        Examples
        --------
        >>> unique_index = pd.Index(list("abc"))
        >>> unique_index.get_loc("b")
        1

        >>> monotonic_index = pd.Index(list("abbc"))
        >>> monotonic_index.get_loc("b")
        slice(1, 3, None)

        >>> non_monotonic_index = pd.Index(list("abcb"))
        >>> non_monotonic_index.get_loc("b")
        array([False,  True, False,  True])
        """
        casted_key = self._maybe_cast_indexer(key)
        try:
            return self._engine.get_loc(casted_key)
        except KeyError as err:
            if isinstance(casted_key, slice) or (
                isinstance(casted_key, abc.Iterable)
                # GH#71835 exclude 0-dim scalars that define __iter__, e.g. pint
                and is_list_like(casted_key)
                and any(isinstance(x, slice) for x in casted_key)
            ):
                raise InvalidIndexError(key) from err
            raise KeyError(key) from err
        except TypeError:
            # If we have a listlike key, _check_indexing_error will raise
            #  InvalidIndexError. Otherwise we fall through and re-raise
            #  the TypeError.
            self._check_indexing_error(key)
            raise

    @final
    def get_indexer(
        self,
        target: Axes,
        method: ReindexMethod | None = None,
        limit: int | None = None,
        tolerance: Any = None,
    ) -> npt.NDArray[np.intp]:
        """
        Compute indexer and mask for new index given the current index.

        The indexer should be then used as an input to ndarray.take to align the
        current data to the new index.

        Parameters
        ----------
        target : Index
            An iterable containing the values to be used for computing indexer.
        method : {None, 'pad'/'ffill', 'backfill'/'bfill', 'nearest'}, optional
            * default: exact matches only.
            * pad / ffill: find the PREVIOUS index value if no exact match.
            * backfill / bfill: use NEXT index value if no exact match
            * nearest: use the NEAREST index value if no exact match. Tied
              distances are broken by preferring the larger index value.
        limit : int, optional
            Maximum number of consecutive labels in ``target`` to match for
            inexact matches.
        tolerance : optional
            Maximum distance between original and new labels for inexact
            matches. The values of the index at the matching locations must
            satisfy the equation ``abs(index[indexer] - target) <= tolerance``.

            Tolerance may be a scalar value, which applies the same tolerance
            to all values, or list-like, which applies variable tolerance per
            element. List-like includes list, tuple, array, Series, and must be
            the same size as the index and its dtype must exactly match the
            index's type.

        Returns
        -------
        np.ndarray[np.intp]
            Integers from 0 to n - 1 indicating that the index at these
            positions matches the corresponding target values. Missing values
            in the target are marked by -1.

        See Also
        --------
        Index.get_indexer_for : Returns an indexer even when non-unique.
        Index.get_non_unique : Returns indexer and masks for new index given
            the current index.

        Notes
        -----
        Returns -1 for unmatched values, for further explanation see the
        example below.

        Examples
        --------
        >>> index = pd.Index(["c", "a", "b"])
        >>> index.get_indexer(["a", "b", "x"])
        array([ 1,  2, -1])

        Notice that the return value is an array of locations in ``index``
        and ``x`` is marked by -1, as it is not in ``index``.
        """
        method = clean_reindex_fill_method(method)
        orig_target = target
        target = self._maybe_cast_listlike_indexer(target)

        self._check_indexing_method(method, limit, tolerance)

        if not self._index_as_unique:
            raise InvalidIndexError(self._requires_unique_msg)

        if len(target) == 0:
            return np.array([], dtype=np.intp)

        if not self._should_compare(target) and not self._should_partial_index(target):
            # IntervalIndex get special treatment bc numeric scalars can be
            #  matched to Interval scalars
            return self._get_indexer_non_comparable(target, method=method, unique=True)

        if isinstance(self.dtype, CategoricalDtype):
            # _maybe_cast_listlike_indexer ensures target has our dtype
            #  (could improve perf by doing _should_compare check earlier?)
            assert self.dtype == target.dtype
            target = cast("CategoricalIndex", target)

            indexer = self._engine.get_indexer(target.codes)
            if self.hasnans and target.hasnans:
                # After _maybe_cast_listlike_indexer, target elements which do not
                # belong to some category are changed to NaNs
                # Mask to track actual NaN values compared to inserted NaN values
                # GH#45361
                target_nans = isna(orig_target)
                loc = self.get_loc(np.nan)
                mask = target.isna()
                indexer[target_nans] = loc  # type: ignore[assignment]  # ty: ignore[invalid-assignment]
                indexer[mask & ~target_nans] = -1  # ty: ignore[deprecated]
            return indexer

        if isinstance(target.dtype, CategoricalDtype):
            # potential fastpath
            # get an indexer for unique categories then propagate to codes via take_nd
            # get_indexer instead of _get_indexer needed for MultiIndex cases
            #  e.g. test_append_different_columns_types
            target = cast("CategoricalIndex", target)
            categories_indexer = self.get_indexer(target.categories)

            indexer = algos.take_nd(categories_indexer, target.codes, fill_value=-1)

            if (not self._is_multi and self.hasnans) and target.hasnans:
                # Exclude MultiIndex because hasnans raises NotImplementedError
                # we should only get here if we are unique, so loc is an integer
                # GH#41934
                loc = self.get_loc(np.nan)
                mask = target.isna()
                indexer[mask] = loc  # type: ignore[assignment]

            return ensure_platform_int(indexer)

        pself, ptarget = self._maybe_downcast_for_indexing(target)
        if pself is not self or ptarget is not target:
            return pself.get_indexer(
                ptarget, method=method, limit=limit, tolerance=tolerance
            )

        if self.dtype == target.dtype and self.equals(target):
            # Only call equals if we have same dtype to avoid inference/casting
            return np.arange(len(target), dtype=np.intp)

        if self.dtype != target.dtype and not self._should_partial_index(target):
            # _should_partial_index e.g. IntervalIndex with numeric scalars
            #  that can be matched to Interval scalars.
            dtype = self._find_common_type_compat(target)

            this = self.astype(dtype, copy=False)
            target = target.astype(dtype, copy=False)
            return this._get_indexer(
                target, method=method, limit=limit, tolerance=tolerance
            )

        return self._get_indexer(target, method, limit, tolerance)

    def _get_indexer(
        self,
        target: Index,
        method: str_t | None = None,
        limit: int | None = None,
        tolerance: Any = None,
    ) -> npt.NDArray[np.intp]:
        if tolerance is not None:
            tolerance = self._convert_tolerance(tolerance, target)

        if method in ["pad", "backfill"]:
            indexer = self._get_fill_indexer(target, method, limit, tolerance)
        elif method == "nearest":
            indexer = self._get_nearest_indexer(target, limit, tolerance)
        else:
            if target._is_multi and self._is_multi:
                engine = self._engine
                # error: Item "IndexEngine" of "Union[IndexEngine, ExtensionEngine]"
                # has no attribute "_extract_level_codes"
                tgt_values = engine._extract_level_codes(  # type: ignore[union-attr]  # ty: ignore[missing-attribute]
                    target
                )
            else:
                tgt_values = target._get_engine_target()

            indexer = self._engine.get_indexer(tgt_values)  # ty: ignore[invalid-argument-type]

        if method is not None and target._can_hold_na and not target._is_multi:
            # GH#32572 NaT/NaN in the target should not be matched
            #  by pad/backfill/nearest
            na_mask = target._isnan
            if na_mask.any():
                indexer[na_mask] = -1

        return ensure_platform_int(indexer)

    @final
    def _should_partial_index(self, target: Index) -> bool:
        """
        Should we attempt partial-matching indexing?
        """
        if isinstance(self.dtype, IntervalDtype):
            if isinstance(target.dtype, IntervalDtype):
                return False
            # "Index" has no attribute "left"
            return self.left._should_compare(target)  # type: ignore[attr-defined]  # ty: ignore[missing-attribute, unsound-return]
        return False

    @final
    def _check_indexing_method(
        self,
        method: str_t | None,
        limit: int | None = None,
        tolerance: Any = None,
    ) -> None:
        """
        Raise if we have a get_indexer `method` that is not supported or valid.
        """
        if method not in [None, "bfill", "backfill", "pad", "ffill", "nearest"]:
            # in practice the clean_reindex_fill_method call would raise
            #  before we get here
            raise ValueError("Invalid fill method")  # pragma: no cover

        if self._is_multi:
            if method == "nearest":
                raise NotImplementedError(
                    "method='nearest' not implemented yet "
                    "for MultiIndex; see GitHub issue 9365"
                )
            if method in ("pad", "backfill"):
                if tolerance is not None:
                    raise NotImplementedError(
                        "tolerance not implemented yet for MultiIndex"
                    )

        if isinstance(self.dtype, (IntervalDtype, CategoricalDtype)):
            # GH#37871 for now this is only for IntervalIndex and CategoricalIndex
            if method is not None:
                raise NotImplementedError(
                    f"method {method} not yet implemented for {type(self).__name__}"
                )

        if method is None:
            if tolerance is not None:
                raise ValueError(
                    "tolerance argument only valid if doing pad, "
                    "backfill or nearest reindexing"
                )
            if limit is not None:
                raise ValueError(
                    "limit argument only valid if doing pad, "
                    "backfill or nearest reindexing"
                )

    def _convert_tolerance(
        self, tolerance: Any, target: np.ndarray | Index
    ) -> np.ndarray:
        # override this method on subclasses
        tolerance = np.asarray(tolerance)
        if target.size != tolerance.size and tolerance.size > 1:
            raise ValueError("list-like tolerance size must match target index size")
        elif is_numeric_dtype(self) and not np.issubdtype(tolerance.dtype, np.number):
            if tolerance.ndim > 0:
                raise ValueError(
                    f"tolerance argument for {type(self).__name__} with dtype "
                    f"{self.dtype} must contain numeric elements if it is list type"
                )

            raise ValueError(
                f"tolerance argument for {type(self).__name__} with dtype {self.dtype} "
                f"must be numeric if it is a scalar: {tolerance!r}"
            )
        return tolerance

    @final
    def _get_fill_indexer(
        self,
        target: Index,
        method: str_t,
        limit: int | None = None,
        tolerance: Any = None,
    ) -> npt.NDArray[np.intp]:
        if self._is_multi:
            if not (self.is_monotonic_increasing or self.is_monotonic_decreasing):
                raise ValueError("index must be monotonic increasing or decreasing")
            encoded = self.append(target)._engine.values  # type: ignore[union-attr]  # ty: ignore[missing-attribute]
            self_encoded = Index(encoded[: len(self)], copy=False)
            target_encoded = Index(encoded[len(self) :], copy=False)
            return self_encoded._get_fill_indexer(
                target_encoded, method, limit, tolerance
            )

        if self.is_monotonic_increasing and target.is_monotonic_increasing:
            target_values = target._get_engine_target()
            own_values = self._get_engine_target()
            if not isinstance(target_values, np.ndarray) or not isinstance(
                own_values, np.ndarray
            ):
                raise NotImplementedError

            if method == "pad":
                indexer = libalgos.pad(own_values, target_values, limit=limit)
            else:
                # i.e. "backfill"
                indexer = libalgos.backfill(own_values, target_values, limit=limit)
        else:
            indexer = self._get_fill_indexer_searchsorted(target, method, limit)
        if tolerance is not None and len(self):
            indexer = self._filter_indexer_tolerance(target, indexer, tolerance)
        return indexer

    @final
    def _get_fill_indexer_searchsorted(
        self, target: Index, method: str_t, limit: int | None = None
    ) -> npt.NDArray[np.intp]:
        """
        Fallback pad/backfill get_indexer that works for monotonic decreasing
        indexes and non-monotonic targets.
        """
        if limit is not None:
            raise ValueError(
                f"limit argument for {method!r} method only well-defined "
                "if index and target are monotonic"
            )

        side: Literal["left", "right"] = "left" if method == "pad" else "right"

        # find exact matches first (this simplifies the algorithm)
        indexer = self.get_indexer(target)
        nonexact = indexer == -1
        indexer[nonexact] = self._searchsorted_monotonic(target[nonexact], side)
        if side == "left":
            # searchsorted returns "indices into a sorted array such that,
            # if the corresponding elements in v were inserted before the
            # indices, the order of a would be preserved".
            # Thus, we need to subtract 1 to find values to the left.
            indexer[nonexact] -= 1
            # This also mapped not found values (values of 0 from
            # np.searchsorted) to -1, which conveniently is also our
            # sentinel for missing values
        else:
            # Mark indices to the right of the largest value as not found
            indexer[indexer == len(self)] = -1
        return indexer

    @final
    def _get_nearest_indexer(
        self, target: Index, limit: int | None, tolerance: Any
    ) -> npt.NDArray[np.intp]:
        """
        Get the indexer for the nearest index labels; requires an index with
        values that can be subtracted from each other (e.g., not strings or
        tuples).
        """
        if not len(self):
            return self._get_fill_indexer(target, "pad")

        left_indexer = self.get_indexer(target, "pad", limit=limit)
        right_indexer = self.get_indexer(target, "backfill", limit=limit)

        left_distances = self._difference_compat(target, left_indexer)
        right_distances = self._difference_compat(target, right_indexer)

        op = operator.lt if self.is_monotonic_increasing else operator.le
        indexer = np.where(
            # error: Argument 1&2 has incompatible type "Union[ExtensionArray,
            # ndarray[Any, Any]]"; expected "Union[SupportsDunderLE,
            # SupportsDunderGE, SupportsDunderGT, SupportsDunderLT]"
            op(left_distances, right_distances)  # type: ignore[arg-type]  # ty: ignore[no-matching-overload]
            | (right_indexer == -1),
            left_indexer,
            right_indexer,
        )
        if tolerance is not None:
            indexer = self._filter_indexer_tolerance(target, indexer, tolerance)
        return indexer

    @final
    def _filter_indexer_tolerance(
        self,
        target: Index,
        indexer: npt.NDArray[np.intp],
        tolerance: Any,
    ) -> npt.NDArray[np.intp]:
        distance = self._difference_compat(target, indexer)

        return np.where(distance <= tolerance, indexer, -1)

    @final
    def _difference_compat(
        self, target: Index, indexer: npt.NDArray[np.intp]
    ) -> ArrayLike:
        # Compatibility for PeriodArray, for which __sub__ returns an ndarray[object]
        #  of DateOffset objects, which do not support __abs__ (and would be slow
        #  if they did)

        if isinstance(self.dtype, PeriodDtype):
            # Note: we only get here with matching dtypes
            own_values = cast("PeriodArray", self._data)._ndarray
            target_values = cast("PeriodArray", target._data)._ndarray
            diff = own_values[indexer] - target_values
        else:
            # error: Unsupported left operand type for - ("ExtensionArray")
            diff = self._values[indexer] - target._values  # type: ignore[operator]  # ty: ignore[unsupported-operator]
        return abs(diff)

    # --------------------------------------------------------------------
    # Indexer Conversion Methods

    @final
    def _validate_positional_slice(self, key: slice) -> None:
        """
        For positional indexing, a slice must have either int or None
        for each of start, stop, and step.
        """
        self._validate_indexer("positional", key.start, "iloc")
        self._validate_indexer("positional", key.stop, "iloc")
        self._validate_indexer("positional", key.step, "iloc")

    def _convert_slice_indexer(
        self, key: slice, kind: Literal["loc", "getitem"]
    ) -> slice:
        """
        Convert a slice indexer.

        By definition, these are labels unless 'iloc' is passed in.
        Floats are not allowed as the start, step, or stop of the slice.

        Parameters
        ----------
        key : label of the slice bound
        kind : {'loc', 'getitem'}
        """

        # TODO(GH#50617): once Series.__[gs]etitem__ is removed we should be able
        #  to simplify this.
        if kind == "getitem":
            # called from the getitem slicers, validate that we are in fact integers
            if is_valid_positional_slice(key):
                # In this case the _validate_indexer checks below are redundant
                return key
            elif self.dtype.kind in "iu":
                # Note: these checks are redundant if we know is_index_slice
                self._validate_indexer("slice", key.start, "getitem")
                self._validate_indexer("slice", key.stop, "getitem")
                self._validate_indexer("slice", key.step, "getitem")
                return key

        if com.is_null_slice(key):
            return key
        return self.slice_indexer(key.start, key.stop, key.step)

    @final
    def _raise_invalid_indexer(
        self,
        form: Literal["slice", "positional"],
        key: object,
        reraise: lib.NoDefault | Exception | None = lib.no_default,
    ) -> None:
        """
        Raise consistent invalid indexer message.
        """
        msg = (
            f"cannot do {form} indexing on {type(self).__name__} with these "
            f"indexers [{key}] of type {type(key).__name__}"
        )
        if reraise is not lib.no_default:
            raise TypeError(msg) from reraise
        raise TypeError(msg)

    # --------------------------------------------------------------------
    # Reindex Methods

    @final
    def _validate_can_reindex(self, indexer: np.ndarray) -> None:
        """
        Check if we are allowing reindexing with this particular indexer.

        Parameters
        ----------
        indexer : an integer ndarray

        Raises
        ------
        ValueError if its a duplicate axis
        """
        # trying to reindex on an axis with duplicates
        if not self._index_as_unique and len(indexer):
            raise ValueError("cannot reindex on an axis with duplicate labels")

    def reindex(
        self,
        target: Axes,
        method: ReindexMethod | None = None,
        level: Level | None = None,
        limit: int | None = None,
        tolerance: float | None = None,
    ) -> tuple[Index, npt.NDArray[np.intp] | None]:
        """
        Create index with target's values.

        Optionally provides an indexer that maps the new labels back to the
        original positions, and supports filling methods for non-exact matches.

        Parameters
        ----------
        target : an iterable
            An iterable containing the values to be used for creating the new index.
        method : {None, 'pad'/'ffill', 'backfill'/'bfill', 'nearest'}, optional
            * default: exact matches only.
            * pad / ffill: find the PREVIOUS index value if no exact match.
            * backfill / bfill: use NEXT index value if no exact match
            * nearest: use the NEAREST index value if no exact match. Tied
              distances are broken by preferring the larger index value.
        level : int, optional
            Level of multiindex.
        limit : int, optional
            Maximum number of consecutive labels in ``target`` to match for
            inexact matches.
        tolerance : int, float, or list-like, optional
            Maximum distance between original and new labels for inexact
            matches. The values of the index at the matching locations must
            satisfy the equation ``abs(index[indexer] - target) <= tolerance``.

            Tolerance may be a scalar value, which applies the same tolerance
            to all values, or list-like, which applies variable tolerance per
            element. List-like includes list, tuple, array, Series, and must be
            the same size as the index and its dtype must exactly match the
            index's type.

        Returns
        -------
        new_index : pd.Index
            Resulting index.
        indexer : np.ndarray[np.intp] or None
            Indices of output values in original index.

        Raises
        ------
        TypeError
            If ``method`` passed along with ``level``.
        ValueError
            If non-unique multi-index
        ValueError
            If non-unique index and ``method`` or ``limit`` passed.

        See Also
        --------
        Series.reindex : Conform Series to new index with optional filling logic.
        DataFrame.reindex : Conform DataFrame to new index with optional filling logic.

        Examples
        --------
        >>> idx = pd.Index(["car", "bike", "train", "tractor"])
        >>> idx
        Index(['car', 'bike', 'train', 'tractor'], dtype='str')
        >>> idx.reindex(["car", "bike"])
        (Index(['car', 'bike'], dtype='str'), array([0, 1]))
        """
        # GH6552: preserve names when reindexing to non-named target
        # (i.e. neither Index nor Series).
        preserve_names = not hasattr(target, "name")

        # GH7774: preserve dtype/tz if target is empty and not an Index.
        if is_iterator(target):
            target = list(target)

        if not isinstance(target, Index) and len(target) == 0:
            if level is not None and self._is_multi:
                idx = self.levels[level]  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
            else:
                idx = self
            target = idx[:0]
        else:
            # MultiIndex.reindex already tupleizes equal-length tuples
            target = ensure_index(
                target, tupleize_list=False if self._is_multi else None
            )

        if level is not None and (
            isinstance(self, ABCMultiIndex) or isinstance(target, ABCMultiIndex)
        ):
            if method is not None:
                raise TypeError("Fill method not supported if level passed")

            # TODO: tests where passing `keep_order=not self._is_multi`
            #  makes a difference for non-MultiIndex case
            target, indexer, _ = self._join_level(
                target,  # type: ignore[arg-type]
                level,
                how="right",
                keep_order=not self._is_multi,
            )

        elif self.equals(target):
            indexer = None
        elif self._index_as_unique:
            indexer = self.get_indexer(
                target, method=method, limit=limit, tolerance=tolerance
            )
        elif self._is_multi:
            raise ValueError("cannot handle a non-unique multi-index!")
        elif not self.is_unique:
            # GH#42568
            raise ValueError("cannot reindex on an axis with duplicate labels")
        else:
            indexer, _ = self.get_indexer_non_unique(target)

        target = self._wrap_reindex_result(target, indexer, preserve_names)  # type: ignore[arg-type]
        return target, indexer

    def _wrap_reindex_result(
        self, target: Index, indexer: npt.NDArray[np.intp] | None, preserve_names: bool
    ) -> Index:
        target = self._maybe_preserve_names(target, preserve_names)
        return target

    def _maybe_preserve_names(self, target: IndexT, preserve_names: bool) -> IndexT:
        if preserve_names and target.nlevels == 1 and target.name != self.name:
            target = target.copy(deep=False)
            target.name = self.name
        return target

    @final
    def _reindex_non_unique(
        self, target: Index
    ) -> tuple[Index, npt.NDArray[np.intp], npt.NDArray[np.intp] | None]:
        """
        Create a new index with target's values (move/add/delete values as
        necessary) use with non-unique Index and a possibly non-unique target.

        Parameters
        ----------
        target : an iterable

        Returns
        -------
        new_index : pd.Index
            Resulting index.
        indexer : np.ndarray[np.intp]
            Indices of output values in original index.
        new_indexer : np.ndarray[np.intp] or None

        """
        target = ensure_index(target)
        if len(target) == 0:
            # GH#13691
            return self[:0], np.array([], dtype=np.intp), None

        indexer, missing = self.get_indexer_non_unique(target)
        check = indexer != -1
        new_labels: Index | np.ndarray = self.take(indexer[check])
        new_indexer = None

        if len(missing):
            length = np.arange(len(indexer), dtype=np.intp)

            missing = ensure_platform_int(missing)
            missing_labels = target.take(missing)
            missing_indexer = length[~check]
            cur_labels = self.take(indexer[check]).values
            cur_indexer = length[check]

            # Index constructor below will do inference
            new_labels = np.empty((len(indexer),), dtype=object)
            new_labels[cur_indexer] = cur_labels
            new_labels[missing_indexer] = missing_labels

            # GH#38906
            if not len(self):
                new_indexer = np.arange(0, dtype=np.intp)

            # a unique indexer
            elif target.is_unique:
                # see GH5553, make sure we use the right indexer
                new_indexer = np.arange(len(indexer), dtype=np.intp)
                new_indexer[cur_indexer] = np.arange(len(cur_labels))
                new_indexer[missing_indexer] = -1

            # we have a non_unique selector, need to use the original
            # indexer here
            else:
                # need to retake to have the same size as the indexer
                indexer[~check] = -1

                # reset the new indexer to account for the new size
                new_indexer = np.arange(len(self.take(indexer)), dtype=np.intp)
                new_indexer[~check] = -1

        if not isinstance(self, ABCMultiIndex):
            new_index = Index(new_labels, name=self.name, copy=False)
        else:
            try:
                new_index = type(self).from_tuples(new_labels, names=self.names)
            except ValueError:
                # missing labels are tuples of a different length, GH#50293
                new_index = Index(new_labels, copy=False)
        return new_index, indexer, new_indexer

    # --------------------------------------------------------------------
    # Join Methods

    @overload
    def join(
        self,
        other: Index,
        *,
        how: JoinHow = ...,
        level: Level = ...,
        return_indexers: Literal[True],
        sort: bool = ...,
    ) -> tuple[Index, npt.NDArray[np.intp] | None, npt.NDArray[np.intp] | None]: ...

    @overload
    def join(
        self,
        other: Index,
        *,
        how: JoinHow = ...,
        level: Level = ...,
        return_indexers: Literal[False] = ...,
        sort: bool = ...,
    ) -> Index: ...

    @overload
    def join(
        self,
        other: Index,
        *,
        how: JoinHow = ...,
        level: Level = ...,
        return_indexers: bool = ...,
        sort: bool = ...,
    ) -> (
        Index | tuple[Index, npt.NDArray[np.intp] | None, npt.NDArray[np.intp] | None]
    ): ...

    @final
    @_maybe_return_indexers
    def join(
        self,
        other: Index,
        *,
        how: JoinHow = "left",
        level: Level | None = None,
        return_indexers: bool = False,
        sort: bool = False,
    ) -> Index | tuple[Index, npt.NDArray[np.intp] | None, npt.NDArray[np.intp] | None]:
        """
        Compute join_index and indexers to conform data structures to the new index.

        This method computes the result of a join between two Index objects
        using the specified join type, and optionally returns integer indexers
        that map each original index to the new joined index.

        Parameters
        ----------
        other : Index
            The other index on which join is performed.
        how : {'left', 'right', 'inner', 'outer'}
        level : int or level name, default None
            It is either the integer position or the name of the level.
        return_indexers : bool, default False
            Whether to return the indexers or not for both the index objects.
        sort : bool, default False
            Sort the join keys lexicographically in the result Index. If False,
            the order of the join keys depends on the join type (how keyword).

        Returns
        -------
        join_index : Index
            The new index.
        left_indexer : np.ndarray[np.intp] or None
            Only returned if ``return_indexers=True``. Positions in the calling
            index of each element of ``join_index``, with -1 where there is no
            match. May be None, meaning no reindexing is needed: ``join_index``
            matches the calling index position by position.
        right_indexer : np.ndarray[np.intp] or None
            Only returned if ``return_indexers=True``. Same as ``left_indexer``,
            for ``other``.

        See Also
        --------
        DataFrame.join : Join columns with `other` DataFrame either on index
            or on a key.
        DataFrame.merge : Merge DataFrame or named Series objects with a
            database-style join.

        Examples
        --------
        >>> idx1 = pd.Index([1, 2, 3])
        >>> idx2 = pd.Index([4, 5, 6])
        >>> idx1.join(idx2, how="outer")
        Index([1, 2, 3, 4, 5, 6], dtype='int64')
        >>> idx1.join(other=idx2, how="outer", return_indexers=True)
        (Index([1, 2, 3, 4, 5, 6], dtype='int64'),
        array([ 0,  1,  2, -1, -1, -1]), array([-1, -1, -1,  0,  1,  2]))

        An indexer is None when that side needs no reindexing:

        >>> idx1.join(idx2, how="left", return_indexers=True)
        (Index([1, 2, 3], dtype='int64'), None, array([-1, -1, -1]))
        """
        if not isinstance(other, Index):
            warnings.warn(
                f"Passing {type(other).__name__} to {type(self).__name__}.join "
                "is deprecated and will raise in a future version. "
                "Pass an Index instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )

        other = ensure_index(other, tupleize_list=False)
        sort = sort or how == "outer"

        if isinstance(self, ABCDatetimeIndex) and isinstance(other, ABCDatetimeIndex):
            if (self.tz is None) ^ (other.tz is None):
                # Raise instead of casting to object below.
                raise TypeError("Cannot join tz-naive with tz-aware DatetimeIndex")

        if not self._is_multi and not other._is_multi:
            # We have specific handling for MultiIndex below
            pself, pother = self._maybe_downcast_for_indexing(other)
            if pself is not self or pother is not other:
                return pself.join(
                    pother, how=how, level=level, return_indexers=True, sort=sort
                )

        # try to figure out the join level
        # GH3662
        if level is None and (self._is_multi or other._is_multi):
            # have the same levels/names so a simple join
            if self.names == other.names:
                pass
            else:
                return self._join_multi(other, how=how)

        # join on the level
        if level is not None and (self._is_multi or other._is_multi):
            return self._join_level(other, level, how=how)

        if len(self) == 0 or len(other) == 0:
            try:
                return self._join_empty(other, how, sort)
            except TypeError:
                # object dtype; non-comparable objects
                pass

        if self.dtype != other.dtype:
            dtype = self._find_common_type_compat(other)
            this = self.astype(dtype, copy=False)
            that = other.astype(dtype, copy=False)
            join_index, lidx, ridx = this.join(that, how=how, return_indexers=True)
            # left/right joins keep the dtype of the side the values come from
            if how == "left":
                join_index = self if lidx is None else self.take(lidx)
            elif how == "right":
                join_index = other if ridx is None else other.take(ridx)
            return join_index, lidx, ridx
        elif (
            isinstance(self, ABCCategoricalIndex)
            and isinstance(other, ABCCategoricalIndex)
            and not self.ordered  # ty: ignore[truthiness-test-of-none-union]
            and not self.categories.equals(other.categories)
        ):
            # dtypes are "equal" but categories are in different order
            other = Index(other._values.reorder_categories(self.categories), copy=False)

        _validate_join_method(how)

        if (
            self.is_monotonic_increasing
            and other.is_monotonic_increasing
            and (self.is_unique or other.is_unique)
        ):
            if self._can_use_libjoin and other._can_use_libjoin:
                if self.equals(other):
                    ret_index = other if how == "right" else self
                    return ret_index, None, None
                try:
                    return self._join_monotonic(other, how=how)
                except TypeError:
                    # object dtype; non-comparable objects
                    pass
            elif isinstance(self, ABCRangeIndex):
                # RangeIndex._join_monotonic doesn't use libjoin;
                #  it uses pure-Python range operations.
                try:
                    return self._join_monotonic(other, how=how)
                except (TypeError, NotImplementedError):
                    pass

        if (
            self.equals(other)
            and (self.is_unique or other.is_unique)
            and (not sort or self.is_monotonic_increasing)
        ):
            ret_index = other if how == "right" else self
            return ret_index, None, None

        if not self.is_unique or not other.is_unique:
            return self._join_non_unique(other, how=how, sort=sort)

        return self._join_via_get_indexer(other, how, sort)

    def _join_empty(
        self, other: Index, how: JoinHow, sort: bool
    ) -> tuple[Index, npt.NDArray[np.intp] | None, npt.NDArray[np.intp] | None]:
        assert len(self) == 0 or len(other) == 0
        _validate_join_method(how)

        lidx: np.ndarray | None
        ridx: np.ndarray | None

        if len(other):
            how = cast("JoinHow", {"left": "right", "right": "left"}.get(how, how))
            join_index, ridx, lidx = other._join_empty(self, how, sort)
        elif how in ["left", "outer"]:
            if sort and not self.is_monotonic_increasing:
                lidx = self.argsort()
                join_index = self.take(lidx)
            else:
                lidx = None
                join_index = self._view()
            ridx = np.broadcast_to(np.intp(-1), len(join_index))
        else:
            join_index = other._view()
            lidx = np.array([], dtype=np.intp)
            ridx = None
        return join_index, lidx, ridx

    @final
    def _join_via_get_indexer(
        self, other: Index, how: JoinHow, sort: bool
    ) -> tuple[Index, npt.NDArray[np.intp] | None, npt.NDArray[np.intp] | None]:
        # Fallback if we do not have any fastpaths available based on
        #  uniqueness/monotonicity

        # Note: at this point we have checked matching dtypes
        lindexer: npt.NDArray[np.intp] | None
        rindexer: npt.NDArray[np.intp] | None

        if how == "left":
            if sort:
                join_index, lindexer = self.sort_values(return_indexer=True)
                rindexer = other.get_indexer_for(join_index)
                return join_index, lindexer, rindexer
            else:
                join_index = self
        elif how == "right":
            if sort:
                join_index, rindexer = other.sort_values(return_indexer=True)
                lindexer = self.get_indexer_for(join_index)
                return join_index, lindexer, rindexer
            else:
                join_index = other
        elif how == "inner":
            join_index = self.intersection(other, sort=sort)
        elif how == "outer":  # ty: ignore[redundant-condition-strict]
            try:
                join_index = self.union(other, sort=sort)
            except TypeError:
                join_index = self.union(other)
                try:
                    join_index = _maybe_try_sort(join_index, sort)  # type: ignore[assignment]
                except TypeError:
                    pass

        names = other.names if how == "right" else self.names
        if join_index.names != names:  # ty: ignore[missing-union-attribute]
            join_index = join_index.set_names(names)  # ty: ignore[missing-union-attribute]

        if join_index is self:
            lindexer = None
        else:
            lindexer = self.get_indexer_for(join_index)
        if join_index is other:
            rindexer = None
        else:
            rindexer = other.get_indexer_for(join_index)
        return join_index, lindexer, rindexer  # ty: ignore[invalid-explicit-return]

    @final
    def _join_multi(
        self, other: Index, how: JoinHow
    ) -> tuple[Index, npt.NDArray[np.intp] | None, npt.NDArray[np.intp] | None]:
        from pandas.core.indexes.multi import MultiIndex
        from pandas.core.reshape.merge import restore_dropped_levels_multijoin

        # figure out join names
        self_names_list = list(self.names)
        other_names_list = list(other.names)
        self_names_order = self_names_list.index
        other_names_order = other_names_list.index
        self_names = set(self_names_list)
        other_names = set(other_names_list)
        overlap = self_names & other_names

        # need at least 1 in common
        if not overlap:
            raise ValueError("cannot join with no overlapping index names")

        if isinstance(self, MultiIndex) and isinstance(other, MultiIndex):
            # Drop the non-matching levels from left and right respectively
            ldrop_names = sorted(self_names - overlap, key=self_names_order)
            rdrop_names = sorted(other_names - overlap, key=other_names_order)

            # if only the order differs
            if not len(ldrop_names + rdrop_names):
                self_jnlevels = self
                other_jnlevels = other.reorder_levels(self.names)
            else:
                self_jnlevels = self.droplevel(ldrop_names)  # type: ignore[assignment]
                other_jnlevels = other.droplevel(rdrop_names)  # type: ignore[assignment]

            # Join left and right
            # Join on same leveled multi-index frames is supported
            join_idx, lidx, ridx = self_jnlevels.join(
                other_jnlevels, how=how, return_indexers=True
            )

            # Restore the dropped levels
            # Returned index level order is
            # common levels, ldrop_names, rdrop_names
            dropped_names = ldrop_names + rdrop_names

            # error: Argument 5/6 to "restore_dropped_levels_multijoin" has
            # incompatible type "Optional[ndarray[Any, dtype[signedinteger[Any
            # ]]]]"; expected "ndarray[Any, dtype[signedinteger[Any]]]"
            levels, codes, names = restore_dropped_levels_multijoin(
                self,
                other,
                dropped_names,
                join_idx,
                lidx,  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]
                ridx,  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]
            )

            # Re-create the multi-index
            multi_join_idx = MultiIndex(
                levels=levels, codes=codes, names=names, verify_integrity=False
            )

            multi_join_idx = multi_join_idx.remove_unused_levels()

            # maintain the order of the index levels
            if how == "right":
                level_order = other_names_list + ldrop_names
            else:
                level_order = self_names_list + rdrop_names
            multi_join_idx = multi_join_idx.reorder_levels(level_order)

            return multi_join_idx, lidx, ridx

        jl = next(iter(overlap))

        # Case where only one index is multi
        # make the indices into mi's that match
        flip_order = False
        if isinstance(self, MultiIndex):
            self, other = other, self
            flip_order = True
            # flip if join method is right or left
            flip: dict[JoinHow, JoinHow] = {"right": "left", "left": "right"}
            how = flip.get(how, how)

        level = other.names.index(jl)
        result = self._join_level(other, level, how=how)

        if flip_order:
            return result[0], result[2], result[1]
        return result

    @final
    def _join_non_unique(
        self, other: Index, how: JoinHow = "left", sort: bool = False
    ) -> tuple[Index, npt.NDArray[np.intp], npt.NDArray[np.intp]]:
        from pandas.core.reshape.merge import get_join_indexers_non_unique

        # We only get here if dtypes match
        assert self.dtype == other.dtype

        left_idx, right_idx = get_join_indexers_non_unique(
            self._values, other._values, how=how, sort=sort
        )

        if how == "right":
            join_index = other.take(right_idx)
        else:
            join_index = self.take(left_idx)

        if how == "outer":
            mask = left_idx == -1
            if mask.any():
                right = other.take(right_idx)
                join_index = join_index.putmask(mask, right)

        if isinstance(join_index, ABCMultiIndex) and how == "outer":
            # test_join_index_levels
            join_index = join_index._sort_levels_monotonic()
        return join_index, left_idx, right_idx

    @final
    def _join_level(
        self, other: Index, level: Level, how: JoinHow = "left", keep_order: bool = True
    ) -> tuple[MultiIndex, npt.NDArray[np.intp] | None, npt.NDArray[np.intp] | None]:
        """
        The join method *only* affects the level of the resulting
        MultiIndex. Otherwise it just exactly aligns the Index data to the
        labels of the level in the MultiIndex.

        If ```keep_order == True```, the order of the data indexed by the
        MultiIndex will not be changed; otherwise, it will tie out
        with `other`.
        """
        from pandas.core.indexes.multi import MultiIndex

        def _get_leaf_sorter(labels: list[np.ndarray]) -> npt.NDArray[np.intp]:
            """
            Returns sorter for the inner most level while preserving the
            order of higher levels.

            Parameters
            ----------
            labels : list[np.ndarray]
                Each ndarray has signed integer dtype, not necessarily identical.

            Returns
            -------
            np.ndarray[np.intp]
            """
            if labels[0].size == 0:
                return np.empty(0, dtype=np.intp)

            if len(labels) == 1:
                return get_group_index_sorter(ensure_platform_int(labels[0]))

            # find indexers of beginning of each set of
            # same-key labels w.r.t all but last level
            tic = labels[0][:-1] != labels[0][1:]
            for lab in labels[1:-1]:
                tic |= lab[:-1] != lab[1:]

            starts = np.hstack(([True], tic, [True])).nonzero()[0]
            lab = ensure_int64(labels[-1])
            return lib.get_level_sorter(lab, ensure_platform_int(starts))

        if isinstance(self, MultiIndex) and isinstance(other, MultiIndex):
            raise TypeError("Join on level between two MultiIndex objects is ambiguous")

        left, right = self, other

        flip_order = not isinstance(self, MultiIndex)
        if flip_order:
            left, right = right, left
            flip: dict[JoinHow, JoinHow] = {"right": "left", "left": "right"}
            how = flip.get(how, how)

        assert isinstance(left, MultiIndex)

        level = left._get_level_number(level)
        old_level = left.levels[level]

        if not right.is_unique:
            raise NotImplementedError(
                "Index._join_level on non-unique index is not implemented"
            )

        new_level, left_lev_indexer, right_lev_indexer = old_level.join(
            right, how=how, return_indexers=True
        )

        if left_lev_indexer is None:
            if keep_order or len(left) == 0:
                left_indexer = None
                join_index = left
            else:  # sort the leaves
                left_indexer = _get_leaf_sorter(left.codes[: level + 1])
                join_index = left[left_indexer]

        else:
            left_lev_indexer = ensure_platform_int(left_lev_indexer)
            rev_indexer = lib.get_reverse_indexer(left_lev_indexer, len(old_level))
            old_codes = left.codes[level]

            taker = old_codes[old_codes != -1]
            new_lev_codes = rev_indexer.take(taker)

            new_codes = list(left.codes)
            new_codes[level] = new_lev_codes

            new_levels = list(left.levels)
            new_levels[level] = new_level

            if keep_order:  # just drop missing values. o.w. keep order
                left_indexer = np.arange(len(left), dtype=np.intp)
                left_indexer = cast("np.ndarray", left_indexer)
                mask = new_lev_codes != -1
                if not mask.all():
                    new_codes = [lab[mask] for lab in new_codes]
                    left_indexer = left_indexer[mask]

            elif level == 0:  # outer most level, take the fast route
                max_new_lev = 0 if len(new_lev_codes) == 0 else new_lev_codes.max()
                ngroups = 1 + max_new_lev
                left_indexer, counts = libalgos.groupsort_indexer(
                    new_lev_codes, ngroups
                )

                # missing values are placed first; drop them!
                left_indexer = left_indexer[counts[0] :]
                new_codes = [lab[left_indexer] for lab in new_codes]

            else:  # sort the leaves
                mask = new_lev_codes != -1
                mask_all = mask.all()
                if not mask_all:
                    new_codes = [lab[mask] for lab in new_codes]

                left_indexer = _get_leaf_sorter(new_codes[: level + 1])
                new_codes = [lab[left_indexer] for lab in new_codes]

                # left_indexers are w.r.t masked frame.
                # reverse to original frame!
                if not mask_all:
                    left_indexer = mask.nonzero()[0][left_indexer]

            join_index = MultiIndex(
                levels=new_levels,
                codes=new_codes,
                names=left.names,
                verify_integrity=False,
            )

        if right_lev_indexer is not None:
            right_indexer = right_lev_indexer.take(join_index.codes[level])  # ty: ignore[missing-union-attribute]
        else:
            right_indexer = join_index.codes[level]  # ty: ignore[missing-union-attribute]

        if flip_order:
            left_indexer, right_indexer = right_indexer, left_indexer

        left_indexer = (
            None if left_indexer is None else ensure_platform_int(left_indexer)
        )
        right_indexer = (
            None if right_indexer is None else ensure_platform_int(right_indexer)
        )
        return join_index, left_indexer, right_indexer  # ty: ignore[invalid-explicit-return]

    def _join_monotonic(
        self, other: Index, how: JoinHow = "left"
    ) -> tuple[Index, npt.NDArray[np.intp] | None, npt.NDArray[np.intp] | None]:
        # We only get here with (caller is responsible for ensuring):
        #  1) matching dtypes
        #  2) both monotonic increasing
        #  3) other.is_unique or self.is_unique
        assert other.dtype == self.dtype
        assert self._can_use_libjoin and other._can_use_libjoin

        ridx: npt.NDArray[np.intp] | None
        lidx: npt.NDArray[np.intp] | None

        if how == "left":
            if other.is_unique:
                # We can perform much better than the general case
                join_index = self
                lidx = None
                ridx = self._left_indexer_unique(other)
            else:
                join_array, lidx, ridx = self._left_indexer(other)
                join_index, lidx, ridx = self._wrap_join_result(
                    join_array,
                    other,
                    lidx,
                    ridx,
                    how,
                )
        elif how == "right":
            if self.is_unique:
                # We can perform much better than the general case
                join_index = other
                lidx = other._left_indexer_unique(self)
                ridx = None
            else:
                join_array, ridx, lidx = other._left_indexer(self)
                join_index, lidx, ridx = self._wrap_join_result(
                    join_array,
                    other,
                    lidx,
                    ridx,
                    how,
                )
        elif how == "inner":
            join_array, lidx, ridx = self._inner_indexer(other)
            join_index, lidx, ridx = self._wrap_join_result(
                join_array,
                other,
                lidx,
                ridx,
                how,
            )
        elif how == "outer":  # ty: ignore[redundant-condition-strict]
            join_array, lidx, ridx = self._outer_indexer(other)
            join_index, lidx, ridx = self._wrap_join_result(
                join_array,
                other,
                lidx,
                ridx,
                how,
            )

        lidx = None if lidx is None else ensure_platform_int(lidx)
        ridx = None if ridx is None else ensure_platform_int(ridx)
        return join_index, lidx, ridx

    def _wrap_join_result(
        self,
        joined: ArrayLike,
        other: Self,
        lidx: npt.NDArray[np.intp] | None,
        ridx: npt.NDArray[np.intp] | None,
        how: JoinHow,
    ) -> tuple[Self, npt.NDArray[np.intp] | None, npt.NDArray[np.intp] | None]:
        assert other.dtype == self.dtype

        if lidx is not None and lib.is_range_indexer(lidx, len(self)):
            lidx = None
        if ridx is not None and lib.is_range_indexer(ridx, len(other)):
            ridx = None

        # return self or other if possible to maintain cached attributes
        if lidx is None:
            join_index = self
        elif ridx is None:
            join_index = other
        else:
            join_index = self._constructor._with_infer(
                joined, dtype=self.dtype, copy=False
            )

        names = other.names if how == "right" else self.names
        if join_index.names != names:
            join_index = join_index.set_names(names)

        return join_index, lidx, ridx

    @final
    @cache_readonly
    def _can_use_libjoin(self) -> bool:
        """
        Whether we can use the fastpaths implemented in _libs.join.

        This is driven by whether (in monotonic increasing cases that are
        guaranteed not to have NAs) we can convert to an np.ndarray without
        making a copy. If we cannot, this negates the performance benefit
        of using libjoin.
        """
        if not self.is_monotonic_increasing:
            # The libjoin functions all assume monotonicity.
            return False

        if type(self) is Index:
            # excludes EAs, but include masks, we get here with monotonic
            # values only, meaning no NA
            return (
                isinstance(self.dtype, np.dtype)
                or isinstance(self._values, (ArrowExtensionArray, BaseMaskedArray))
                or (
                    isinstance(self.dtype, StringDtype)
                    and self.dtype.storage == "python"
                )
            )
        # Exclude index types where the conversion to numpy converts to object dtype,
        #  which negates the performance benefit of libjoin.
        # Also exclude RangeIndex which allocates memory in _get_join_target,
        #  negating the performance benefit of the fastpath.
        return not isinstance(self, (ABCIntervalIndex, ABCMultiIndex, ABCRangeIndex))

    # --------------------------------------------------------------------
    # Uncategorized Methods

    @property
    def values(self) -> ArrayLike:
        """
        Return an array representing the data in the Index.

        .. warning::

           We recommend using :attr:`Index.array` or
           :meth:`Index.to_numpy`, depending on whether you need
           a reference to the underlying data or a NumPy array.
           The return type of ``.values`` depends on the dtype: it is a
           :class:`numpy.ndarray` for some dtypes (for example ``int64``
           or ``float64``) and an
           :class:`~pandas.api.extensions.ExtensionArray` for others (for
           example ``interval``, ``category``, or nullable ``Int64``),
           which makes it harder to write code that works across dtypes.
           :attr:`Index.array` always returns the underlying array as an
           :class:`~pandas.api.extensions.ExtensionArray`, and
           :meth:`Index.to_numpy` always returns a :class:`numpy.ndarray`
           and accepts ``dtype``, ``copy``, and ``na_value`` arguments to
           control the conversion.

        .. versionchanged:: 3.0.0

           The returned array is read-only.

        Returns
        -------
        array: numpy.ndarray or ExtensionArray

        See Also
        --------
        Index.array : Reference to the underlying data.
        Index.to_numpy : A NumPy array representing the underlying data.

        Examples
        --------
        For an :class:`Index` backed by a NumPy dtype such as ``int64``,
        ``.values`` returns a :class:`numpy.ndarray`:

        >>> idx = pd.Index([1, 2, 3])
        >>> idx
        Index([1, 2, 3], dtype='int64')
        >>> idx.values
        array([1, 2, 3])

        For an :class:`Index` backed by an extension dtype such as
        ``interval``, ``.values`` returns an
        :class:`~pandas.api.extensions.ExtensionArray` instead, while
        :meth:`Index.to_numpy` always returns a :class:`numpy.ndarray`:

        >>> idx = pd.interval_range(start=0, end=5)
        >>> idx.values
        <IntervalArray>
        [(0, 1], (1, 2], (2, 3], (3, 4], (4, 5]]
        Length: 5, dtype: interval[int64, right]
        >>> idx.to_numpy()
        array([Interval(0, 1, closed='right'), Interval(1, 2, closed='right'),
               Interval(2, 3, closed='right'), Interval(3, 4, closed='right'),
               Interval(4, 5, closed='right')], dtype=object)
        """
        data = self._data
        if isinstance(data, np.ndarray):
            data = data.view()
            data.flags.writeable = False
        else:
            # GH#38547 don't allow mutating the Index through its .values;
            #  an Index is immutable, and in-place mutation here would
            #  silently corrupt it (e.g. leave a stale lookup engine).
            data = data.view()
            data._readonly = True
        return data

    @cache_readonly
    def array(self) -> ExtensionArray:
        """
        The ExtensionArray of the data backing this Index.

        This property provides direct access to the underlying array data of
        an Index without requiring conversion to a NumPy array. It
        returns an ExtensionArray, which is the native storage format for
        pandas extension dtypes.

        .. versionchanged:: 3.1.0

           The returned array is read-only, since an Index is immutable.

        Returns
        -------
        ExtensionArray
            An ExtensionArray of the values stored within. For extension
            types, this is the actual array. For NumPy native types, this
            is a thin (no copy) wrapper around :class:`numpy.ndarray`.

            ``.array`` differs from ``.values``, which may require converting
            the data to a different form.

        See Also
        --------
        Index.to_numpy : Similar method that always returns a NumPy array.
        Series.to_numpy : Similar method that always returns a NumPy array.

        Notes
        -----
        This table lays out the different array types for each extension
        dtype within pandas.

        ================== =============================
        dtype              array type
        ================== =============================
        category           Categorical
        period             PeriodArray
        interval           IntervalArray
        IntegerNA          IntegerArray
        string             StringArray
        boolean            BooleanArray
        datetime64[ns, tz] DatetimeArray
        ================== =============================

        For any 3rd-party extension types, the array type will be an
        ExtensionArray.

        For all remaining dtypes ``.array`` will be a
        :class:`arrays.NumpyExtensionArray` wrapping the actual ndarray
        stored within. If you absolutely need a NumPy array (possibly with
        copying / coercing data), then use :meth:`Series.to_numpy` instead.

        Examples
        --------
        For regular NumPy types like int, and float, a NumpyExtensionArray
        is returned.

        >>> pd.Index([1, 2, 3]).array
        <NumpyExtensionArray>
        [1, 2, 3]
        Length: 3, dtype: int64

        For extension types, like Categorical, the actual ExtensionArray
        is returned

        >>> idx = pd.Index(pd.Categorical(["a", "b", "a"]))
        >>> idx.array
        ['a', 'b', 'a']
        Categories (2, str): ['a', 'b']
        """
        array = self._data
        if isinstance(array, np.ndarray):
            from pandas.core.arrays.numpy_ import NumpyExtensionArray

            array = NumpyExtensionArray(array)
        # GH#38547 an Index is immutable; return a read-only view so the
        #  Index cannot be silently corrupted by mutating the returned array
        #  (which would also leave a stale lookup engine behind).
        array = array.view()
        array._readonly = True
        return array

    @property
    def _values(self) -> ExtensionArray | np.ndarray:
        """
        The best array representation.

        This is an ndarray or ExtensionArray.

        ``_values`` are consistent between ``Series`` and ``Index``.

        It may differ from the public '.values' method, though this
        difference is deprecated and will be removed in a future version.

        index             | values          | _values       |
        ----------------- | --------------- | ------------- |
        Index             | ndarray         | ndarray       |
        CategoricalIndex  | Categorical     | Categorical   |
        DatetimeIndex     | ndarray[M8ns]   | DatetimeArray |
        DatetimeIndex[tz] | ndarray[M8ns]*  | DatetimeArray |
        PeriodIndex       | ndarray[object]*| PeriodArray   |
        IntervalIndex     | IntervalArray   | IntervalArray |

        * Will return the ExtensionArray in a future version (deprecated).

        See Also
        --------
        values : Values
        """
        return self._data

    def _get_engine_target(self) -> ArrayLike:
        """
        Get the ndarray or ExtensionArray that we can pass to the IndexEngine
        constructor.
        """
        vals = self._values
        if isinstance(vals, StringArray):
            # GH#45652 much more performant than ExtensionEngine
            return vals._ndarray
        if isinstance(vals, ArrowExtensionArray) and self.dtype.kind in "Mm":
            import pyarrow as pa

            pa_type = vals._pa_array.type
            if pa.types.is_timestamp(pa_type):
                vals = vals._to_datetimearray()
                return vals._ndarray.view("i8")
            elif pa.types.is_duration(pa_type):
                vals = vals._to_timedeltaarray()
                return vals._ndarray.view("i8")
        if self._engine_target_is_object_cast:
            return vals.astype(object)
        return vals

    @final
    @cache_readonly
    def _engine_target_is_object_cast(self) -> bool:
        """
        Whether _get_engine_target casts our ExtensionArray to an object ndarray.

        Lets callers tell whether the engine would be an object engine without
        building it.
        """
        vals = self._values
        if (
            type(self) is not Index
            or not isinstance(vals, ExtensionArray)
            or isinstance(vals, (BaseMaskedArray, StringArray))
        ):
            return False
        if isinstance(vals, ArrowExtensionArray):
            dtype = self.dtype
            if dtype.kind in "Mm":
                import pyarrow as pa

                pa_type = vals._pa_array.type
                if pa.types.is_timestamp(pa_type) or pa.types.is_duration(pa_type):
                    return False
            # Numeric types other than decimal go to the engine as-is
            return not is_numeric_dtype(dtype) or dtype.kind == "O"
        # TODO(ExtensionIndex): remove special-case, just use self._values
        return True

    @final
    def _get_join_target(self) -> np.ndarray:
        """
        Get the ndarray or ExtensionArray that we can pass to the join
        functions.
        """
        if isinstance(self._values, BaseMaskedArray):
            # This is only used if our array is monotonic, so no NAs present
            return self._values._data
        elif (
            isinstance(self._values, ArrowExtensionArray)
            and self.dtype.kind not in "mM"
        ):
            # This is only used if our array is monotonic, so no missing values
            # present
            # "mM" cases will go through _get_engine_target and cast to i8
            return self._values.to_numpy()

        target = self._get_engine_target()
        if not isinstance(target, np.ndarray):
            raise ValueError("_can_use_libjoin should return False.")
        return target

    def _from_join_target(self, result: np.ndarray) -> ArrayLike:
        """
        Cast the ndarray returned from one of the libjoin.foo_indexer functions
        back to type(self._data).
        """
        vals = self._values
        if isinstance(vals, BaseMaskedArray):
            return type(vals)(result, np.zeros(result.shape, dtype=np.bool_))
        elif (
            isinstance(vals, ArrowExtensionArray)
            and isinstance(self.dtype, ArrowDtype)
            and result.dtype != object
        ):
            # e.g. numeric, bool, timestamp or duration. This is only used if our
            # array is monotonic, so there are no missing values to mask.
            import pyarrow as pa

            return type(vals)(pa.array(result, type=vals._pa_array.type))
        elif isinstance(vals, (ArrowExtensionArray, StringArray)):
            return type(vals)._from_sequence(result, dtype=self.dtype)
        return result

    def memory_usage(self, deep: bool = False) -> int:
        """
        Memory usage of the values.

        Returns the number of bytes consumed by the Index. When ``deep=True``,
        the memory consumption of underlying objects referencing this Index
        (e.g., the characters of object-dtype values) is included.

        Parameters
        ----------
        deep : bool, default False
            Introspect the data deeply, interrogate
            `object` dtypes for system-level memory consumption.

        Returns
        -------
        bytes used
            Returns memory usage of the values in the Index in bytes.

        See Also
        --------
        numpy.ndarray.nbytes : Total bytes consumed by the elements of the
            array.

        Notes
        -----
        Memory usage does not include memory consumed by elements that
        are not components of the array if deep=False or if used on PyPy

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3])
        >>> idx.memory_usage()
        24
        """
        result = self._memory_usage(deep=deep)

        # include our engine hashtable, only if it's already cached
        if "_engine" in self._cache:
            result += self._engine.sizeof(deep=deep)
        return result

    @final
    def where(self, cond: np.ndarray, other: object = None) -> Index:
        """
        Replace values where the condition is False.

        The replacement is taken from other.

        Parameters
        ----------
        cond : bool array-like with the same length as self
            Condition to select the values on.
        other : scalar, or array-like, default None
            Replacement if the condition is False.

        Returns
        -------
        pandas.Index
            A copy of self with values replaced from other
            where the condition is False.

        See Also
        --------
        Series.where : Same method for Series.
        DataFrame.where : Same method for DataFrame.

        Examples
        --------
        >>> idx = pd.Index(["car", "bike", "train", "tractor"])
        >>> idx
        Index(['car', 'bike', 'train', 'tractor'], dtype='str')
        >>> idx.where(idx.isin(["car", "train"]), "other")
        Index(['car', 'other', 'train', 'other'], dtype='str')
        """
        if isinstance(self, ABCMultiIndex):
            raise NotImplementedError(
                ".where is not supported for MultiIndex operations"
            )
        cond = np.asarray(cond, dtype=bool)

        from pandas import Series

        # Pass pandas objects (not their underlying arrays) so that CoW
        #  references are tracked in the no-copy cases (GH#65265).
        ser = Series(self, copy=False)
        try:
            result_ser = ser.where(cond, other)
        except (TypeError, ValueError):
            # e.g. Categorical with a value not in categories;
            # find a common dtype and retry
            dtype = self._find_common_type_compat(other)
            if dtype == self.dtype:
                raise
            return self.astype(dtype).where(cond, other)
        return Index(result_ser, dtype=result_ser.dtype, name=self.name, copy=False)

    # construction helpers
    @final
    @classmethod
    def _raise_scalar_data_error(cls, data: object) -> NoReturn:
        # We return the TypeError so that we can raise it from the constructor
        #  in order to keep mypy happy
        raise TypeError(
            f"{cls.__name__}(...) must be called with a collection of some "
            f"kind, {repr(data) if not isinstance(data, np.generic) else str(data)} "
            "was passed"
        )

    @classmethod
    def _maybe_copy_array_input(
        cls, data: object, copy: bool | None, dtype: Dtype | None
    ) -> tuple[Any, bool]:
        """
        Ensure that the input data is copied if necessary.
        GH#63388
        """
        if isinstance(data, (ExtensionArray, np.ndarray)):
            if copy is not False:
                if dtype is None or astype_is_view(data.dtype, pandas_dtype(dtype)):
                    data = data.copy()
                    copy = False
        return data, bool(copy)

    def _validate_fill_value(self, value: object) -> object:
        """
        Check if the value can be inserted into our array without casting,
        and convert it to an appropriate native type if necessary.

        Raises
        ------
        TypeError
            If the value cannot be inserted into an array of this dtype.
        """
        dtype = self.dtype
        if isinstance(dtype, np.dtype) and dtype.kind not in "mM":
            if isinstance(value, tuple) and dtype != object:
                # GH#54385
                raise TypeError
            try:
                return np_can_hold_element(dtype, value)
            except LossySetitemError as err:
                # re-raise as TypeError for consistency
                raise TypeError from err
        elif not can_hold_element(self._values, value):
            raise TypeError
        return value

    @cache_readonly
    def _is_memory_usage_qualified(self) -> bool:
        """
        Return a boolean if we need a qualified .info display.
        """
        return is_object_dtype(self.dtype) or (
            is_string_dtype(self.dtype) and self.dtype.storage == "python"  # type: ignore[union-attr]  # ty: ignore[missing-attribute]
        )  # ty: ignore[unsound-return]

    def __contains__(self, key: Any) -> bool:
        """
        Return a boolean indicating whether the provided key is in the index.

        Parameters
        ----------
        key : label
            The key to check if it is present in the index.

        Returns
        -------
        bool
            Whether the key search is in the index.

        Raises
        ------
        TypeError
            If the key is not hashable.

        See Also
        --------
        Index.isin : Returns an ndarray of boolean dtype indicating whether the
            list-like key is in the index.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3, 4])
        >>> idx
        Index([1, 2, 3, 4], dtype='int64')

        >>> 2 in idx
        True
        >>> 6 in idx
        False
        """
        hash(key)
        try:
            return key in self._engine
        except (OverflowError, TypeError, ValueError):
            return False

    # https://github.com/python/typeshed/issues/2148#issuecomment-520783318
    # Incompatible types in assignment (expression has type "None", base class
    # "object" defined the type as "Callable[[object], int]")
    __hash__: ClassVar[None]  # type: ignore[assignment]

    @final
    def __setitem__(self, key: object, value: object) -> None:
        raise TypeError("Index does not support mutable operations")

    @overload
    def __getitem__(self, key: SupportsIndex) -> Any: ...

    @overload
    def __getitem__(
        self, key: slice | np.ndarray | list[int] | list[bool] | Series
    ) -> Index: ...

    def __getitem__(self, key: Any) -> Any:
        """
        Override numpy.ndarray's __getitem__ method to work as desired.

        This function adds lists and Series as valid boolean indexers
        (ndarrays only supports ndarray with dtype=bool).

        If resulting ndim != 1, plain ndarray is returned instead of
        corresponding `Index` subclass.

        """
        getitem = self._data.__getitem__

        key = lib.item_from_zerodim(key)
        if is_integer(key) or is_float(key):
            # GH#44051 exclude bool, which would return a 2d ndarray
            key = com.cast_scalar_indexer(key)
            return maybe_unbox_numpy_scalar(getitem(key), object_with_dtype=self)

        if isinstance(key, slice):
            # This case is separated from the conditional above to avoid
            # pessimization com.is_bool_indexer and ndim checks.
            return self._getitem_slice(key)

        if com.is_bool_indexer(key):
            # if we have list[bools, length=1e5] then doing this check+convert
            #  takes 166 µs + 2.1 ms and cuts the ndarray.__getitem__
            #  time below from 3.8 ms to 496 µs
            # if we already have ndarray[bool], the overhead is 1.4 µs or .25%
            if isinstance(getattr(key, "dtype", None), ExtensionDtype):
                key = key.to_numpy(dtype=bool, na_value=False)  # ty: ignore[missing-attribute]
            else:
                key = np.asarray(key, dtype=bool)

            if not isinstance(self.dtype, ExtensionDtype):
                if len(key) == 0 and len(key) != len(self):
                    raise ValueError(
                        "The length of the boolean indexer cannot be 0 "
                        "when the Index has length greater than 0."
                    )

        result = getitem(key)  # ty: ignore[no-matching-overload]
        # Because we ruled out integer above, we always get an arraylike here
        if result.ndim > 1:
            disallow_ndim_indexing(result)

        # NB: Using _constructor._simple_new would break if MultiIndex
        #  didn't override __getitem__
        return self._constructor._simple_new(result, name=self._name)

    def _getitem_slice(self, slobj: slice) -> Self:
        """
        Fastpath for __getitem__ when we know we have a slice.
        """
        res = self._data[slobj]
        result = type(self)._simple_new(res, name=self._name, refs=self._references)
        if "_engine" in self._cache:
            reverse = slobj.step is not None and slobj.step < 0
            result._engine._update_from_sliced(self._engine, reverse=reverse)  # type: ignore[union-attr]  # ty: ignore[missing-attribute]

        return result

    @final
    def _can_hold_identifiers_and_holds_name(self, name: Hashable) -> bool:
        """
        Faster check for ``name in self`` when we know `name` is a Python
        identifier (e.g. in NDFrame.__getattr__, which hits this to support
        . key lookup). For indexes that can't hold identifiers (everything
        but object & categorical) we just return False.

        https://github.com/pandas-dev/pandas/issues/19764
        """
        if (
            self.dtype == object
            or is_string_dtype(self.dtype)
            or isinstance(self.dtype, CategoricalDtype)
        ):
            return name in self
        return False

    def append(self, other: Index | Sequence[Index]) -> Index:
        """
        Append a collection of Index options together.

        This method concatenates one or more Index objects to the current
        index, returning a new Index containing all elements in order.

        Parameters
        ----------
        other : Index or list/tuple of indices
            Single Index or a collection of indices, which can be either a list or a
            tuple.

        Returns
        -------
        Index
            Returns a new Index object resulting from appending the provided other
            indices to the original Index.

        See Also
        --------
        Index.insert : Make new Index inserting new item at location.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3])
        >>> idx.append(pd.Index([4]))
        Index([1, 2, 3, 4], dtype='int64')
        """
        to_concat = [self]

        if isinstance(other, (list, tuple)):
            to_concat += list(other)
        else:
            # error: Argument 1 to "append" of "list" has incompatible type
            # "Union[Index, Sequence[Index]]"; expected "Index"
            to_concat.append(other)  # type: ignore[arg-type]

        for obj in to_concat:
            if not isinstance(obj, Index):
                raise TypeError("all inputs must be Index")

        names = {obj.name for obj in to_concat}  # ty: ignore[missing-union-attribute]
        name = None if len(names) > 1 else self.name

        return self._concat(to_concat, name)  # ty: ignore[invalid-argument-type]

    def _concat(self, to_concat: list[Index], name: Hashable) -> Index:
        """
        Concatenate multiple Index objects.
        """
        to_concat_vals = [x._values for x in to_concat]

        result = concat_compat(to_concat_vals)

        return Index._with_infer(result, name=name, copy=False)

    def putmask(self, mask: npt.NDArray[np.bool_], value: object) -> Index:
        """
        Return a new Index of the values set with the mask.

        Replaces elements of the Index where the corresponding mask entry is
        ``True``, returning a new Index rather than modifying in place.

        Parameters
        ----------
        mask : array-like of bool
            Array of booleans denoting where values should be replaced.
        value : scalar or array-like
            Value to use to fill holes (e.g. 0).

        Returns
        -------
        Index
            A new Index of the values set with the mask.

        See Also
        --------
        numpy.putmask : Changes elements of an array
            based on conditional and input values.

        Examples
        --------
        >>> idx1 = pd.Index([1, 2, 3])
        >>> idx2 = pd.Index([5, 6, 7])
        >>> idx1.putmask([True, False, False], idx2)
        Index([5, 2, 3], dtype='int64')
        """
        mask, noop = validate_putmask(self._values, mask)
        if noop:
            return self.copy()
        return self.where(~mask, value)

    def equals(self, other: Any) -> bool:
        """
        Determine if two Index object are equal.

        The things that are being compared are:

        * The elements inside the Index object.
        * The order of the elements inside the Index object.

        Parameters
        ----------
        other : Any
            The other object to compare against.

        Returns
        -------
        bool
            True if "other" is an Index and it has the same elements and order
            as the calling index; False otherwise.

        See Also
        --------
        Index.identical: Checks that object attributes and types are also equal.
        Index.has_duplicates: Check if the Index has duplicate values.
        Index.is_unique: Return if the index has unique values.

        Examples
        --------
        >>> idx1 = pd.Index([1, 2, 3])
        >>> idx1
        Index([1, 2, 3], dtype='int64')
        >>> idx1.equals(pd.Index([1, 2, 3]))
        True

        The elements inside are compared

        >>> idx2 = pd.Index(["1", "2", "3"])
        >>> idx2
        Index(['1', '2', '3'], dtype='str')

        >>> idx1.equals(idx2)
        False

        The order is compared

        >>> ascending_idx = pd.Index([1, 2, 3])
        >>> ascending_idx
        Index([1, 2, 3], dtype='int64')
        >>> descending_idx = pd.Index([3, 2, 1])
        >>> descending_idx
        Index([3, 2, 1], dtype='int64')
        >>> ascending_idx.equals(descending_idx)
        False

        The dtype is *not* compared

        >>> int64_idx = pd.Index([1, 2, 3], dtype="int64")
        >>> int64_idx
        Index([1, 2, 3], dtype='int64')
        >>> uint64_idx = pd.Index([1, 2, 3], dtype="uint64")
        >>> uint64_idx
        Index([1, 2, 3], dtype='uint64')
        >>> int64_idx.equals(uint64_idx)
        True
        """
        if self.is_(other):
            return True

        if not isinstance(other, Index):
            return False

        if len(self) != len(other):
            # quickly return if the lengths are different
            return False

        if isinstance(self.dtype, StringDtype) and other.dtype != self.dtype:
            # TODO(infer_string) can we avoid this special case?
            # special case for object behavior
            return other.equals(self.astype(object))

        if is_object_dtype(self.dtype) and not is_object_dtype(other.dtype):
            # if other is not object, use other's logic for coercion
            return other.equals(self)

        if isinstance(other, ABCMultiIndex):
            # d-level MultiIndex can equal d-tuple Index
            return other.equals(self)

        if isinstance(self._values, ExtensionArray):
            # Dispatch to the ExtensionArray's .equals method.
            if not isinstance(other, type(self)):
                return False

            earr = cast("ExtensionArray", self._data)
            return earr.equals(other._data)

        if isinstance(other.dtype, ExtensionDtype):
            # All EA-backed Index subclasses override equals
            return other.equals(self)

        return array_equivalent(self._values, other._values)

    @final
    def identical(self, other: Index) -> bool:
        """
        Similar to equals, but checks that object attributes and types are also equal.

        While :meth:`Index.equals` only checks that the elements are the same,
        this method additionally verifies that the Index objects have matching
        types and attributes (e.g., ``name``).

        Parameters
        ----------
        other : Index
            The Index object you want to compare with the current Index object.

        Returns
        -------
        bool
            If two Index objects have equal elements and same type True,
            otherwise False.

        See Also
        --------
        Index.equals: Determine if two Index object are equal.
        Index.has_duplicates: Check if the Index has duplicate values.
        Index.is_unique: Return if the index has unique values.

        Examples
        --------
        >>> idx1 = pd.Index(["1", "2", "3"])
        >>> idx2 = pd.Index(["1", "2", "3"])
        >>> idx2.identical(idx1)
        True

        >>> idx1 = pd.Index(["1", "2", "3"], name="A")
        >>> idx2 = pd.Index(["1", "2", "3"], name="B")
        >>> idx2.identical(idx1)
        False
        """
        return (
            self.equals(other)
            and all(
                getattr(self, c, None) == getattr(other, c, None)
                for c in self._comparables
            )
            and type(self) == type(other)
            and self.dtype == other.dtype
        )

    @final
    def asof(self, label: Hashable) -> Hashable:
        """
        Return the label from the index, or, if not present, the previous one.

        Assuming that the index is sorted, return the passed index label if it
        is in the index, or return the previous index label if the passed one
        is not in the index.

        Parameters
        ----------
        label : object
            The label up to which the method returns the latest index label.

        Returns
        -------
        object
            The passed label if it is in the index. The previous label if the
            passed label is not in the sorted index or `NaN` if there is no
            such label.

        See Also
        --------
        Series.asof : Return the latest value in a Series up to the
            passed index.
        merge_asof : Perform an asof merge (similar to left join but it
            matches on nearest key rather than equal key).
        Index.get_loc : An `asof` is a thin wrapper around `get_loc`
            with method='pad'.

        Examples
        --------
        `Index.asof` returns the latest index label up to the passed label.

        >>> idx = pd.Index(["2013-12-31", "2014-01-02", "2014-01-03"])
        >>> idx.asof("2014-01-01")
        '2013-12-31'

        If the label is in the index, the method returns the passed label.

        >>> idx.asof("2014-01-02")
        '2014-01-02'

        If all of the labels in the index are later than the passed label,
        NaN is returned.

        >>> idx.asof("1999-01-02")
        nan

        If the index is not sorted, an error is raised.

        >>> idx_not_sorted = pd.Index(["2013-12-31", "2015-01-02", "2014-01-03"])
        >>> idx_not_sorted.asof("2013-12-31")
        Traceback (most recent call last):
        ValueError: index must be monotonic increasing or decreasing
        """
        self._searchsorted_monotonic(label)  # validate sortedness
        try:
            loc = self.get_loc(label)
        except (KeyError, TypeError) as err:
            # KeyError -> No exact match, try for padded
            # TypeError -> passed e.g. non-hashable, fall through to get
            #  the tested exception message
            indexer = self.get_indexer([label], method="pad")
            if indexer.ndim > 1 or indexer.size > 1:
                raise TypeError("asof requires scalar valued input") from err
            loc = indexer.item()
            if loc == -1:
                return self._na_value
        else:
            if isinstance(loc, slice):
                return self[loc][-1]  # ty: ignore[unsound-return]

        return self[loc]  # ty: ignore[invalid-explicit-return]

    def asof_locs(
        self, where: Index, mask: npt.NDArray[np.bool_]
    ) -> npt.NDArray[np.intp]:
        """
        Return the locations (indices) of labels in the index.

        As in the :meth:`pandas.Index.asof`, if the label (a particular entry in
        ``where``) is not in the index, the latest index label up to the
        passed label is chosen and its index returned.

        If all of the labels in the index are later than a label in ``where``,
        -1 is returned.

        ``mask`` is used to ignore ``NA`` values in the index during calculation.

        Parameters
        ----------
        where : Index
            An Index consisting of an array of timestamps.
        mask : np.ndarray[bool]
            Array of booleans denoting where values in the original
            data are not ``NA``.

        Returns
        -------
        np.ndarray[np.intp]
            An array of locations (indices) of the labels from the index
            which correspond to the return values of :meth:`pandas.Index.asof`
            for every element in ``where``.

        See Also
        --------
        Index.asof : Return the label from the index, or, if not present, the
            previous one.

        Examples
        --------
        >>> idx = pd.date_range("2023-06-01", periods=3, freq="D")
        >>> where = pd.DatetimeIndex(
        ...     ["2023-05-30 00:12:00", "2023-06-01 00:00:00", "2023-06-02 23:59:59"]
        ... )
        >>> mask = np.ones(3, dtype=bool)
        >>> idx.asof_locs(where, mask)
        array([-1,  0,  1])

        We can use ``mask`` to ignore certain values in the index during calculation.

        >>> mask[1] = False
        >>> idx.asof_locs(where, mask)
        array([-1,  0,  0])
        """
        # TODO: will be fixed when ExtensionArray.searchsorted() is fixed
        locs = self._values[mask].searchsorted(
            where._values,
            side="right",
        )
        locs = np.where(locs > 0, locs - 1, 0)

        result = np.arange(len(self), dtype=np.intp)[mask].take(locs)

        first_value = self._values[mask.argmax()]
        result[(locs == 0) & (where._values < first_value)] = -1

        return result

    @overload
    def sort_values(
        self,
        *,
        return_indexer: Literal[False] = ...,
        ascending: bool = ...,
        na_position: NaPosition = ...,
        key: Callable[..., Any] | None = ...,
    ) -> Self: ...

    @overload
    def sort_values(
        self,
        *,
        return_indexer: Literal[True],
        ascending: bool = ...,
        na_position: NaPosition = ...,
        key: Callable[..., Any] | None = ...,
    ) -> tuple[Self, np.ndarray]: ...

    @overload
    def sort_values(
        self,
        *,
        return_indexer: bool = ...,
        ascending: bool = ...,
        na_position: NaPosition = ...,
        key: Callable[..., Any] | None = ...,
    ) -> Self | tuple[Self, np.ndarray]: ...

    def sort_values(
        self,
        *,
        return_indexer: bool = False,
        ascending: bool = True,
        na_position: NaPosition = "last",
        key: Callable[..., Any] | None = None,
    ) -> Self | tuple[Self, np.ndarray]:
        """
        Return a sorted copy of the index.

        Return a sorted copy of the index, and optionally return the indices
        that sorted the index itself.

        Parameters
        ----------
        return_indexer : bool, default False
            Should the indices that would sort the index be returned.
        ascending : bool, default True
            Should the index values be sorted in an ascending order.
        na_position : {'first' or 'last'}, default 'last'
            Argument 'first' puts NaNs at the beginning, 'last' puts NaNs at
            the end.
        key : callable, optional
            If not None, apply the key function to the index values
            before sorting. This is similar to the `key` argument in the
            builtin :meth:`sorted` function, with the notable difference that
            this `key` function should be *vectorized*. It should expect an
            ``Index`` and return an ``Index`` of the same shape.

        Returns
        -------
        sorted_index : pandas.Index
            Sorted copy of the index.
        indexer : numpy.ndarray, optional
            The indices that the index itself was sorted by.

        See Also
        --------
        Series.sort_values : Sort values of a Series.
        DataFrame.sort_values : Sort values in a DataFrame.

        Examples
        --------
        >>> idx = pd.Index([10, 100, 1, 1000])
        >>> idx
        Index([10, 100, 1, 1000], dtype='int64')

        Sort values in ascending order (default behavior).

        >>> idx.sort_values()
        Index([1, 10, 100, 1000], dtype='int64')

        Sort values in descending order, and also get the indices `idx` was
        sorted by.

        >>> idx.sort_values(ascending=False, return_indexer=True)
        (Index([1000, 100, 10, 1], dtype='int64'), array([3, 1, 0, 2]))
        """
        ascending = validate_scalar_ascending(ascending, "Index")

        if key is None and (
            (ascending and self.is_monotonic_increasing)
            or (not ascending and self.is_monotonic_decreasing)
        ):
            if return_indexer:
                indexer = np.arange(len(self), dtype=np.intp)
                return self.copy(), indexer
            else:
                return self.copy()

        # GH 35584. Sort missing values according to na_position kwarg
        # ignore na_position for MultiIndex
        if not isinstance(self, ABCMultiIndex):
            _as = nargsort(
                items=self, ascending=ascending, na_position=na_position, key=key
            )
        else:
            idx = cast("Index", ensure_key_mapped(self, key))
            _as = idx.argsort(na_position=na_position)
            if not ascending:
                _as = _as[::-1]

        sorted_index = self.take(_as)

        if return_indexer:
            return sorted_index, _as
        else:
            return sorted_index

    def shift(self, periods: int = 1, freq: Frequency | None = None) -> Self:
        """
        Shift index by desired number of time frequency increments.

        This method is for shifting the values of datetime-like indexes
        by a specified time increment a given number of times.

        Parameters
        ----------
        periods : int, default 1
            Number of periods (or increments) to shift by,
            can be positive or negative.
        freq : pandas.DateOffset, pandas.Timedelta or str, optional
            Frequency increment to shift by.
            If None, the index is shifted by its own `freq` attribute.
            Offset aliases are valid strings, e.g., 'D', 'W', 'M' etc.

        Returns
        -------
        pandas.Index
            Shifted index.

        See Also
        --------
        Series.shift : Shift values of Series.

        Notes
        -----
        This method is only implemented for datetime-like index classes,
        i.e., DatetimeIndex, PeriodIndex and TimedeltaIndex.

        Examples
        --------
        Put the first 5 month starts of 2011 into an index.

        >>> month_starts = pd.date_range("1/1/2011", periods=5, freq="MS")
        >>> month_starts
        DatetimeIndex(['2011-01-01', '2011-02-01', '2011-03-01', '2011-04-01',
                       '2011-05-01'],
                      dtype='datetime64[us]', freq='MS')

        Shift the index by 10 days.

        >>> month_starts.shift(10, freq="D")
        DatetimeIndex(['2011-01-11', '2011-02-11', '2011-03-11', '2011-04-11',
                       '2011-05-11'],
                      dtype='datetime64[us]', freq=None)

        The default value of `freq` is the `freq` attribute of the index,
        which is 'MS' (month start) in this example.

        >>> month_starts.shift(10)
        DatetimeIndex(['2011-11-01', '2011-12-01', '2012-01-01', '2012-02-01',
                       '2012-03-01'],
                      dtype='datetime64[us]', freq='MS')
        """
        raise NotImplementedError(
            f"This method is only implemented for DatetimeIndex, PeriodIndex and "
            f"TimedeltaIndex; Got type {type(self).__name__}"
        )

    def argsort(self, *args: Any, **kwargs: Any) -> npt.NDArray[np.intp]:
        """
        Return the integer indices that would sort the index.

        This method returns an array of indices that indicate the order in
        which elements of the index should be arranged to produce a sorted
        index. It delegates to the underlying array's ``argsort`` method.

        Parameters
        ----------
        *args
            Passed to `numpy.ndarray.argsort`.
        **kwargs
            Passed to `numpy.ndarray.argsort`.

        Returns
        -------
        np.ndarray[np.intp]
            Integer indices that would sort the index if used as
            an indexer.

        See Also
        --------
        numpy.argsort : Similar method for NumPy arrays.
        Index.sort_values : Return sorted copy of Index.

        Examples
        --------
        >>> idx = pd.Index(["b", "a", "d", "c"])
        >>> idx
        Index(['b', 'a', 'd', 'c'], dtype='str')

        >>> order = idx.argsort()
        >>> order
        array([1, 0, 3, 2])

        >>> idx[order]
        Index(['a', 'b', 'c', 'd'], dtype='str')
        """
        # This works for either ndarray or EA, is overridden
        #  by RangeIndex, MultIIndex
        return self._data.argsort(*args, **kwargs)

    def _check_indexing_error(self, key: object) -> None:
        if not is_scalar(key):
            # if key is not a scalar, directly raise an error (the code below
            # would convert to numpy arrays and raise later any way) - GH29926
            raise InvalidIndexError(key)

    def get_indexer_non_unique(
        self, target: Axes
    ) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]:
        """
        Compute indexer and mask for new index given the current index.

        The indexer should be then used as an input to ndarray.take to align the
        current data to the new index.

        Parameters
        ----------
        target : Index
            An iterable containing the values to be used for computing indexer.

        Returns
        -------
        indexer : np.ndarray[np.intp]
            Integers from 0 to n - 1 indicating that the index at these
            positions matches the corresponding target values. Missing values
            in the target are marked by -1.
        missing : np.ndarray[np.intp]
            An indexer into the target of the values not found.
            These correspond to the -1 in the indexer array.

        See Also
        --------
        Index.get_indexer : Computes indexer and mask for new index given
            the current index.
        Index.get_indexer_for : Returns an indexer even when non-unique.

        Examples
        --------
        >>> index = pd.Index(["c", "b", "a", "b", "b"])
        >>> index.get_indexer_non_unique(["b", "b"])
        (array([1, 3, 4, 1, 3, 4]), array([], dtype=int64))

        In the example below there are no matched values.

        >>> index = pd.Index(["c", "b", "a", "b", "b"])
        >>> index.get_indexer_non_unique(["q", "r", "t"])
        (array([-1, -1, -1]), array([0, 1, 2]))

        For this reason, the returned ``indexer`` contains only integers equal to -1.
        It demonstrates that there's no match between the index and the ``target``
        values at these positions. The mask [0, 1, 2] in the return value shows that
        the first, second, and third elements are missing.

        Notice that the return value is a tuple contains two items. In the example
        below the first item is an array of locations in ``index``. The second
        item is a mask shows that the first and third elements are missing.

        >>> index = pd.Index(["c", "b", "a", "b", "b"])
        >>> index.get_indexer_non_unique(["f", "b", "s"])
        (array([-1,  1,  3,  4, -1]), array([0, 2]))
        """
        target = self._maybe_cast_listlike_indexer(target)

        if not self._should_compare(target) and not self._should_partial_index(target):
            # _should_partial_index e.g. IntervalIndex with numeric scalars
            #  that can be matched to Interval scalars.
            return self._get_indexer_non_comparable(target, method=None, unique=False)

        pself, ptarget = self._maybe_downcast_for_indexing(target)
        if pself is not self or ptarget is not target:
            return pself.get_indexer_non_unique(ptarget)

        if self.dtype != target.dtype:
            # TODO: if object, could use infer_dtype to preempt costly
            #  conversion if still non-comparable?
            dtype = self._find_common_type_compat(target)

            this = self.astype(dtype, copy=False)
            that = target.astype(dtype, copy=False)
            return this.get_indexer_non_unique(that)

        # TODO: get_indexer has fastpaths for both Categorical-self and
        #  Categorical-target. Can we do something similar here?

        # Note: _maybe_downcast_for_indexing ensures we never get here
        #  with MultiIndex self and non-Multi target
        if self._is_multi and target._is_multi:
            engine = self._engine
            # Item "IndexEngine" of "Union[IndexEngine, ExtensionEngine]" has
            # no attribute "_extract_level_codes"
            tgt_values = engine._extract_level_codes(target)  # type: ignore[union-attr]  # ty: ignore[missing-attribute]
        else:
            tgt_values = target._get_engine_target()

        indexer, missing = self._engine.get_indexer_non_unique(tgt_values)  # ty: ignore[invalid-argument-type]
        return ensure_platform_int(indexer), ensure_platform_int(missing)

    @final
    def get_indexer_for(self, target: Axes) -> npt.NDArray[np.intp]:
        """
        Guaranteed return of an indexer even when non-unique.

        This dispatches to get_indexer or get_indexer_non_unique
        as appropriate.

        Parameters
        ----------
        target : Index
            An iterable containing the values to be used for computing indexer.

        Returns
        -------
        np.ndarray[np.intp]
            List of indices.

        See Also
        --------
        Index.get_indexer : Computes indexer and mask for new index given
            the current index.
        Index.get_non_unique : Returns indexer and masks for new index given
            the current index.

        Examples
        --------
        >>> idx = pd.Index([np.nan, "var1", np.nan])
        >>> idx.get_indexer_for([np.nan])
        array([0, 2])
        """
        if self._index_as_unique:
            return self.get_indexer(target)
        indexer, _ = self.get_indexer_non_unique(target)
        return indexer

    def _pairwise_indexer(self, target: Index) -> npt.NDArray[np.intp]:
        """
        Positions in self for each element of target, pairing the k-th
        occurrence of a label in target with its k-th occurrence in self.

        Unlike get_indexer, self may contain duplicates. target must contain
        every label of self. Returns -1 where self has no k-th occurrence.

        Parameters
        ----------
        target : Index

        Returns
        -------
        np.ndarray[np.intp]
        """
        labels = target.unique()
        self_codes = labels.get_indexer_for(self)
        target_codes = labels.get_indexer_for(target)
        self_rank = algos.occurrence_rank(self_codes)
        target_rank = algos.occurrence_rank(target_codes)
        stride = max(self_rank.max(initial=0), target_rank.max(initial=0)) + 1
        self_keys = Index(self_codes * stride + self_rank)
        target_keys = target_codes * stride + target_rank
        return self_keys.get_indexer(target_keys)

    def _get_indexer_strict(
        self, key: Axes, axis_name: str_t
    ) -> tuple[Index, np.ndarray]:
        """
        Analogue to get_indexer that raises if any elements are missing.
        """
        keyarr = key
        if not isinstance(keyarr, Index):
            keyarr = com.asarray_tuplesafe(keyarr)

        if self._index_as_unique:
            indexer = self.get_indexer_for(keyarr)
            if not isinstance(keyarr, Index):
                keyarr = ensure_index(keyarr)
                keyarr.name = self.name
        else:
            keyarr, indexer, new_indexer = self._reindex_non_unique(keyarr)  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]

        self._raise_if_missing(keyarr, indexer, axis_name)

        keyarr = self.take(indexer)
        if lib.is_np_dtype(keyarr.dtype, "mM") or isinstance(
            keyarr.dtype, DatetimeTZDtype
        ):
            # DTI/TDI.take can infer a freq in some cases when we dont want one
            if isinstance(key, list) or (
                isinstance(key, type(self))
                # "Index" has no attribute "freq"
                and key.freq is None  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
            ):
                # error: "Index" has no attribute "_with_freq"; maybe "_with_infer"?
                keyarr = keyarr._with_freq(None)  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]

        return keyarr, indexer

    def _raise_if_missing(
        self, key: Index, indexer: npt.NDArray[np.intp], axis_name: str_t
    ) -> None:
        """
        Check that indexer can be used to return a result.

        e.g. at least one element was found,
        unless the list of keys was actually empty.

        Parameters
        ----------
        key : Index
            Targeted labels (only used to show correct error message).
        indexer: np.ndarray[np.intp]
            Indices corresponding to the key,
            (with -1 indicating not found).
        axis_name : str

        Raises
        ------
        KeyError
            If at least one key was requested but none was found.
        """
        if len(key) == 0:
            return

        # Count missing values
        missing_mask = indexer < 0
        nmissing = missing_mask.sum()

        if nmissing:
            if nmissing == len(indexer):
                raise KeyError(f"None of [{key}] are in the [{axis_name}]")

            not_found = list(ensure_index(key)[missing_mask.nonzero()[0]].unique())
            raise KeyError(f"{not_found} not in index")

    @overload
    def _get_indexer_non_comparable(
        self, target: Index, method: str_t | None, unique: Literal[True] = ...
    ) -> npt.NDArray[np.intp]: ...

    @overload
    def _get_indexer_non_comparable(
        self, target: Index, method: str_t | None, unique: Literal[False]
    ) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]: ...

    @overload
    def _get_indexer_non_comparable(
        self, target: Index, method: str_t | None, unique: bool = True
    ) -> npt.NDArray[np.intp] | tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]: ...

    @final
    def _get_indexer_non_comparable(
        self, target: Index, method: str_t | None, unique: bool = True
    ) -> npt.NDArray[np.intp] | tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]:
        """
        Called from get_indexer or get_indexer_non_unique when the target
        is of a non-comparable dtype.

        For get_indexer lookups with method=None, get_indexer is an _equality_
        check, so non-comparable dtypes mean we will always have no matches.

        For get_indexer lookups with a method, get_indexer is an _inequality_
        check, so non-comparable dtypes mean we will always raise TypeError.

        Parameters
        ----------
        target : Index
        method : str or None
        unique : bool, default True
            * True if called from get_indexer.
            * False if called from get_indexer_non_unique.

        Raises
        ------
        TypeError
            If doing an inequality check, i.e. method is not None.
        """
        if method is not None:
            other_dtype = _unpack_nested_dtype(target)
            raise TypeError(f"Cannot compare dtypes {self.dtype} and {other_dtype}")

        no_matches = -1 * np.ones(target.shape, dtype=np.intp)
        if unique:
            # This is for get_indexer
            return no_matches
        else:
            # This is for get_indexer_non_unique
            missing = np.arange(len(target), dtype=np.intp)
            return no_matches, missing

    @property
    def _index_as_unique(self) -> bool:
        """
        Whether we should treat this as unique for the sake of
        get_indexer vs get_indexer_non_unique.

        For IntervalIndex compat.
        """
        return self.is_unique

    _requires_unique_msg = "Reindexing only valid with uniquely valued Index objects"

    @final
    def _maybe_downcast_for_indexing(self, other: Index) -> tuple[Index, Index]:
        """
        When dealing with an object-dtype Index and a non-object Index, see
        if we can upcast the object-dtype one to improve performance.
        """

        if isinstance(self, ABCDatetimeIndex) and isinstance(other, ABCDatetimeIndex):
            if (
                self.tz is not None
                and other.tz is not None
                and not tz_compare(self.tz, other.tz)
            ):
                # standardize on UTC
                return self.tz_convert("UTC"), other.tz_convert("UTC")

        elif self.inferred_type == "date" and isinstance(other, ABCDatetimeIndex):
            try:
                result = type(other)(self)
            except ValueError:
                # e.g. out of bounds, or dates mixed with tz-aware Timestamps
                return self, other
            else:
                if self.is_unique and not result.is_unique:
                    return self, other
                warnings.warn(
                    # GH#62158 deprecate special-case treatment of date objects
                    "Indexing a DatetimeIndex with a sequence of datetime.date "
                    "objects is deprecated. Use Timestamp objects instead.",
                    Pandas4Warning,
                    stacklevel=find_stack_level(),
                )
                return result, other
        elif self.inferred_type == "timedelta" and isinstance(other, ABCTimedeltaIndex):
            # TODO: we dont have tests that get here
            return type(other)(self), other

        elif self.dtype.kind == "u" and other.dtype.kind == "i":
            # GH#41873
            # numpy uint can't hold the NAs of a masked/arrow target
            if self._can_hold_na or not other.hasnans:
                # lookup min/max as they may be cached
                other_min = other.min()
                if checknull(other_min):
                    # empty or all-NA: nothing to lose; leave an empty numpy other
                    #  uncast so join result dtypes are unchanged
                    can_cast = other._can_hold_na
                else:
                    # the max check keeps the cast from wrapping out-of-range keys
                    can_cast = other_min >= 0 and (  # type: ignore[operator]  # ty: ignore[unsupported-operator]
                        other.dtype.itemsize <= self.dtype.itemsize  # type: ignore[union-attr]  # ty: ignore[missing-union-attribute]
                        or other.max() < 2 ** (8 * self.dtype.itemsize)  # type: ignore[union-attr]  # ty: ignore[missing-union-attribute]
                    )
                if can_cast:
                    return self, other.astype(self.dtype)

        elif self._is_multi and not other._is_multi:
            try:
                # "Type[Index]" has no attribute "from_tuples"
                other_mi = type(self).from_tuples(other)  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
            except (TypeError, ValueError):
                other_mi = None
            if other_mi is not None and other_mi.nlevels == self.nlevels:
                other = other_mi  # ty: ignore[unsound-assignment]
            else:
                # let's instead try with a straight Index, so tuples of a
                #  different length can't match on a prefix, GH#50293
                self = Index(self._values, copy=False)

        if not is_object_dtype(self.dtype) and is_object_dtype(other.dtype):
            # Reverse op so we dont need to re-implement on the subclasses
            other, self = other._maybe_downcast_for_indexing(self)  # ty: ignore[unsound-assignment]

        return self, other  # ty: ignore[unsound-return]

    @final
    def _find_common_type_compat(self, target: Any) -> DtypeObj:
        """
        Implementation of find_common_type that adjusts for Index-specific
        special cases.
        """
        target_dtype, _ = infer_dtype_from(target)

        if isinstance(target, tuple):
            # GH#54385
            return np.dtype(object)

        if using_string_dtype():
            # special case: if left or right is a zero-length RangeIndex or
            # Index[object], those can be created by the default empty constructors
            # -> for that case ignore this dtype and always return the other
            # (https://github.com/pandas-dev/pandas/pull/60797)
            from pandas.core.indexes.range import RangeIndex

            if len(self) == 0 and (
                isinstance(self, RangeIndex) or self.dtype == np.object_
            ):
                return target_dtype
            if (
                isinstance(target, Index)
                and len(target) == 0
                and (isinstance(target, RangeIndex) or target_dtype == np.object_)
            ):
                return self.dtype

        # special case: if one dtype is uint64 and the other a signed int, return object
        # See https://github.com/pandas-dev/pandas/issues/26778 for discussion
        # Now it's:
        # * float | [u]int -> float
        # * uint64 | signed int  -> object
        # We may change union(float | [u]int) to go to object.
        if self.dtype == "uint64" or target_dtype == "uint64":
            if is_signed_integer_dtype(self.dtype) or is_signed_integer_dtype(
                target_dtype
            ):
                return _dtype_obj

        dtype = find_result_type(self.dtype, target)
        dtype = common_dtype_categorical_compat([self, target], dtype)
        return dtype

    @final
    def _should_compare(self, other: Index) -> bool:
        """
        Check if `self == other` can ever have non-False entries.
        """

        # NB: we use inferred_type rather than is_bool_dtype to catch
        #  object_dtype_of_bool and categorical[object_dtype_of_bool] cases
        if (
            other.inferred_type == "boolean" and is_any_real_numeric_dtype(self.dtype)
        ) or (
            self.inferred_type == "boolean" and is_any_real_numeric_dtype(other.dtype)
        ):
            # GH#16877 Treat boolean labels passed to a numeric index as not
            #  found. Without this fix False and True would be treated as 0 and 1
            #  respectively.
            return False

        dtype = _unpack_nested_dtype(other)
        return (
            self._is_comparable_dtype(dtype)
            or is_object_dtype(dtype)
            or is_string_dtype(dtype)
        )

    def _is_comparable_dtype(self, dtype: DtypeObj) -> bool:
        """
        Can we compare values of the given dtype to our own?
        """
        if self.dtype.kind == "b":
            return dtype.kind == "b"
        elif is_numeric_dtype(self.dtype):
            return is_numeric_dtype(dtype)
        # TODO: this was written assuming we only get here with object-dtype,
        #  which is no longer correct. Can we specialize for EA?
        return True

    @final
    def groupby(self, values: Axes) -> PrettyDict[Hashable, Index]:
        """
        Group the index labels by a given array of values.

        Parameters
        ----------
        values : array
            Values used to determine the groups.

        Returns
        -------
        dict
            {group name -> group labels}
        """
        # TODO: if we are a MultiIndex, we can do better
        # that converting to tuples
        if isinstance(values, ABCMultiIndex):
            values = values._values
        values = Categorical(values)
        result = values._reverse_indexer()

        # map to the label
        result = {k: self.take(v) for k, v in result.items()}  # type: ignore[misc]

        return PrettyDict(result)  # type: ignore[arg-type]

    def map(
        self,
        mapper: Callable[..., Any] | Mapping[Any, Any] | Series,
        na_action: Literal["ignore"] | None = None,
    ) -> Index:
        """
        Map values using an input mapping or function.

        Applies a function, dict, or Series to each element of the Index,
        returning a new Index (or MultiIndex if tuples are returned).

        Parameters
        ----------
        mapper : function, dict, or Series
            Mapping correspondence.
        na_action : {None, 'ignore'}
            If 'ignore', propagate NA values, without passing them to the
            mapping correspondence.

        Returns
        -------
        Union[Index, MultiIndex]
            The output of the mapping function applied to the index.
            If the function returns a tuple with more than one element
            a MultiIndex will be returned.

        See Also
        --------
        Index.where : Replace values where the condition is False.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3])
        >>> idx.map({1: "a", 2: "b", 3: "c"})
        Index(['a', 'b', 'c'], dtype='str')

        Using `map` with a function:

        >>> idx = pd.Index([1, 2, 3])
        >>> idx.map("I am a {}".format)
        Index(['I am a 1', 'I am a 2', 'I am a 3'], dtype='str')

        >>> idx = pd.Index(["a", "b", "c"])
        >>> idx.map(lambda x: x.upper())
        Index(['A', 'B', 'C'], dtype='str')
        """
        from pandas.core.indexes.multi import MultiIndex

        new_values = self._map_values(mapper, na_action=na_action)  # type: ignore[no-untyped-call]

        # we can return a MultiIndex
        if new_values.size and isinstance(new_values[0], tuple):
            width = len(new_values[0])
            # non-tuples or tuples of different lengths give a flat Index, GH#50293
            if all(
                isinstance(val, tuple) and len(val) == width
                for val in new_values[~isna(new_values)]
            ):
                # unlike an ndarray, list input accepts NA entries
                result = MultiIndex.from_tuples(new_values.tolist())
                if isinstance(self, MultiIndex):
                    # only keep names if the number of levels is unchanged, GH#24800
                    if self.nlevels == result.nlevels:
                        result.names = self.names
                elif self.name is not None:
                    result.names = [self.name] * result.nlevels
                return result

        dtype = None
        if not new_values.size:
            # empty
            dtype = self.dtype
        elif isinstance(new_values, Categorical):
            # cast_pointwise_result is unnecessary
            dtype = new_values.dtype
        else:
            if isinstance(self, MultiIndex):
                arr = self[:0].to_flat_index().array
            else:
                arr = self[:0].array
            # e.g. if we are floating and new_values is all ints, then we
            #  don't want to cast back to floating.  But if we are UInt64
            #  and new_values is all ints, we want to try.
            new_values = arr._cast_pointwise_result(new_values)
            dtype = new_values.dtype
        return Index(new_values, dtype=dtype, copy=False, name=self.name)

    def replace(
        self, to_replace: Any = None, value: Any = lib.no_default, regex: Any = False
    ) -> Index:
        """
        Replace values in the Index.

        Replace values given in `to_replace` with `value`. Values of the Index
        that are not in `to_replace` are left unchanged.

        Parameters
        ----------
        to_replace : str, regex, list, dict, Series, scalar, or None, default None
            The value(s) to be replaced. If a dict is provided, `value` must be omitted.
        value : scalar, list, str, regex, or None, optional
            The value to replace occurrences of `to_replace` with. If not given,
            `to_replace` or `regex` must be dict-like; ``None`` is not the same
            as omitting it.
        regex : bool or same types as `to_replace`, default False
            Whether to interpret `to_replace` and/or `value` as regular expressions.

        Returns
        -------
        Index
            Index with replaced values.

        See Also
        --------
        Series.replace : Replace values in a Series.
        DataFrame.replace : Replace values in a DataFrame.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3, 4, 5])
        >>> idx.replace(3, 30)
        Index([1, 2, 30, 4, 5], dtype='int64')
        """
        if self._is_multi:
            raise NotImplementedError("replace is not implemented for MultiIndex")

        from pandas import Series

        # Pass pandas objects (not their underlying arrays) so that CoW
        #  references are tracked in the no-copy cases (GH#65265).
        ser = Series(self, copy=False)
        replaced = ser.replace(to_replace, value, regex=regex)

        return Index(replaced, dtype=replaced.dtype, name=self.name, copy=False)

    # TODO: De-duplicate with map, xref GH#32349
    @final
    def _transform_index(
        self, func: Callable[..., Any], *, level: int | None = None
    ) -> Index:
        """
        Apply function to all values found in index.

        This includes transforming multiindex entries separately.
        Only apply function to one level of the MultiIndex if level is specified.
        """
        if isinstance(self, ABCMultiIndex):
            values = [
                (
                    self.get_level_values(i).map(func)
                    if i == level or level is None
                    else self.get_level_values(i)
                )
                for i in range(self.nlevels)
            ]
            return type(self).from_arrays(values)
        else:
            items = [func(x) for x in self]
            if not items:
                return Index(
                    items, dtype=self.dtype, name=self.name, tupleize_cols=False
                )
            new_values = self.array._cast_pointwise_result(items)
            return Index(
                new_values,
                dtype=new_values.dtype,
                copy=False,
                name=self.name,
                tupleize_cols=False,
            )

    def isin(
        self, values: Axes | set[Any], level: str_t | int | None = None
    ) -> npt.NDArray[np.bool_]:
        """
        Return a boolean array where the index values are in `values`.

        Compute boolean array of whether each index value is found in the
        passed set of values. The length of the returned boolean array matches
        the length of the index.

        Parameters
        ----------
        values : set or list-like
            Sought values.
        level : str or int, optional
            Name or position of the index level to use (if the index is a
            `MultiIndex`).

        Returns
        -------
        np.ndarray[bool]
            NumPy array of boolean values.

        See Also
        --------
        Series.isin : Same for Series.
        DataFrame.isin : Same method for DataFrames.

        Notes
        -----
        In the case of `MultiIndex` you must either specify `values` as a
        list-like object containing tuples that are the same length as the
        number of levels, or specify `level`. Otherwise it will raise a
        ``ValueError``.

        If `level` is specified:

        - if it is the name of one *and only one* index level, use that level;
        - otherwise it should be a number indicating level position.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3])
        >>> idx
        Index([1, 2, 3], dtype='int64')

        Check whether each index value in a list of values.

        >>> idx.isin([1, 4])
        array([ True, False, False])

        >>> midx = pd.MultiIndex.from_arrays(
        ...     [[1, 2, 3], ["red", "blue", "green"]], names=["number", "color"]
        ... )
        >>> midx
        MultiIndex([(1,   'red'),
                    (2,  'blue'),
                    (3, 'green')],
                   names=['number', 'color'])

        Check whether the strings in the 'color' level of the MultiIndex
        are in a list of colors.

        >>> midx.isin(["red", "orange", "yellow"], level="color")
        array([ True, False, False])

        To check across the levels of a MultiIndex, pass a list of tuples:

        >>> midx.isin([(1, "red"), (3, "red")])
        array([ True, False, False])
        """
        if level is not None:
            self._validate_index_level(level)
        return algos.isin(self._values, values)  # type: ignore[arg-type]  # ty: ignore[invalid-argument-type]

    def _get_string_slice(self, key: str_t) -> slice:
        # this is for partial string indexing,
        # overridden in DatetimeIndex, TimedeltaIndex and PeriodIndex
        raise NotImplementedError

    def slice_indexer(
        self,
        start: Hashable | None = None,
        end: Hashable | None = None,
        step: int | None = None,
    ) -> slice:
        """
        Compute the slice indexer for input labels and step.

        Index needs to be ordered and unique.

        Parameters
        ----------
        start : label, default None
            If None, defaults to the beginning.
        end : label, default None
            If None, defaults to the end.
        step : int, default None
            If None, defaults to 1.

        Returns
        -------
        slice
            A slice object.

        Raises
        ------
        KeyError : If key does not exist, or key is not unique and index is
            not ordered.

        See Also
        --------
        Index.slice_locs : Computes slice locations for input labels.
        Index.get_slice_bound : Retrieves slice bound that corresponds to given label.

        Notes
        -----
        This function assumes that the data is sorted, so use at your own peril.

        Examples
        --------
        This is a method on all index types. For example you can do:

        >>> idx = pd.Index(list("abcd"))
        >>> idx.slice_indexer(start="b", end="c")
        slice(1, 3, None)

        >>> idx = pd.MultiIndex.from_arrays([list("abcd"), list("efgh")])
        >>> idx.slice_indexer(start="b", end=("c", "g"))
        slice(1, 3, None)
        """
        start_slice, end_slice = self.slice_locs(start, end, step=step)

        # return a slice
        if not is_scalar(start_slice):
            raise AssertionError("Start slice bound is non-scalar")
        if not is_scalar(end_slice):
            raise AssertionError("End slice bound is non-scalar")

        return slice(start_slice, end_slice, step)

    def _maybe_cast_indexer(self, key: Hashable) -> Hashable:
        """
        If we have a float key and are not a floating index, then try to cast
        to an int if equivalent.
        """
        if (
            is_float(key)
            and np.isnan(key)
            and isinstance(self.dtype, FloatingDtype)
            and is_nan_na()
        ):
            # TODO: better place to do this?
            key = self.dtype.na_value
        return key

    def _maybe_cast_listlike_indexer(self, target: Axes) -> Index:
        """
        Analogue to maybe_cast_indexer for get_indexer instead of get_loc.
        """
        target_index = ensure_index(target, tupleize_list=False)
        if (
            not hasattr(target, "dtype")
            and self.dtype == object
            and target_index.dtype == "string"
        ):
            # If we started with a list-like, avoid inference to string dtype if self
            # is object dtype (coercing to string dtype will alter the missing values)
            target_index = Index(target, dtype=self.dtype)
        elif (
            not hasattr(target, "dtype")
            and isinstance(self.dtype, StringDtype)
            and self.dtype.na_value is np.nan
            and using_string_dtype()
        ):
            # Fill missing values to ensure consistent missing value representation
            target_index = target_index.fillna(np.nan)
        return target_index

    @final
    def _validate_indexer(
        self,
        form: Literal["positional", "slice"],
        key: object,
        kind: Literal["getitem", "iloc"],
    ) -> None:
        """
        If we are positional indexer, validate that we have appropriate
        typed bounds must be an integer.
        """
        if not lib.is_int_or_none(key):
            self._raise_invalid_indexer(form, key)

    def _maybe_cast_slice_bound(self, label: Hashable, side: str_t) -> Hashable:
        """
        This function should be overloaded in subclasses that allow non-trivial
        casting on label-slice bounds, e.g. datetime-like indices allowing
        strings containing formatted datetimes.

        Parameters
        ----------
        label : object
        side : {'left', 'right'}

        Returns
        -------
        label : object

        Notes
        -----
        Value of `side` parameter should be validated in caller.
        """

        # We are a plain index here (sub-class override this method if they
        # wish to have special treatment for floats/ints, e.g. datetimelike Indexes

        if is_numeric_dtype(self.dtype):
            return self._maybe_cast_indexer(label)

        return label

    def _searchsorted_monotonic(
        self, label: Hashable, side: Literal["left", "right"] = "left"
    ) -> int:
        if self.is_monotonic_increasing:
            return self.searchsorted(label, side=side)  # type: ignore[call-overload]  # ty: ignore[no-matching-overload, unsound-return]
        elif self.is_monotonic_decreasing:
            # np.searchsorted expects ascending sort order, have to reverse
            # everything for it to work (element ordering, search side and
            # resulting value).
            pos = self[::-1].searchsorted(  # type: ignore[call-overload]
                label,
                side="right" if side == "left" else "left",
            )  # ty: ignore[no-matching-overload]
            return maybe_unbox_numpy_scalar(len(self) - pos)  # ty: ignore[unsound-return]

        raise ValueError("index must be monotonic increasing or decreasing")

    def get_slice_bound(self, label: Hashable, side: Literal["left", "right"]) -> int:
        """
        Calculate slice bound that corresponds to given label.

        Returns leftmost (one-past-the-rightmost if ``side=='right'``) position
        of given label.

        Parameters
        ----------
        label : object
            The label for which to calculate the slice bound.
        side : {'left', 'right'}
            if 'left' return leftmost position of given label.
            if 'right' return one-past-the-rightmost position of given label.

        Returns
        -------
        int
            Index of label.

        See Also
        --------
        Index.get_loc : Get integer location, slice or boolean mask for requested
            label.

        Examples
        --------
        >>> idx = pd.RangeIndex(5)
        >>> idx.get_slice_bound(3, "left")
        3

        >>> idx.get_slice_bound(3, "right")
        4

        If ``label`` is non-unique in the index, an error will be raised.

        >>> idx_duplicate = pd.Index(["a", "b", "a", "c", "d"])
        >>> idx_duplicate.get_slice_bound("a", "left")
        Traceback (most recent call last):
        KeyError: Cannot get left slice bound for non-unique label: 'a'
        """

        if side not in ("left", "right"):
            raise ValueError(
                "Invalid value for side kwarg, must be either "
                f"'left' or 'right': {side}"
            )

        original_label = label

        # For datetime indices label may be a string that has to be converted
        # to datetime boundary according to its resolution.
        label = self._maybe_cast_slice_bound(label, side)

        # we need to look up the label
        try:
            slc = self.get_loc(label)
        except KeyError:
            try:
                return self._searchsorted_monotonic(label, side)
            except ValueError:
                if is_integer(original_label) or is_float(original_label):
                    if isinstance(self.dtype, CategoricalDtype):
                        values = self.dtype.categories
                    else:
                        values = self
                    try:
                        values < original_label
                    except TypeError as err:
                        # sorting would not make the bound comparable
                        self._raise_invalid_indexer("slice", original_label, err)
                raise KeyError(
                    f"Cannot get {side} slice bound for non-monotonic index "
                    f"with a missing label {original_label!r}. "
                    "Either sort the index or specify an existing label."
                ) from None
            except TypeError as err:
                if isinstance(self.dtype, CategoricalDtype):
                    raise TypeError(
                        f"Cannot slice {type(self).__name__} with bound "
                        f"{original_label!r}: it is not one of the categories."
                    ) from err
                # label is not comparable with the index values
                self._raise_invalid_indexer("slice", original_label, err)

        if isinstance(slc, np.ndarray):  # ty: ignore[possibly-unresolved-reference]
            # get_loc may return a boolean array, which
            # is OK as long as they are representable by a slice.
            assert is_bool_dtype(slc.dtype)  # ty: ignore[possibly-unresolved-reference]
            slc = lib.maybe_booleans_to_slice(slc.view("u1"))  # type: ignore[assignment]  # ty: ignore[possibly-unresolved-reference]
            if isinstance(slc, np.ndarray):
                raise KeyError(
                    f"Cannot get {side} slice bound for non-unique "
                    f"label: {original_label!r}"
                )

        if isinstance(slc, slice):  # ty: ignore[possibly-unresolved-reference]
            if side == "left":
                return slc.start  # ty: ignore[possibly-unresolved-reference, unsound-return]
            else:
                return slc.stop  # ty: ignore[possibly-unresolved-reference, unsound-return]
        elif side == "right":
            return slc + 1  # ty: ignore[possibly-unresolved-reference]
        else:
            return slc  # ty: ignore[possibly-unresolved-reference]

    def slice_locs(
        self,
        start: SliceType = None,
        end: SliceType = None,
        step: int | None = None,
    ) -> tuple[int, int]:
        """
        Compute slice locations for input labels.

        This method determines the integer start and end positions for a
        label-based slice, which is useful for translating label-based
        slicing into positional slicing on the underlying data.

        Parameters
        ----------
        start : label, default None
            If None, defaults to the beginning.
        end : label, default None
            If None, defaults to the end.
        step : int, defaults None
            If None, defaults to 1. Only the sign is used: a negative ``step``
            gives bounds for a reversed slice.

        Returns
        -------
        tuple[int, int]
            Returns a tuple of two integers representing the slice locations for the
            input labels within the index. Use them together with ``step``, as
            ``slice(start, end, step)``.

        See Also
        --------
        Index.get_loc : Get location for a single label.
        Index.get_slice_bound : Calculate the slice bound for a single label;
            used internally by ``slice_locs`` for each of ``start`` and ``end``.
        Index.slice_indexer : Compute the slice for input labels, including
            ``step``.

        Notes
        -----
        This method only works if the index is monotonic or unique.

        If ``start`` or ``end`` is not present in a monotonic index, the
        returned position is the insertion point that preserves ordering
        (analogous to :func:`numpy.searchsorted`); no error is raised. If the
        index is not monotonic and the label is missing, a ``KeyError`` is
        raised.

        Examples
        --------
        >>> idx = pd.Index(list("abcd"))
        >>> idx.slice_locs(start="b", end="c")
        (1, 3)

        ``start`` and ``end`` need not be present in the index; for a
        monotonic index they are mapped to the appropriate insertion
        positions:

        >>> idx = pd.Index(list("bcde"))
        >>> idx.slice_locs(start="a", end="c")
        (0, 2)

        ``step`` only sets the direction; apply it to the returned bounds:

        >>> idx = pd.Index(list("abcde"))
        >>> idx.slice_locs(start="b", end="d", step=2)
        (1, 4)
        >>> idx[1:4:2]
        Index(['b', 'd'], dtype='str')
        >>> idx.slice_locs(start="d", end="b", step=-1)
        (3, 0)
        >>> idx[3:0:-1]
        Index(['d', 'c', 'b'], dtype='str')
        """
        inc = step is None or step >= 0

        if not inc:
            # If it's a reverse slice, temporarily swap bounds.
            start, end = end, start

        # GH 16785: raise on a naive bound mixed with an aware one; two aware
        # bounds may differ in tz (GH#29856)
        if isinstance(start, (str, datetime)) and isinstance(end, (str, datetime)):
            try:
                tz_start = _slice_bound_tzinfo(start)
                tz_end = _slice_bound_tzinfo(end)
            except (ValueError, TypeError):
                pass
            else:
                if (tz_start is None) != (tz_end is None):
                    raise ValueError(
                        "Both dates must be either timezone-aware or timezone-naive"
                    )

        start_slice = None
        if start is not None:
            start_slice = self.get_slice_bound(start, "left")
        if start_slice is None:
            start_slice = 0

        end_slice = None
        if end is not None:
            end_slice = self.get_slice_bound(end, "right")
        if end_slice is None:
            end_slice = len(self)

        if not inc:
            # Bounds at this moment are swapped, swap them back and shift by 1.
            #
            # slice_locs('B', 'A', step=-1): s='B', e='A'
            #
            #              s='A'                 e='B'
            # AFTER SWAP:    |                     |
            #                v ------------------> V
            #           -----------------------------------
            #           | | |A|A|A|A| | | | | |B|B| | | | |
            #           -----------------------------------
            #              ^ <------------------ ^
            # SHOULD BE:   |                     |
            #           end=s-1              start=e-1
            #
            end_slice, start_slice = start_slice - 1, end_slice - 1

            # i == -1 triggers ``len(self) + i`` selection that points to the
            # last element, not before-the-first one, subtracting len(self)
            # compensates that.
            if end_slice == -1:
                end_slice -= len(self)
            if start_slice == -1:
                start_slice -= len(self)

        start_slice = maybe_unbox_numpy_scalar(start_slice)
        end_slice = maybe_unbox_numpy_scalar(end_slice)
        return start_slice, end_slice  # ty: ignore[unsound-return]

    def delete(
        self, loc: int | np.integer | list[int] | npt.NDArray[np.integer]
    ) -> Self:
        """
        Make new Index with passed location(-s) deleted.

        Returns a new Index with the entries at the given positional
        location(s) removed. The original Index is not modified.

        Parameters
        ----------
        loc : int or list of int
            Location of item(-s) which will be deleted.
            Use a list of locations to delete more than one value at the same time.

        Returns
        -------
        Index
            Will be same type as self, except for RangeIndex.

        See Also
        --------
        numpy.delete : Delete any rows and column from NumPy array (ndarray).

        Examples
        --------
        >>> idx = pd.Index(["a", "b", "c"])
        >>> idx.delete(1)
        Index(['a', 'c'], dtype='str')

        >>> idx = pd.Index(["a", "b", "c"])
        >>> idx.delete([0, 2])
        Index(['b'], dtype='str')
        """
        values = self._values
        res_values: ArrayLike
        if isinstance(values, np.ndarray):
            # TODO(__array_function__): special casing will be unnecessary
            res_values = np.delete(values, loc)
        else:
            res_values = values.delete(loc)

        # _constructor so RangeIndex-> Index with an int64 dtype
        return self._constructor._simple_new(res_values, name=self.name)

    def insert(self, loc: int, item: Hashable) -> Index:
        """
        Make new Index inserting new item at location.

        Follows Python numpy.insert semantics for negative values.

        Parameters
        ----------
        loc : int
            The integer location where the new item will be inserted.
        item : object
            The new item to be inserted into the Index.

        Returns
        -------
        Index
            Returns a new Index object resulting from inserting the specified item at
            the specified location within the original Index.

        See Also
        --------
        Index.append : Append a collection of Indexes together.

        Examples
        --------
        >>> idx = pd.Index(["a", "b", "c"])
        >>> idx.insert(1, "x")
        Index(['a', 'x', 'b', 'c'], dtype='str')
        """
        item = lib.item_from_zerodim(item)  # ty: ignore[unsound-assignment]
        if is_valid_na_for_dtype(item, self.dtype) and self.dtype != object:
            item = self._na_value

        arr = self._values

        if using_string_dtype() and len(self) == 0 and self.dtype == np.object_:
            # special case: if we are an empty object-dtype Index, also
            # take into account the inserted item for the resulting dtype
            # (https://github.com/pandas-dev/pandas/pull/60797)
            dtype = self._find_common_type_compat(item)
            if dtype != self.dtype:
                return self.astype(dtype).insert(loc, item)

        try:
            if isinstance(arr, ExtensionArray):
                res_values = arr.insert(loc, item)
                return type(self)._simple_new(res_values, name=self.name)
            else:
                item = self._validate_fill_value(item)  # ty: ignore[unsound-assignment]
        except (TypeError, ValueError, LossySetitemError):
            # e.g. trying to insert an integer into a DatetimeIndex
            #  We cannot keep the same dtype, so cast to the (often object)
            #  minimal shared dtype before doing the insert.
            dtype = self._find_common_type_compat(item)
            if dtype == self.dtype:
                # EA's might run into recursion errors if loc is invalid
                raise
            return self.astype(dtype).insert(loc, item)

        if arr.dtype != object or not isinstance(
            item, (tuple, np.datetime64, np.timedelta64)
        ):
            # with object-dtype we need to worry about numpy incorrectly casting
            # dt64/td64 to integer, also about treating tuples as sequences
            # special-casing dt64/td64 https://github.com/numpy/numpy/issues/12550
            casted = arr.dtype.type(item)
            new_values = np.insert(arr, loc, casted)

        else:
            # error: No overload variant of "insert" matches argument types
            # "ndarray[Any, Any]", "int", "None"
            new_values = np.insert(arr, loc, None)  # type: ignore[call-overload]  # ty: ignore[no-matching-overload]
            loc = loc if loc >= 0 else loc - 1
            new_values[loc] = item

        # GH#51363 stopped doing dtype inference here
        out = Index(new_values, dtype=new_values.dtype, name=self.name, copy=False)
        return out

    def drop(
        self,
        labels: Index | np.ndarray | Iterable[Hashable],
        errors: IgnoreRaise = "raise",
    ) -> Index:
        """
        Make new Index with passed list of labels deleted.

        Unlike :meth:`Index.delete`, which accepts positional indices, this
        method removes entries by their label values. The original Index is
        not modified.

        Parameters
        ----------
        labels : array-like or scalar
            Array-like object or a scalar value, representing the labels to be removed
            from the Index.
        errors : {'ignore', 'raise'}, default 'raise'
            If 'ignore', suppress error and existing labels are dropped.

        Returns
        -------
        Index
            Will be same type as self, except for RangeIndex.

        Raises
        ------
        KeyError
            If not all of the labels are found in the selected axis

        See Also
        --------
        Index.dropna : Return Index without NA/NaN values.
        Index.drop_duplicates : Return Index with duplicate values removed.

        Examples
        --------
        >>> idx = pd.Index(["a", "b", "c"])
        >>> idx.drop(["a"])
        Index(['b', 'c'], dtype='str')
        """
        if errors not in ("ignore", "raise"):
            raise ValueError("The parameter errors must be either 'ignore' or 'raise'")

        if not isinstance(labels, Index):
            # avoid materializing e.g. RangeIndex
            arr_dtype = "object" if self.dtype == "object" else None
            labels = com.index_labels_to_array(labels, dtype=arr_dtype)

        indexer = self.get_indexer_for(labels)
        mask = indexer == -1
        if mask.any():
            if errors != "ignore":
                raise KeyError(f"{labels[mask].tolist()} not found in axis")
            indexer = indexer[~mask]
        return self.delete(indexer)

    @final
    def infer_objects(self, copy: bool = True) -> Index:
        """
        If we have an object dtype, try to infer a non-object dtype.

        For an Index with ``object`` dtype, this attempts to determine a
        more specific dtype (e.g., ``int64`` or ``float64``) from the values.

        Parameters
        ----------
        copy : bool, default True
            Whether to make a copy in cases where no inference occurs.

        Returns
        -------
        Index
            An Index with a new dtype if the dtype was inferred
            or a shallow copy if the dtype could not be inferred.

        See Also
        --------
        Index.inferred_type: Return a string of the type inferred from the values.

        Examples
        --------
        >>> pd.Index(["a", 1]).infer_objects()
        Index(['a', 1], dtype='object')
        >>> pd.Index([1, 2], dtype="object").infer_objects()
        Index([1, 2], dtype='int64')
        """
        if self._is_multi:
            raise NotImplementedError(
                "infer_objects is not implemented for MultiIndex. "
                "Use index.to_frame().infer_objects() instead."
            )
        if self.dtype != object:
            return self.copy() if copy else self

        values = self._values
        values = cast("npt.NDArray[np.object_]", values)
        res_values = lib.maybe_convert_objects(
            values,
            convert_non_numeric=True,
        )
        if copy and res_values is values:
            return self.copy()
        result = Index(res_values, name=self.name, copy=False)
        if not copy and res_values is values and self._references is not None:
            result._references = self._references
            result._references.add_index_reference(result)
        return result

    @final
    def diff(self, periods: int = 1) -> Index:
        """
        Computes the difference between consecutive values in the Index object.

        If periods is greater than 1, computes the difference between values that
        are `periods` number of positions apart.

        Parameters
        ----------
        periods : int, optional
            The number of positions between the current and previous
            value to compute the difference with. Default is 1.

        Returns
        -------
        Index
            A new Index object with the computed differences.

        See Also
        --------
        Series.diff : First discrete difference of Series elements.
        DataFrame.diff : First discrete difference of element.

        Examples
        --------
        >>> import pandas as pd
        >>> idx = pd.Index([10, 20, 30, 40, 50])
        >>> idx.diff()
        Index([NaN, 10.0, 10.0, 10.0, 10.0], dtype='float64')

        """
        return Index(self.to_series().diff(periods))

    def round(self, decimals: int = 0) -> Self:
        """
        Round each value in the Index to the given number of decimals.

        Parameters
        ----------
        decimals : int, optional
            Number of decimal places to round to. If decimals is negative,
            it specifies the number of positions to the left of the decimal point.

        Returns
        -------
        Index
            A new Index with the rounded values.

        Examples
        --------
        >>> import pandas as pd
        >>> idx = pd.Index([10.1234, 20.5678, 30.9123, 40.4567, 50.7890])
        >>> idx.round(decimals=2)
        Index([10.12, 20.57, 30.91, 40.46, 50.79], dtype='float64')

        """
        return self._constructor(self.to_series().round(decimals))

    # --------------------------------------------------------------------
    # Generated Arithmetic, Comparison, and Unary Methods

    def _cmp_method(self, other: object, op: Callable[..., Any]) -> Any:
        """
        Wrapper used to dispatch comparison operations.
        """
        if (
            isinstance(other, Index)
            and self.is_(other)
            and (isinstance(self.dtype, np.dtype) or self.dtype.na_value is not NA)
        ):
            # fastpath; dtypes whose comparisons propagate pd.NA (masked, ArrowDtype,
            # string with pd.NA) take the full comparison below instead (GH#71022)
            if op in {operator.eq, operator.le, operator.ge}:
                if op is not operator.eq and self.dtype.kind == "c":
                    # GH#43770 this fastpath skips the comparison_op warning
                    nanops.warn_complex_unordered()
                arr = np.ones(len(self), dtype=bool)
                if self._can_hold_na and not isinstance(self, ABCMultiIndex):
                    # TODO: should set MultiIndex._can_hold_na = False?
                    arr[self.isna()] = False
                return arr
            elif op is operator.ne:
                arr = np.zeros(len(self), dtype=bool)
                if self._can_hold_na and not isinstance(self, ABCMultiIndex):
                    arr[self.isna()] = True
                return arr

        if isinstance(other, (np.ndarray, Index, ABCSeries, ExtensionArray)) and len(
            self
        ) != len(other):
            raise ValueError("Lengths must match to compare")

        if (
            not isinstance(self, ABCMultiIndex)
            and not isinstance(self._values, ExtensionArray)
            and self._values.dtype != object
        ):
            # MultiIndex and object dtype already treat a non-standard listlike
            # as scalar-like; for EA-backed values the warning is emitted
            # downstream by the EA (GH#62423).
            ops.maybe_warn_listlike(other)

        if not isinstance(other, ABCMultiIndex):
            other = extract_array(other, extract_numpy=True)
        else:
            other = np.asarray(other)

        result = ops.comparison_op(self._values, other, op)

        return result

    @final
    def _logical_method(self, other: object, op: Callable[..., Any]) -> Index:
        res_name = ops.get_op_result_name(self, other)  # type: ignore[no-untyped-call]

        lvalues = self._values
        rvalues = extract_array(other, extract_numpy=True, extract_range=True)

        res_values = ops.logical_op(lvalues, rvalues, op)
        return self._construct_result(res_values, name=res_name, other=other)  # type: ignore[return-value]  # ty: ignore[invalid-explicit-return]

    @final
    def _construct_result(
        self, result: ArrayLike, name: Hashable, other: object
    ) -> Index | tuple[Index, Index]:
        if isinstance(result, tuple):
            return (
                Index(result[0], name=name, dtype=result[0].dtype, copy=False),
                Index(result[1], name=name, dtype=result[1].dtype, copy=False),
            )
        return Index(result, name=name, dtype=result.dtype, copy=False)

    def _arith_method(self, other: object, op: Callable[..., Any]) -> Index:
        if (
            isinstance(other, Index)
            and is_object_dtype(other.dtype)
            and type(other) is not Index
        ):
            # We return NotImplemented for object-dtype index *subclasses* so they have
            # a chance to implement ops before we unwrap them.
            # See https://github.com/pandas-dev/pandas/issues/31109
            return NotImplemented

        return super()._arith_method(other, op)  # type: ignore[no-untyped-call]  # ty: ignore[unsound-return]

    @final
    def _unary_method(self, op: Callable[..., Any]) -> Index:
        result = ops.unary_op(self._values, op)
        return Index(result, name=self.name, copy=False)

    def __abs__(self) -> Index:
        return self._unary_method(operator.abs)

    def __neg__(self) -> Index:
        return self._unary_method(operator.neg)

    def __pos__(self) -> Index:
        return self._unary_method(operator.pos)

    def __invert__(self) -> Index:
        # GH#8875
        # bypass _unary_method so ~ still raises on object values with None
        # error: Unsupported operand type for ~ ("ExtensionArray | ndarray[...]")
        result = ~self._values  # type: ignore[operator]  # ty: ignore[unsupported-operator]
        return Index(result, name=self.name, copy=False)

    # --------------------------------------------------------------------
    # Reductions

    def any(self, *args: Any, **kwargs: Any) -> Any:
        """
        Return whether any element is Truthy.

        An empty Index will return False.

        Parameters
        ----------
        *args
            Required for compatibility with numpy.
        **kwargs
            Required for compatibility with numpy.

        Returns
        -------
        bool or array-like (if axis is specified)
            A single element array-like may be converted to bool.

        See Also
        --------
        Index.all : Return whether all elements are True.
        Series.all : Return whether all elements are True.

        Notes
        -----
        Not a Number (NaN), positive infinity and negative infinity
        evaluate to True because these are not equal to zero.

        Examples
        --------
        >>> index = pd.Index([0, 1, 2])
        >>> index.any()
        True

        >>> index = pd.Index([0, 0, 0])
        >>> index.any()
        False
        """
        nv.validate_any(args, kwargs)
        self._maybe_disable_logical_methods("any")
        vals = self._values
        if not isinstance(vals, np.ndarray):
            # i.e. EA, call _reduce instead of "any" to get TypeError instead
            #  of AttributeError
            return maybe_unbox_numpy_scalar(vals._reduce("any"))
        return maybe_unbox_numpy_scalar(np.any(vals))

    def all(self, *args: Any, **kwargs: Any) -> Any:
        """
        Return whether all elements are Truthy.

        An empty Index will return True.

        Parameters
        ----------
        *args
            Required for compatibility with numpy.
        **kwargs
            Required for compatibility with numpy.

        Returns
        -------
        bool or array-like (if axis is specified)
            A single element array-like may be converted to bool.

        See Also
        --------
        Index.any : Return whether any element in an Index is True.
        Series.any : Return whether any element in a Series is True.
        Series.all : Return whether all elements in a Series are True.

        Notes
        -----
        Not a Number (NaN), positive infinity and negative infinity
        evaluate to True because these are not equal to zero.

        Examples
        --------
        True, because nonzero integers are considered True.

        >>> pd.Index([1, 2, 3]).all()
        True

        False, because ``0`` is considered False.

        >>> pd.Index([0, 1, 2]).all()
        False
        """
        nv.validate_all(args, kwargs)
        self._maybe_disable_logical_methods("all")
        vals = self._values
        if not isinstance(vals, np.ndarray):
            # i.e. EA, call _reduce instead of "all" to get TypeError instead
            #  of AttributeError
            return maybe_unbox_numpy_scalar(vals._reduce("all"))
        return maybe_unbox_numpy_scalar(np.all(vals))

    @final
    def _maybe_disable_logical_methods(self, opname: str_t) -> None:
        """
        raise if this Index subclass does not support any or all.
        """
        if isinstance(self, ABCMultiIndex):
            raise TypeError(f"cannot perform {opname} with {type(self).__name__}")

    def argmin(
        self,
        axis: AxisInt | None = None,
        skipna: bool = True,
        *args: Any,
        **kwargs: Any,
    ) -> int:
        """
        Return int position of the smallest value in the Index.

        If the minimum is achieved in multiple locations,
        the first row position is returned.

        Parameters
        ----------
        axis : None
            Unused. Parameter needed for compatibility with DataFrame.
        skipna : bool, default True
            Exclude NA/null values. If the entire Series is NA, or if ``skipna=False``
            and there is an NA value, this method will raise a ``ValueError``.
        *args, **kwargs
            Additional arguments and keywords for compatibility with NumPy.

        Returns
        -------
        int
            Row position of the minimum value.

        See Also
        --------
        Series.argmin : Return position of the minimum value.
        Series.argmax : Return position of the maximum value.
        numpy.ndarray.argmin : Equivalent method for numpy arrays.
        Series.idxmin : Return index label of the minimum values.
        Series.idxmax : Return index label of the maximum values.

        Examples
        --------
        Consider dataset containing cereal calories

        >>> idx = pd.Index([100.0, 110.0, 120.0, 110.0])
        >>> idx
        Index([100.0, 110.0, 120.0, 110.0], dtype='float64')

        >>> idx.argmax()
        2
        >>> idx.argmin()
        0

        The maximum cereal calories is the third element and
        the minimum cereal calories is the first element,
        since index is zero-indexed.
        """
        nv.validate_argmin(args, kwargs)
        nv.validate_minmax_axis(axis)

        if not self._is_multi and self.hasnans:
            if not skipna:
                raise ValueError("Encountered an NA value with skipna=False")
            elif self._isnan.all():
                raise ValueError("Encountered all NA values")

        return super().argmin(skipna=skipna)

    def argmax(
        self,
        axis: AxisInt | None = None,
        skipna: bool = True,
        *args: Any,
        **kwargs: Any,
    ) -> int:
        """
        Return int position of the largest value in the Index.

        If the maximum is achieved in multiple locations,
        the first row position is returned.

        Parameters
        ----------
        axis : None
            Unused. Parameter needed for compatibility with DataFrame.
        skipna : bool, default True
            Exclude NA/null values. If the entire Series is NA, or if ``skipna=False``
            and there is an NA value, this method will raise a ``ValueError``.
        *args, **kwargs
            Additional arguments and keywords for compatibility with NumPy.

        Returns
        -------
        int
            Row position of the maximum value.

        See Also
        --------
        Series.argmax : Return position of the maximum value.
        Series.argmin : Return position of the minimum value.
        numpy.ndarray.argmax : Equivalent method for numpy arrays.
        Series.idxmax : Return index label of the maximum values.
        Series.idxmin : Return index label of the minimum values.

        Examples
        --------
        Consider dataset containing cereal calories

        >>> idx = pd.Index([100.0, 110.0, 120.0, 110.0])
        >>> idx
        Index([100.0, 110.0, 120.0, 110.0], dtype='float64')

        >>> idx.argmax()
        2
        >>> idx.argmin()
        0

        The maximum cereal calories is the third element and
        the minimum cereal calories is the first element,
        since index is zero-indexed.
        """
        nv.validate_argmax(args, kwargs)
        nv.validate_minmax_axis(axis)

        if not self._is_multi and self.hasnans:
            if not skipna:
                raise ValueError("Encountered an NA value with skipna=False")
            elif self._isnan.all():
                raise ValueError("Encountered all NA values")
        return super().argmax(skipna=skipna)

    def min(
        self,
        axis: AxisInt | None = None,
        skipna: bool = True,
        *args: Any,
        **kwargs: Any,
    ) -> object:
        """
        Return the minimum value of the Index.

        The minimum is computed by comparing all values in the Index.
        NA/null values are excluded by default.

        Parameters
        ----------
        axis : {None}
            Dummy argument for consistency with Series.
        skipna : bool, default True
            Exclude NA/null values when showing the result.
        *args, **kwargs
            Additional arguments and keywords for compatibility with NumPy.

        Returns
        -------
        scalar
            Minimum value.

        See Also
        --------
        Index.max : Return the maximum value of the object.
        Series.min : Return the minimum value in a Series.
        DataFrame.min : Return the minimum values in a DataFrame.

        Examples
        --------
        >>> idx = pd.Index([3, 2, 1])
        >>> idx.min()
        1

        >>> idx = pd.Index(["c", "b", "a"])
        >>> idx.min()
        'a'

        For a MultiIndex, the minimum is determined lexicographically.

        >>> idx = pd.MultiIndex.from_product([("a", "b"), (2, 1)])
        >>> idx.min()
        ('a', 1)
        """
        nv.validate_min(args, kwargs)
        nv.validate_minmax_axis(axis)

        if not len(self):
            if self.dtype.kind == "c":
                # GH#43770 the early returns skip the nanops warning
                nanops.warn_complex_unordered()
            return self._na_value

        if len(self) and self.is_monotonic_increasing:
            # quick check
            first = self[0]
            if not isna(first):
                return maybe_unbox_numpy_scalar(first, object_with_dtype=self)

        if not self._is_multi and self.hasnans:
            # Take advantage of cache
            mask = self._isnan
            if not skipna or mask.all():
                if self.dtype.kind == "c":
                    nanops.warn_complex_unordered()
                return self._na_value

        if not self._is_multi and not isinstance(self._values, np.ndarray):
            return maybe_unbox_numpy_scalar(
                self._values._reduce(name="min", skipna=skipna), object_with_dtype=self
            )

        return maybe_unbox_numpy_scalar(
            nanops.nanmin(self._values, skipna=skipna),  # ty: ignore[invalid-argument-type]
            object_with_dtype=self,
        )

    def max(
        self,
        axis: AxisInt | None = None,
        skipna: bool = True,
        *args: Any,
        **kwargs: Any,
    ) -> object:
        """
        Return the maximum value of the Index.

        The maximum is computed by comparing all values in the Index.
        NA/null values are excluded by default.

        Parameters
        ----------
        axis : int, optional
            For compatibility with NumPy. Only 0 or None are allowed.
        skipna : bool, default True
            Exclude NA/null values when showing the result.
        *args, **kwargs
            Additional arguments and keywords for compatibility with NumPy.

        Returns
        -------
        scalar
            Maximum value.

        See Also
        --------
        Index.min : Return the minimum value in an Index.
        Series.max : Return the maximum value in a Series.
        DataFrame.max : Return the maximum values in a DataFrame.

        Examples
        --------
        >>> idx = pd.Index([3, 2, 1])
        >>> idx.max()
        3

        >>> idx = pd.Index(["c", "b", "a"])
        >>> idx.max()
        'c'

        For a MultiIndex, the maximum is determined lexicographically.

        >>> idx = pd.MultiIndex.from_product([("a", "b"), (2, 1)])
        >>> idx.max()
        ('b', 2)
        """

        nv.validate_max(args, kwargs)
        nv.validate_minmax_axis(axis)

        if not len(self):
            if self.dtype.kind == "c":
                # GH#43770 the early returns skip the nanops warning
                nanops.warn_complex_unordered()
            return self._na_value

        if len(self) and self.is_monotonic_increasing:
            # quick check
            last = self[-1]
            if not isna(last):
                return maybe_unbox_numpy_scalar(last, object_with_dtype=self)

        if not self._is_multi and self.hasnans:
            # Take advantage of cache
            mask = self._isnan
            if not skipna or mask.all():
                if self.dtype.kind == "c":
                    nanops.warn_complex_unordered()
                return maybe_unbox_numpy_scalar(self._na_value)

        if not self._is_multi and not isinstance(self._values, np.ndarray):
            return maybe_unbox_numpy_scalar(
                self._values._reduce(name="max", skipna=skipna), object_with_dtype=self
            )

        return maybe_unbox_numpy_scalar(
            nanops.nanmax(self._values, skipna=skipna),  # ty: ignore[invalid-argument-type]
            object_with_dtype=self,
        )

    @final
    def _validate_numpy_reduction(
        self,
        name: str_t,
        validate: Callable[..., None],
        axis: AxisInt | None,
        numpy_kwargs: dict[str_t, Any],
        **op_kwargs: Any,
    ) -> Any:
        """
        Validate numpy-compat arguments, or return the deprecated numpy result.

        Returns ``lib.no_default`` when the caller should compute its own result.
        """
        if "out" in numpy_kwargs:
            # numpy always passes ``out``, so this may be np.<name>(index)
            result = self._deprecated_numpy_reduction(
                name, axis, numpy_kwargs, **op_kwargs
            )
            if result is not lib.no_default:
                return result
        validate((), numpy_kwargs, fname=name)
        nv.validate_minmax_axis(axis)
        return lib.no_default

    @final
    def _deprecated_numpy_reduction(
        self,
        name: str_t,
        axis: AxisInt | None,
        numpy_kwargs: dict[str_t, Any],
        **op_kwargs: Any,
    ) -> Any:
        """
        Return numpy's old result for ``np.<name>(index)``, or ``lib.no_default``.

        Before GH#50021 numpy did not call the Index method, so did not skip
        missing values and accepted numpy-only keywords.
        """
        if self._is_multi:
            return lib.no_default
        changed = {
            key: val
            for key, val in numpy_kwargs.items()
            if val is not None and val is not False
        }
        if (
            not changed
            and not self.hasnans
            and not isinstance(self.dtype, CategoricalDtype)
        ):
            # numpy computes mean/std/var on numeric categoricals; Categorical raises
            return lib.no_default
        try:
            if name in ("sum", "prod"):
                # the call numpy made when Index had no sum/prod
                ufunc = np.add if name == "sum" else np.multiply
                reduce_kwargs: dict[str_t, Any] = {
                    "axis": axis,
                    "dtype": None,
                    **changed,
                }
                result = ufunc.reduce(self._values, **reduce_kwargs)
                result = maybe_unbox_numpy_scalar(
                    lib.item_from_zerodim(result), object_with_dtype=self
                )
            else:
                result = getattr(np, name)(
                    np.asarray(self), axis=axis, **changed, **op_kwargs
                )
        except TypeError:
            # numpy raised here too, so there is no behavior to keep
            return lib.no_default

        # find_stack_level stops at the numpy function that called the method
        stacklevel = find_stack_level()
        frame = sys._getframe(stacklevel - 1)
        numpy_dir = os.path.dirname(np.__file__) + os.sep
        while frame.f_back is not None and frame.f_code.co_filename.startswith(
            numpy_dir
        ):
            frame = frame.f_back
            stacklevel += 1
        if isinstance(self.dtype, CategoricalDtype):
            reason = "raises for categorical dtype"
        else:
            reason = (
                "skips missing values and does not accept numpy-only keywords "
                "such as 'dtype'"
            )
        warnings.warn(
            f"In a future version, np.{name}(index) will call Index.{name}, which "
            f"{reason}, matching Series. Use np.{name}(np.asarray(index)) to keep "
            "the current behavior.",
            Pandas4Warning,
            stacklevel=stacklevel,
        )
        return result

    def sum(
        self,
        *,
        axis: AxisInt | None = None,
        skipna: bool = True,
        min_count: int = 0,
        **kwargs: Any,
    ) -> Any:
        """
        Return the sum of the values in the Index.

        NA/null values are excluded by default.

        Parameters
        ----------
        axis : {None, 0}
            Unused. Parameter needed for compatibility with numpy.
        skipna : bool, default True
            Exclude NA/null values when computing the result.
        min_count : int, default 0
            The required number of valid values to perform the operation. If fewer
            than ``min_count`` non-NA values are present the result will be NA.
        **kwargs
            Additional keywords for compatibility with numpy.

        Returns
        -------
        scalar
            The sum of the values.

        See Also
        --------
        Index.prod : Return the product of the values.
        Series.sum : Return the sum of the values of a Series.

        Examples
        --------
        >>> pd.Index([1, 2, 3]).sum()
        6

        >>> pd.Index([1.0, np.nan]).sum(min_count=2)
        nan
        """
        result = self._validate_numpy_reduction(
            "sum",
            nv.validate_sum,
            axis,
            kwargs,
        )
        if result is not lib.no_default:
            return result
        min_count = validate_min_count(min_count)
        result = self.array._reduce("sum", skipna=skipna, min_count=min_count)
        return maybe_unbox_numpy_scalar(result, object_with_dtype=self)

    def prod(
        self,
        *,
        axis: AxisInt | None = None,
        skipna: bool = True,
        min_count: int = 0,
        **kwargs: Any,
    ) -> Any:
        """
        Return the product of the values in the Index.

        NA/null values are excluded by default.

        Parameters
        ----------
        axis : {None, 0}
            Unused. Parameter needed for compatibility with numpy.
        skipna : bool, default True
            Exclude NA/null values when computing the result.
        min_count : int, default 0
            The required number of valid values to perform the operation. If fewer
            than ``min_count`` non-NA values are present the result will be NA.
        **kwargs
            Additional keywords for compatibility with numpy.

        Returns
        -------
        scalar
            The product of the values.

        See Also
        --------
        Index.sum : Return the sum of the values.
        Series.prod : Return the product of the values of a Series.

        Examples
        --------
        >>> pd.Index([1, 2, 3, 4]).prod()
        24
        """
        result = self._validate_numpy_reduction(
            "prod",
            nv.validate_prod,
            axis,
            kwargs,
        )
        if result is not lib.no_default:
            return result
        min_count = validate_min_count(min_count)
        result = self.array._reduce("prod", skipna=skipna, min_count=min_count)
        return maybe_unbox_numpy_scalar(result, object_with_dtype=self)

    def mean(
        self,
        *,
        axis: AxisInt | None = None,
        skipna: bool = True,
        **kwargs: Any,
    ) -> Any:
        """
        Return the mean of the values in the Index.

        NA/null values are excluded by default.

        Parameters
        ----------
        axis : {None, 0}
            Unused. Parameter needed for compatibility with numpy.
        skipna : bool, default True
            Exclude NA/null values when computing the result.
        **kwargs
            Additional keywords for compatibility with numpy.

        Returns
        -------
        scalar
            The mean of the values.

        See Also
        --------
        Index.median : Return the median of the values.
        Series.mean : Return the mean of the values of a Series.

        Examples
        --------
        >>> pd.Index([1, 2, 3, 4]).mean()
        2.5
        """
        result = self._validate_numpy_reduction(
            "mean",
            nv.validate_mean,
            axis,
            kwargs,
        )
        if result is not lib.no_default:
            return result
        result = self.array._reduce("mean", skipna=skipna)
        return maybe_unbox_numpy_scalar(result, object_with_dtype=self)

    def median(
        self,
        *,
        axis: AxisInt | None = None,
        skipna: bool = True,
        **kwargs: Any,
    ) -> Any:
        """
        Return the median of the values in the Index.

        NA/null values are excluded by default.

        Parameters
        ----------
        axis : {None, 0}
            Unused. Parameter needed for compatibility with numpy.
        skipna : bool, default True
            Exclude NA/null values when computing the result.
        **kwargs
            Additional keywords for compatibility with numpy.

        Returns
        -------
        scalar
            The median of the values.

        See Also
        --------
        Index.mean : Return the mean of the values.
        Series.median : Return the median of the values of a Series.

        Examples
        --------
        >>> pd.Index([1, 2, 10]).median()
        2.0
        """
        nv.validate_median((), kwargs)
        nv.validate_minmax_axis(axis)
        result = self.array._reduce("median", skipna=skipna)
        return maybe_unbox_numpy_scalar(result, object_with_dtype=self)

    def std(
        self,
        *,
        axis: AxisInt | None = None,
        ddof: int = 1,
        skipna: bool = True,
        **kwargs: Any,
    ) -> Any:
        """
        Return the sample standard deviation of the values in the Index.

        Normalized by N-1 by default. This can be changed using ``ddof``.

        Parameters
        ----------
        axis : {None, 0}
            Unused. Parameter needed for compatibility with numpy.
        ddof : int, default 1
            Delta Degrees of Freedom. The divisor used in calculations is
            ``N - ddof``, where ``N`` represents the number of elements.
        skipna : bool, default True
            Exclude NA/null values when computing the result.
        **kwargs
            Additional keywords for compatibility with numpy.

        Returns
        -------
        scalar
            The standard deviation of the values.

        See Also
        --------
        Index.var : Return the variance of the values.
        Series.std : Return the standard deviation of the values of a Series.

        Examples
        --------
        >>> pd.Index([1, 2, 3]).std()
        1.0
        """
        result = self._validate_numpy_reduction(
            "std",
            nv.validate_stat_ddof_func,
            axis,
            kwargs,
            ddof=ddof,
        )
        if result is not lib.no_default:
            return result
        result = self.array._reduce("std", skipna=skipna, ddof=ddof)
        return maybe_unbox_numpy_scalar(result, object_with_dtype=self)

    def var(
        self,
        *,
        axis: AxisInt | None = None,
        ddof: int = 1,
        skipna: bool = True,
        **kwargs: Any,
    ) -> Any:
        """
        Return the unbiased variance of the values in the Index.

        Normalized by N-1 by default. This can be changed using ``ddof``.

        Parameters
        ----------
        axis : {None, 0}
            Unused. Parameter needed for compatibility with numpy.
        ddof : int, default 1
            Delta Degrees of Freedom. The divisor used in calculations is
            ``N - ddof``, where ``N`` represents the number of elements.
        skipna : bool, default True
            Exclude NA/null values when computing the result.
        **kwargs
            Additional keywords for compatibility with numpy.

        Returns
        -------
        scalar
            The variance of the values.

        See Also
        --------
        Index.std : Return the standard deviation of the values.
        Series.var : Return the variance of the values of a Series.

        Examples
        --------
        >>> pd.Index([1, 2, 3]).var()
        1.0
        """
        result = self._validate_numpy_reduction(
            "var",
            nv.validate_stat_ddof_func,
            axis,
            kwargs,
            ddof=ddof,
        )
        if result is not lib.no_default:
            return result
        result = self.array._reduce("var", skipna=skipna, ddof=ddof)
        return maybe_unbox_numpy_scalar(result, object_with_dtype=self)

    def sem(
        self,
        *,
        axis: AxisInt | None = None,
        ddof: int = 1,
        skipna: bool = True,
    ) -> Any:
        """
        Return the unbiased standard error of the mean of the values in the Index.

        Normalized by N-1 by default. This can be changed using ``ddof``.

        Parameters
        ----------
        axis : {None, 0}
            Unused. Parameter needed for compatibility with numpy.
        ddof : int, default 1
            Delta Degrees of Freedom. The divisor used in calculations is
            ``N - ddof``, where ``N`` represents the number of elements.
        skipna : bool, default True
            Exclude NA/null values when computing the result.

        Returns
        -------
        scalar
            The standard error of the mean.

        See Also
        --------
        Index.std : Return the standard deviation of the values.
        Series.sem : Return the standard error of the mean of a Series.

        Examples
        --------
        >>> pd.Index([1, 2, 3]).sem()
        0.5773502691896258
        """
        nv.validate_minmax_axis(axis)
        result = self.array._reduce("sem", skipna=skipna, ddof=ddof)
        return maybe_unbox_numpy_scalar(result, object_with_dtype=self)

    def skew(
        self,
        *,
        axis: AxisInt | None = None,
        skipna: bool = True,
    ) -> Any:
        """
        Return the unbiased skew of the values in the Index.

        Normalized by N-1.

        Parameters
        ----------
        axis : {None, 0}
            Unused. Parameter needed for compatibility with numpy.
        skipna : bool, default True
            Exclude NA/null values when computing the result.

        Returns
        -------
        scalar
            The skew of the values.

        See Also
        --------
        Index.kurt : Return the kurtosis of the values.
        Series.skew : Return the skew of the values of a Series.

        Examples
        --------
        >>> pd.Index([1, 2, 3]).skew()
        0.0
        """
        nv.validate_minmax_axis(axis)
        result = self.array._reduce("skew", skipna=skipna)
        return maybe_unbox_numpy_scalar(result, object_with_dtype=self)

    def kurt(
        self,
        *,
        axis: AxisInt | None = None,
        skipna: bool = True,
    ) -> Any:
        """
        Return the unbiased kurtosis of the values in the Index.

        Kurtosis obtained using Fisher's definition of kurtosis (kurtosis of
        normal == 0.0). Normalized by N-1.

        Parameters
        ----------
        axis : {None, 0}
            Unused. Parameter needed for compatibility with numpy.
        skipna : bool, default True
            Exclude NA/null values when computing the result.

        Returns
        -------
        scalar
            The kurtosis of the values.

        See Also
        --------
        Index.skew : Return the skew of the values.
        Series.kurt : Return the kurtosis of the values of a Series.

        Examples
        --------
        >>> pd.Index([1, 2, 2, 3]).kurt()
        1.5
        """
        nv.validate_minmax_axis(axis)
        result = self.array._reduce("kurt", skipna=skipna)
        return maybe_unbox_numpy_scalar(result, object_with_dtype=self)

    # --------------------------------------------------------------------

    @final
    @property
    def shape(self) -> Shape:
        """
        Return a tuple of the shape of the underlying data.

        Since an Index is always one-dimensional, this returns a tuple
        with a single element equal to the number of elements in the Index.

        See Also
        --------
        Index.size: Return the number of elements in the underlying data.
        Index.ndim: Number of dimensions of the underlying data, by definition 1.
        Index.dtype: Return the dtype object of the underlying data.
        Index.values: Return an array representing the data in the Index.

        Examples
        --------
        >>> idx = pd.Index([1, 2, 3])
        >>> idx
        Index([1, 2, 3], dtype='int64')
        >>> idx.shape
        (3,)
        """
        # See GH#27775, GH#27384 for history/reasoning in how this is defined.
        return (len(self),)


def maybe_sequence_to_range(sequence: Axes) -> Axes:
    """
    Convert a 1D, non-pandas sequence to a range if possible.

    Returns the input if not possible.

    Parameters
    ----------
    sequence : 1D sequence

    Returns
    -------
    Any : input or range
    """
    if isinstance(sequence, (range, ExtensionArray)) or len(sequence) == 1:
        return sequence
    elif isinstance(sequence, (ABCSeries, Index)):
        if not lib.is_np_dtype(sequence.dtype, "i"):
            return sequence
    elif isinstance(sequence, np.ndarray):
        if not (
            sequence.dtype.kind in "iu" or lib.is_integer_array(sequence, skipna=False)
        ):
            return sequence
    elif not lib.is_integer_array(
        construct_1d_object_array_from_listlike(sequence), skipna=False
    ):
        return sequence
    if len(sequence) == 0:
        return range(0)
    try:
        np_sequence = np.asarray(sequence, dtype=np.int64)
    except OverflowError:
        return sequence
    if (
        isinstance(sequence, np.ndarray)
        and sequence.dtype.kind == "u"
        and (np_sequence < 0).any()
    ):
        # GH#64148: uint64 values above INT64_MAX wrapped negative in the cast
        return sequence
    # GH#64148: use python ints so widely-separated values (e.g. INT64_MIN and
    # INT64_MAX) don't overflow the int64 domain RangeIndex relies on.
    first = int(np_sequence[0])
    diff = int(np_sequence[1]) - first
    if diff == 0 or not -(2**63) <= diff < 2**63:
        return sequence
    if len(sequence) != 2 and not lib.is_sequence_range(np_sequence, diff):
        return sequence
    stop = int(np_sequence[-1]) + diff
    if not -(2**63) <= stop < 2**63:
        return sequence
    # is_sequence_range matches modularly, so a sequence that wraps past
    # INT64_MAX can slip through; such a match has the wrong length.
    candidate = range(first, stop, diff)
    if len(candidate) == len(sequence):
        return candidate
    return sequence


def ensure_index_from_sequences(
    sequences: Sequence[Axes], names: Sequence[Hashable] | None = None
) -> Index:
    """
    Construct an index from sequences of data.

    A single sequence returns an Index. Many sequences returns a
    MultiIndex.

    Parameters
    ----------
    sequences : sequence of sequences
    names : sequence of str

    Returns
    -------
    index : Index or MultiIndex

    Examples
    --------
    >>> ensure_index_from_sequences([[1, 2, 4]], names=["name"])
    Index([1, 2, 4], dtype='int64', name='name')

    >>> ensure_index_from_sequences([["a", "a"], ["a", "b"]], names=["L1", "L2"])
    MultiIndex([('a', 'a'),
                ('a', 'b')],
               names=['L1', 'L2'])

    See Also
    --------
    ensure_index
    """
    from pandas.core.indexes.api import default_index
    from pandas.core.indexes.multi import MultiIndex

    if len(sequences) == 0:
        return default_index(0)
    elif len(sequences) == 1:
        if names is not None:
            names = names[0]  # type: ignore[assignment]  # ty: ignore[invalid-assignment]
        return Index(maybe_sequence_to_range(sequences[0]), name=names)
    else:
        # TODO: Apply maybe_sequence_to_range to sequences?
        return MultiIndex.from_arrays(sequences, names=names)


def ensure_index(
    index_like: Axes, copy: bool = False, *, tupleize_list: bool | None = None
) -> Index:
    """
    Ensure that we have an index from some index-like object.

    Parameters
    ----------
    index_like : sequence
        An Index or other sequence
    copy : bool, default False
    tupleize_list : bool or None, default None
        Whether a list or iterator of tuples becomes a MultiIndex, as it does in
        ``Index``. None gives an Index of tuples and warns that this will
        change (GH#18484); pass False for inputs that are not an axis, such as
        lookup keys.

    Returns
    -------
    index : Index or MultiIndex

    See Also
    --------
    ensure_index_from_sequences

    Examples
    --------
    >>> ensure_index(["a", "b"])
    Index(['a', 'b'], dtype='str')
    """
    if isinstance(index_like, Index):
        if copy:
            index_like = index_like.copy()
        return index_like

    if isinstance(index_like, ABCSeries):
        name = index_like.name
        return Index(index_like, name=name, copy=copy)

    if is_iterator(index_like):
        index_like = list(index_like)

    if isinstance(index_like, list):
        if type(index_like) is not list:
            # must check for exactly list here because of strict type
            # check in clean_index_list
            index_like = list(index_like)

        if index_like and lib.is_all_arraylike(index_like):
            from pandas.core.indexes.multi import MultiIndex

            # GH#37670
            warnings.warn(
                "Passing a list of arrays as an index or columns currently "
                "creates a MultiIndex with one level per array. In a future "
                "version this will create an Index with one label per array, "
                "matching pd.Index. To keep the current behavior, pass "
                "pd.MultiIndex.from_arrays(values) instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )
            return MultiIndex.from_arrays(index_like)
        if tupleize_list:  # ty: ignore[truthiness-test-of-none-union]
            return Index(index_like, copy=copy)
        if (
            tupleize_list is None
            and index_like
            and all(isinstance(x, tuple) for x in index_like)
        ):
            warnings.warn(
                "Passing a list of tuples as an index or columns currently "
                "creates an Index of tuples. In a future version this will "
                "create a MultiIndex, matching pd.Index. To keep the current "
                "behavior, pass pd.Index(values, tupleize_cols=False) instead.",
                Pandas4Warning,
                stacklevel=find_stack_level(),
            )
        return Index(index_like, copy=copy, tupleize_cols=False)
    else:
        return Index(index_like, copy=copy)


def trim_front(strings: list[str]) -> list[str]:
    """
    Trims leading spaces evenly among all strings.

    Examples
    --------
    >>> trim_front([" a", " b"])
    ['a', 'b']

    >>> trim_front([" a", " "])
    ['a', '']
    """
    if not strings:
        return strings
    smallest_leading_space = min(len(x) - len(x.lstrip()) for x in strings)
    if smallest_leading_space > 0:
        strings = [x[smallest_leading_space:] for x in strings]
    return strings


def _slice_bound_tzinfo(bound: str | datetime) -> tzinfo | None:
    """
    tzinfo of a ``slice_locs`` bound, for the GH#16785 naive-vs-aware check.

    GH#50907: this parse is internal, so a quarterly string bound must not emit
    the deprecation -- on a :class:`DatetimeIndex` that would duplicate the one
    ``get_slice_bound`` gives, and on a :class:`PeriodIndex` or an object Index
    it would be spurious. A quarterly string is always naive, so the opted-out
    parse is needed only to recognize one; anything else falls through to
    ``Timestamp``, which does not warn.
    """
    if isinstance(bound, str) and ("Q" in bound or "q" in bound):
        # GH#45580 parse_datetime_string_with_reso rejects a non-exact str
        parsed, reso = parse_datetime_string_with_reso(str(bound), warn_quarter=False)
        if reso == "quarter":
            return parsed.tzinfo
    return Timestamp(bound).tzinfo


def _validate_join_method(method: str) -> None:
    if method not in ["left", "right", "inner", "outer"]:
        raise ValueError(f"do not recognize join method {method}")


def maybe_extract_name(name: Hashable, obj: object, cls: type) -> Hashable:
    """
    If no name is passed, then extract it from data, validating hashability.
    """
    if name is None and isinstance(obj, (Index, ABCSeries)):
        # Note we don't just check for "name" attribute since that would
        #  pick up e.g. dtype.name
        name = obj.name

    # GH#29069
    if not is_hashable(name):
        raise TypeError(f"{cls.__name__}.name must be a hashable type")

    return name


def get_unanimous_names(*indexes: Index) -> tuple[Hashable, ...]:
    """
    Return common name if all indices agree, otherwise None (level-by-level).

    Parameters
    ----------
    indexes : list of Index objects

    Returns
    -------
    list
        A list representing the unanimous 'names' found.
    """
    name_tups = (tuple(i.names) for i in indexes)
    name_sets = ({*ns} for ns in zip_longest(*name_tups))
    names = tuple(ns.pop() if len(ns) == 1 else None for ns in name_sets)
    return names  # ty: ignore[unsound-return]


def droplevel_result(
    new_levels: list[Index],
    new_codes: list[npt.NDArray[np.intp]],
    new_names: list[Hashable],
) -> Index:
    """
    Construct the result of dropping MultiIndex levels from the
    retained levels, codes, and names.
    """
    if len(new_levels) == 1:
        lev = new_levels[0]

        if len(lev) == 0 and len(new_codes[0]) == 0:
            # GH#42055, GH#45230 preserve RangeIndex here
            result = lev[:0]
        else:
            result = lev.take(new_codes[0], allow_fill=True)
            result._name = new_names[0]

        return result
    else:
        from pandas.core.indexes.multi import MultiIndex

        return MultiIndex(
            levels=new_levels,
            codes=new_codes,
            names=new_names,
            verify_integrity=False,
        )


def _unpack_nested_dtype(other: Index) -> DtypeObj:
    """
    When checking if our dtype is comparable with another, we need
    to unpack CategoricalDtype to look at its categories.dtype.

    Parameters
    ----------
    other : Index

    Returns
    -------
    np.dtype or ExtensionDtype
    """
    dtype = other.dtype
    if isinstance(dtype, CategoricalDtype):
        # If there is ever a SparseIndex, this could get dispatched
        #  here too.
        return dtype.categories.dtype
    elif isinstance(dtype, ArrowDtype):
        # GH 53617
        import pyarrow as pa

        if pa.types.is_dictionary(dtype.pyarrow_dtype):
            other = other[:0].astype(ArrowDtype(dtype.pyarrow_dtype.value_type))
    return other.dtype


def _maybe_try_sort(result: Index | ArrayLike, sort: bool | None) -> Index | ArrayLike:
    if sort is not False:
        try:
            # error: Incompatible types in assignment (expression has type
            # "Union[ExtensionArray, ndarray[Any, Any], Index, Series,
            # Tuple[Union[Union[ExtensionArray, ndarray[Any, Any]], Index, Series],
            # ndarray[Any, Any]]]", variable has type "Union[Index,
            # Union[ExtensionArray, ndarray[Any, Any]]]")
            result = algos.safe_sort(result)  # type: ignore[assignment]  # ty: ignore[invalid-assignment]
        except TypeError as err:
            if sort is True:
                raise
            warnings.warn(
                f"{err}, sort order is undefined for incomparable objects.",
                RuntimeWarning,
                stacklevel=find_stack_level(),
            )
    return result


def get_values_for_csv(
    values: ArrayLike,
    *,
    date_format: str_t | None,
    na_rep: str = "nan",
    quoting: int | None = None,
    float_format: str_t | None = None,
    decimal: str = ".",
) -> npt.NDArray[np.object_]:
    """
    Convert to types which can be consumed by the standard library's
    csv.writer.writerows.
    """
    if isinstance(values, Categorical) and values.categories.dtype.kind in "Mm":
        # GH#40754 Convert categorical datetimes to datetime array.
        # Fill missing with NaT (not na_rep) to avoid dtype promotion (GH#53910);
        # downstream _format_native_types handles NaT -> na_rep.
        values = algos.take_nd(
            values.categories._values,
            ensure_platform_int(values._codes),
        )

    values = ensure_wrapped_if_datetimelike(values)  # type: ignore[no-untyped-call]

    if isinstance(values, (DatetimeArray, TimedeltaArray, PeriodArray)):
        if values.ndim == 1:
            result = values._format_native_types(na_rep=na_rep, date_format=date_format)
            result = result.astype(object, copy=False)
            return result

        # GH#21734 Process every column separately, they might have different formats
        results_converted = []
        for i in range(len(values)):
            result = values[i, :]._format_native_types(
                na_rep=na_rep, date_format=date_format
            )
            results_converted.append(result.astype(object, copy=False))
        return np.vstack(results_converted)

    elif isinstance(values.dtype, IntervalDtype):
        values = cast("IntervalArray", values)
        mask = values.isna()
        if not quoting:  # ty: ignore[truthiness-test-of-none-union]
            result = np.asarray(values).astype(str)
        else:
            result = np.array(values, dtype=object, copy=True)

        result[mask] = na_rep
        return result

    elif values.dtype.kind == "f" and not isinstance(values.dtype, SparseDtype):
        # see GH#13418: no special formatting is desired at the
        # output (important for appropriate 'quoting' behaviour),
        # so do not pass it through the FloatArrayFormatter
        if float_format is None and decimal == ".":
            mask = isna(values)

            if not quoting:  # ty: ignore[truthiness-test-of-none-union]
                if isinstance(values, ExtensionArray) and values.ndim == 2:
                    # e.g. test_to_csv_2d_float_ea
                    values = np.asarray(values.to_numpy(), dtype=str)
                else:
                    values = values.astype(str)
            else:
                if isinstance(values, ExtensionArray):
                    values = values.to_numpy(na_value=np.nan)
                if values.dtype.itemsize < 8:
                    # GH#60699 keep numpy scalars; Python floats would be
                    # written with the float64 repr, e.g. 8.569999694824219
                    result = np.empty(values.size, dtype=object)
                    result[:] = list(values.ravel())
                    values = result.reshape(values.shape)
                else:
                    values = np.array(values, dtype="object")

            values[mask] = na_rep
            values = values.astype(object, copy=False)
            return values

        from pandas.io.formats.format import FloatArrayFormatter

        formatter = FloatArrayFormatter(
            values,
            na_rep=na_rep,
            float_format=float_format,
            decimal=decimal,
            quoting=quoting,
            fixed_width=False,
        )
        res = formatter.get_result_as_array()
        res = res.astype(object, copy=False)
        return res

    elif isinstance(values, ExtensionArray):
        mask = isna(values)

        new_values = np.asarray(values.astype(object))
        new_values[mask] = na_rep
        return new_values

    else:
        mask = isna(values)
        itemsize = writers.word_len(na_rep)

        if values.dtype != _dtype_obj and not quoting and itemsize:  # ty: ignore[truthiness-test-of-none-union]
            values = values.astype(str)
            if values.dtype.itemsize / np.dtype("U1").itemsize < itemsize:
                # enlarge for the na_rep
                values = values.astype(f"<U{itemsize}")
        elif date_format is not None and values.dtype == _dtype_obj:
            # GH#27306 match the formatting of datetime64 and Period arrays
            def _format(val: object) -> object:
                if val is not NaT and isinstance(val, (datetime, Period)):
                    return val.strftime(date_format)
                return val

            values = lib.map_infer(values.ravel(), _format, convert=False)
            values = values.reshape(mask.shape)
        else:
            values = np.array(values, dtype="object")

        values[mask] = na_rep
        values = values.astype(object, copy=False)
        return values
