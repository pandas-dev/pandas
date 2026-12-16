import datetime
import decimal
from itertools import product

import numpy as np
import pytest

from pandas._libs import lib
from pandas.errors import Pandas4Warning
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm


class TestSeriesConvertDtypes:
    @pytest.mark.parametrize(
        "data, maindtype, expected_default, expected_other",
        [
            (
                # data
                [1, 2, 3],
                # original dtype
                np.dtype("int32"),
                # default expected dtype
                "Int32",
                # exceptions on expected dtype
                {("convert_integer", False): np.dtype("int32")},
            ),
            (
                [1, 2, 3],
                np.dtype("int64"),
                "Int64",
                {("convert_integer", False): np.dtype("int64")},
            ),
            (
                ["x", "y", "z"],
                np.dtype("O"),
                pd.StringDtype(),
                {("convert_string", False): np.dtype("O")},
            ),
            (
                [True, False, np.nan],
                np.dtype("O"),
                pd.BooleanDtype(),
                {("convert_boolean", False): np.dtype("O")},
            ),
            (
                ["h", "i", np.nan],
                np.dtype("O"),
                pd.StringDtype(),
                {("convert_string", False): np.dtype("O")},
            ),
            (  # GH32117
                ["h", "i", 1],
                np.dtype("O"),
                np.dtype("O"),
                {},
            ),
            (
                [10, np.nan, 20],
                np.dtype("float"),
                "Int64",
                {
                    ("convert_integer", False, "convert_floating", True): "Float64",
                    ("convert_integer", False, "convert_floating", False): np.dtype(
                        "float"
                    ),
                },
            ),
            (
                [np.nan, 100.5, 200],
                np.dtype("float"),
                "Float64",
                {("convert_floating", False): np.dtype("float")},
            ),
            (
                [3, 4, 5],
                "Int8",
                "Int8",
                {},
            ),
            (
                [[1, 2], [3, 4], [5]],
                None,
                np.dtype("O"),
                {},
            ),
            (
                [4, 5, 6],
                np.dtype("uint32"),
                "UInt32",
                {("convert_integer", False): np.dtype("uint32")},
            ),
            (
                [-10, 12, 13],
                np.dtype("i1"),
                "Int8",
                {("convert_integer", False): np.dtype("i1")},
            ),
            (
                [1.2, 1.3],
                np.dtype("float32"),
                "Float32",
                {("convert_floating", False): np.dtype("float32")},
            ),
            (
                [1, 2.0],
                object,
                "Int64",
                {
                    ("convert_integer", False): "Float64",
                    ("convert_integer", False, "convert_floating", False): np.dtype(
                        "float"
                    ),
                    ("infer_objects", False): np.dtype("object"),
                },
            ),
            (
                [1, 2.5],
                object,
                "Float64",
                {
                    ("convert_floating", False): np.dtype("float"),
                    ("infer_objects", False): np.dtype("object"),
                },
            ),
            (["a", "b"], pd.CategoricalDtype(), pd.CategoricalDtype(), {}),
            (
                pd.to_datetime(["2020-01-14 10:00", "2020-01-15 11:11"]).as_unit("s"),
                pd.DatetimeTZDtype(tz="UTC"),
                pd.DatetimeTZDtype(tz="UTC"),
                {},
            ),
            (
                pd.to_datetime(["2020-01-14 10:00", "2020-01-15 11:11"]).as_unit("ms"),
                pd.DatetimeTZDtype(tz="UTC"),
                pd.DatetimeTZDtype(tz="UTC"),
                {},
            ),
            (
                pd.to_datetime(["2020-01-14 10:00", "2020-01-15 11:11"]).as_unit("us"),
                pd.DatetimeTZDtype(tz="UTC"),
                pd.DatetimeTZDtype(tz="UTC"),
                {},
            ),
            (
                pd.to_datetime(["2020-01-14 10:00", "2020-01-15 11:11"]).as_unit("ns"),
                pd.DatetimeTZDtype(tz="UTC"),
                pd.DatetimeTZDtype(tz="UTC"),
                {},
            ),
            (
                pd.to_datetime(["2020-01-14 10:00", "2020-01-15 11:11"]).as_unit("ns"),
                "datetime64[ns]",
                np.dtype("datetime64[ns]"),
                {},
            ),
            (
                pd.to_datetime(["2020-01-14 10:00", "2020-01-15 11:11"]).as_unit("ns"),
                object,
                np.dtype("datetime64[ns]"),
                {("infer_objects", False): np.dtype("object")},
            ),
            (
                pd.period_range("1/1/2011", freq="M", periods=3),
                None,
                pd.PeriodDtype("M"),
                {},
            ),
            (
                pd.arrays.IntervalArray([pd.Interval(0, 1), pd.Interval(1, 5)]),
                None,
                pd.IntervalDtype("int64", "right"),
                {},
            ),
        ],
    )
    @pytest.mark.parametrize("params", list(product(*[(True, False)] * 5)))
    def test_convert_dtypes(
        self,
        data,
        maindtype,
        expected_default,
        expected_other,
        params,
        using_infer_string,
        using_nan_is_na,
    ):
        if (
            hasattr(data, "dtype")
            and lib.is_np_dtype(data.dtype, "M")
            and isinstance(maindtype, pd.DatetimeTZDtype)
        ):
            # this astype is deprecated in favor of tz_localize
            msg = "Cannot use .astype to convert from timezone-naive dtype"
            with pytest.raises(TypeError, match=msg):
                pd.Series(data, dtype=maindtype)
            return

        if maindtype is not None:
            series = pd.Series(data, dtype=maindtype)
        else:
            series = pd.Series(data)

        warn_msg = "keyword in Series.convert_dtypes is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=warn_msg):
            result = series.convert_dtypes(*params)

        param_names = [
            "infer_objects",
            "convert_string",
            "convert_integer",
            "convert_boolean",
            "convert_floating",
        ]
        params_dict = dict(zip(param_names, params, strict=True))

        expected_dtype = expected_default
        for spec, dtype in expected_other.items():
            if all(
                params_dict[key] is val
                for key, val in zip(spec[::2], spec[1::2], strict=False)
            ):
                expected_dtype = dtype
        if (
            using_infer_string
            and expected_default == "string"
            and expected_dtype == object
            and params[0]
            and not params[1]
        ):
            # If convert_string=False and infer_objects=True, we end up with the
            # default string dtype instead of preserving object for string data
            expected_dtype = pd.StringDtype(na_value=np.nan)
        if (
            not using_nan_is_na
            and expected_dtype == "Int64"
            and isinstance(data[1], float)
            and np.isnan(data[1])
        ):
            if params_dict["convert_floating"]:
                expected_dtype = "Float64"
            else:
                expected_dtype = "float64"

        expected = pd.Series(data, dtype=expected_dtype)
        tm.assert_series_equal(result, expected)

        # Test that it is a copy
        copy = series.copy(deep=True)

        if result.notna().sum() > 0 and result.dtype in ["interval[int64, right]"]:
            with pytest.raises(TypeError, match="Invalid value"):
                result[result.notna()] = np.nan
        else:
            result[result.notna()] = pd.NA

        # Make sure original not changed
        tm.assert_series_equal(series, copy)

    def test_convert_string_dtype(self, nullable_string_dtype):
        # https://github.com/pandas-dev/pandas/issues/31731 -> converting columns
        # that are already string dtype
        df = pd.DataFrame(
            {"A": ["a", "b", pd.NA], "B": ["ä", "ö", "ü"]}, dtype=nullable_string_dtype
        )
        result = df.convert_dtypes()
        tm.assert_frame_equal(df, result)

    def test_convert_bool_dtype(self):
        # GH32287
        df = pd.DataFrame({"A": pd.array([True])})
        tm.assert_frame_equal(df, df.convert_dtypes())

    def test_convert_byte_string_dtype(self):
        # GH-43183
        byte_str = b"binary-string"

        df = pd.DataFrame(data={"A": byte_str}, index=[0])
        result = df.convert_dtypes()
        expected = df
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "infer_objects, dtype", [(True, "Int64"), (False, "object")]
    )
    def test_convert_dtype_object_with_na(self, infer_objects, dtype):
        # GH#48791
        ser = pd.Series([1, pd.NA])
        msg = "The infer_objects keyword in Series.convert_dtypes is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = ser.convert_dtypes(infer_objects=infer_objects)
        expected = pd.Series([1, pd.NA], dtype=dtype)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "infer_objects, dtype", [(True, "Float64"), (False, "object")]
    )
    def test_convert_dtype_object_with_na_float(self, infer_objects, dtype):
        # GH#48791
        ser = pd.Series([1.5, pd.NA])
        msg = "The infer_objects keyword in Series.convert_dtypes is deprecated"
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            result = ser.convert_dtypes(infer_objects=infer_objects)
        expected = pd.Series([1.5, pd.NA], dtype=dtype)
        tm.assert_series_equal(result, expected)

    def test_convert_dtypes_pyarrow_to_np_nullable(self):
        # GH 53648
        pytest.importorskip("pyarrow")
        ser = pd.Series(range(2), dtype="int32[pyarrow]")
        result = ser.convert_dtypes(dtype_backend="numpy_nullable")
        expected = pd.Series(range(2), dtype="Int32")
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "expected",
        [
            pd.Series(pd.to_datetime(["2020-01-01", None]).as_unit("s")),
            pd.Series(
                pd.to_datetime(["2020-01-01", None])
                .as_unit("ms")
                .tz_localize("America/New_York")
            ),
            pd.Series(
                pd.to_datetime(["2020-01-01", None]).tz_localize(
                    datetime.timezone(datetime.timedelta(hours=1))
                )
            ),
            pd.Series(pd.to_timedelta([1, None], unit="D").as_unit("us")),
        ],
    )
    def test_convert_dtypes_pyarrow_datetimelike_to_np_nullable(self, expected):
        # GH#57395 reverses the dtype_backend="pyarrow" conversion
        pytest.importorskip("pyarrow")
        ser = expected.convert_dtypes(dtype_backend="pyarrow")
        assert isinstance(ser.dtype, pd.ArrowDtype)
        result = ser.convert_dtypes(dtype_backend="numpy_nullable")
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "pa_type",
        ["dictionary", "date32", "decimal128", "binary", "list", "struct", "null"],
    )
    def test_convert_dtypes_pyarrow_unmapped_to_np_nullable(self, pa_type):
        # GH#57395 unmapped types are left unchanged
        pa = pytest.importorskip("pyarrow")
        values = {
            "dictionary": pa.array(["a", None]).dictionary_encode(),
            "date32": pa.array([datetime.date(2020, 1, 1), None]),
            "decimal128": pa.array([decimal.Decimal("1.5"), None]),
            "binary": pa.array([b"a", None]),
            "list": pa.array([[1], None]),
            "struct": pa.array([{"x": 1}, None]),
            "null": pa.array([None, None]),
        }[pa_type]
        ser = pd.Series(pd.arrays.ArrowExtensionArray(values))
        result = ser.convert_dtypes(dtype_backend="numpy_nullable")
        tm.assert_series_equal(result, ser)

    def test_convert_dtypes_pyarrow_null(self):
        # GH#55346
        pa = pytest.importorskip("pyarrow")
        ser = pd.Series([None, None])
        result = ser.convert_dtypes(dtype_backend="pyarrow")
        expected = pd.Series([None, None], dtype=pd.ArrowDtype(pa.null()))
        tm.assert_series_equal(result, expected)

    @td.skip_if_no("pyarrow")
    @pytest.mark.parametrize("categories", [None, ["S1", "S2"]])
    def test_convert_empty_categorical_to_pyarrow(self, categories):
        # GH#59934
        ser = pd.Series(pd.Categorical([None] * 5, categories=categories))
        converted = ser.convert_dtypes(dtype_backend="pyarrow")
        expected = ser
        tm.assert_series_equal(converted, expected)

    def test_convert_dtype_pyarrow_timezone_preserve(self):
        # GH 60237
        pytest.importorskip("pyarrow")
        ser = pd.Series(
            pd.to_datetime(range(5), utc=True, unit="h"),
            dtype="timestamp[ns, tz=UTC][pyarrow]",
        )
        result = ser.convert_dtypes(dtype_backend="pyarrow")
        expected = ser.copy()
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize(
        "data",
        [
            [2**64],
            [-(2**63) - 1],
            [10**400],
            [2**63, -1],
            [2**64, pd.NA],
        ],
    )
    def test_convert_dtypes_int_out_of_range(self, data):
        # GH#66517 no int64/uint64 dtype holds these, so we retain object
        ser = pd.Series(data, dtype=object)
        result = ser.convert_dtypes()
        tm.assert_series_equal(result, ser)

    @pytest.mark.parametrize("value, dtype", [(2**63, "UInt64"), (2**62, "Int64")])
    def test_convert_dtypes_uint64_with_na(self, value, dtype):
        # GH#66517
        ser = pd.Series([value, pd.NA], dtype=object)
        result = ser.convert_dtypes()
        expected = pd.Series([value, pd.NA], dtype=dtype)
        tm.assert_series_equal(result, expected)

    @pytest.mark.parametrize("data", [[1e30], [np.inf], [-np.inf]])
    def test_convert_dtypes_float_out_of_int64_range(self, data):
        # GH#68315 astype(int) saturates instead of raising, so an unguarded
        # (arr.astype(int) == arr).all() falsely reports these as integral
        ser = pd.Series(data, dtype="float64")
        with tm.assert_produces_warning(None):
            result = ser.convert_dtypes()
        tm.assert_series_equal(result, ser.astype("Float64"))

    def test_convert_dtypes_float_one_past_max(self):
        # GH#68315 float(INT_MAX + 1) == INT_MAX after the saturating cast, so
        # the naive equality check let it through as an off-by-one Int64 value.
        # The cast is to the platform's C int, so take the bounds from that.
        iinfo = np.iinfo(np.dtype(int))
        ser = pd.Series([float(int(iinfo.max) + 1)])
        result = ser.convert_dtypes()
        tm.assert_series_equal(result, ser.astype("Float64"))

        # the most negative float that fits is unaffected
        ser = pd.Series([float(iinfo.min)])
        result = ser.convert_dtypes()
        tm.assert_series_equal(result, ser.astype("Int64"))

    @pytest.mark.parametrize(
        "data, expected_dtype",
        [([1.0, 2.0], "Int64"), ([1.5], "Float64"), ([np.inf], "Float64")],
    )
    def test_convert_dtypes_float16_no_overflow_warning(self, data, expected_dtype):
        # GH#68315 floats_fit_integer_dtype's float16 overflow warning (see
        # test_downcast.py) fires here too, at convert_dtypes' own guard
        ser = pd.Series(data, dtype="float16")
        with tm.assert_produces_warning(None):
            result = ser.convert_dtypes()
        tm.assert_series_equal(result, ser.astype(expected_dtype))

    def test_convert_dtypes_int_out_of_range_pyarrow(self):
        # GH#66517 pyarrow has no integer type for these either
        pytest.importorskip("pyarrow")
        ser = pd.Series([2**64], dtype=object)
        result = ser.convert_dtypes(dtype_backend="pyarrow")
        tm.assert_series_equal(result, ser)

    def test_convert_dtypes_complex(self):
        # GH 60129
        ser = pd.Series([1.5 + 3.0j, 1.5 - 3.0j])
        result = ser.convert_dtypes()
        tm.assert_series_equal(result, ser)
