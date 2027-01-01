"""test parquet compat"""

import base64
import datetime
from decimal import Decimal
from io import BytesIO
import os
import pathlib
import sys
import time
import uuid

import numpy as np
import pytest

from pandas._config import using_string_dtype

from pandas.compat.pyarrow import (
    pa_version_under17p0,
    pa_version_under18p0,
    pa_version_under19p0,
    pa_version_under20p0,
    pa_version_under26p0,
)
from pandas.errors import Pandas4Warning
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm
from pandas.util.version import Version

from pandas.io.parquet import (
    FastParquetImpl,
    PyArrowImpl,
    get_engine,
    read_parquet,
    to_parquet,
)

try:
    import pyarrow

    _HAVE_PYARROW = True
except ImportError:
    _HAVE_PYARROW = False

try:
    import fastparquet

    _HAVE_FASTPARQUET = True
    _fp_version_lt_2026_5 = Version(fastparquet.__version__) < Version("2026.5.0")
except ImportError:
    _HAVE_FASTPARQUET = False
    _fp_version_lt_2026_5 = False


pytestmark = [
    pytest.mark.filterwarnings(
        "ignore:The 'fastparquet' engine is deprecated:DeprecationWarning"
    ),
]


# setup engines & skips
@pytest.fixture(
    params=[
        pytest.param(
            "fastparquet",
            marks=pytest.mark.skipif(
                not _HAVE_FASTPARQUET,
                reason="fastparquet is not installed",
            ),
        ),
        pytest.param(
            "pyarrow",
            marks=pytest.mark.skipif(
                not _HAVE_PYARROW, reason="pyarrow is not installed"
            ),
        ),
    ]
)
def engine(request):
    return request.param


@pytest.fixture
def pa():
    if not _HAVE_PYARROW:
        pytest.skip("pyarrow is not installed")
    return "pyarrow"


@pytest.fixture
def fp():
    if not _HAVE_FASTPARQUET:
        pytest.skip("fastparquet is not installed")
    return "fastparquet"


@pytest.fixture
def df_compat():
    return pd.DataFrame({"A": [1, 2, 3], "B": "foo"}, columns=pd.Index(["A", "B"]))


@pytest.fixture
def df_cross_compat():
    df = pd.DataFrame(
        {
            "a": list("abc"),
            "b": list(range(1, 4)),
            # 'c': np.arange(3, 6).astype('u1'),
            "d": np.arange(4.0, 7.0, dtype="float64"),
            "e": [True, False, True],
            "f": pd.date_range("20130101", periods=3),
            # 'g': pd.date_range('20130101', periods=3,
            #                    tz='America/New_York'),
            # 'h': pd.date_range('20130101', periods=3, freq='ns')
        }
    )
    return df


@pytest.fixture
def df_full():
    return pd.DataFrame(
        {
            "string": list("abc"),
            "string_with_nan": ["a", np.nan, "c"],
            "string_with_none": ["a", None, "c"],
            "bytes": [b"foo", b"bar", b"baz"],
            "unicode": ["foo", "bar", "baz"],
            "int": list(range(1, 4)),
            "uint": np.arange(3, 6).astype("u1"),
            "float": np.arange(4.0, 7.0, dtype="float64"),
            "float_with_nan": [2.0, np.nan, 3.0],
            "bool": [True, False, True],
            "datetime": pd.date_range("20130101", periods=3, unit="ns"),
            "datetime_with_nat": [
                pd.Timestamp("20130101"),
                pd.NaT,
                pd.Timestamp("20130103"),
            ],
        }
    )


@pytest.fixture(
    params=[
        datetime.datetime(2019, 1, 4, 16, 41, 24, tzinfo=datetime.UTC),
        datetime.datetime(2019, 1, 4, 16, 41, 24, tzinfo=datetime.timezone.min),
        datetime.datetime(2019, 1, 4, 16, 41, 24, tzinfo=datetime.timezone.max),
        datetime.datetime.strptime("2019-01-04T16:41:24+0200", "%Y-%m-%dT%H:%M:%S%z"),
        datetime.datetime.strptime("2019-01-04T16:41:24+0215", "%Y-%m-%dT%H:%M:%S%z"),
        datetime.datetime.strptime("2019-01-04T16:41:24-0200", "%Y-%m-%dT%H:%M:%S%z"),
        datetime.datetime.strptime("2019-01-04T16:41:24-0215", "%Y-%m-%dT%H:%M:%S%z"),
    ]
)
def timezone_aware_date_list(request):
    return request.param


def check_round_trip(
    df,
    temp_file,
    engine=None,
    path=None,
    write_kwargs=None,
    read_kwargs=None,
    expected=None,
    check_names=True,
    check_like=False,
    check_dtype=True,
    repeat=2,
):
    """Verify parquet serializer and deserializer produce the same results.

    Performs a pandas to disk and disk to pandas round trip,
    then compares the 2 resulting DataFrames to verify equality.

    Parameters
    ----------
    df: Dataframe
    engine: str, optional
        'pyarrow' or 'fastparquet'
    path: str, optional
    write_kwargs: dict of str:str, optional
    read_kwargs: dict of str:str, optional
    expected: DataFrame, optional
        Expected deserialization result, otherwise will be equal to `df`
    check_names: list of str, optional
        Closed set of column names to be compared
    check_like: bool, optional
        If True, ignore the order of index & columns.
    repeat: int, optional
        How many times to repeat the test
    """
    if not isinstance(temp_file, pathlib.Path):
        raise ValueError("temp_file must be a pathlib.Path")
    write_kwargs = write_kwargs or {"compression": None}
    read_kwargs = read_kwargs or {}

    if expected is None:
        expected = df

    if engine:
        write_kwargs["engine"] = engine
        read_kwargs["engine"] = engine

    def compare(repeat):
        for _ in range(repeat):
            df.to_parquet(path, **write_kwargs)
            actual = read_parquet(path, **read_kwargs)

            if "string_with_nan" in expected:
                expected.loc[1, "string_with_nan"] = None
            tm.assert_frame_equal(
                actual,
                expected,
                check_names=check_names,
                check_like=check_like,
                check_dtype=check_dtype,
            )

    if path is None:
        path = temp_file
        compare(repeat)
    else:
        compare(repeat)


def check_partition_names(path, expected):
    """Check partitions of a parquet file are as expected.

    Parameters
    ----------
    path: str
        Path of the dataset.
    expected: iterable of str
        Expected partition names.
    """
    import pyarrow.dataset as ds

    dataset = ds.dataset(path, partitioning="hive")
    assert dataset.partitioning.schema.names == expected


def test_invalid_engine(df_compat, temp_file):
    msg = "engine must be one of 'pyarrow', 'fastparquet'"
    with pytest.raises(ValueError, match=msg):
        check_round_trip(df_compat, temp_file, "foo", "bar")


def test_engine_auto_deprecation(df_compat, pa, temp_file):
    # GH#64597
    msg = "engine='auto' is deprecated"
    path = temp_file
    with tm.assert_produces_warning(
        Pandas4Warning,
        match=msg,
        raise_on_extra_warnings=False,
        check_stacklevel=False,
    ):
        df_compat.to_parquet(path, engine="auto")
    with tm.assert_produces_warning(
        Pandas4Warning,
        match=msg,
        raise_on_extra_warnings=False,
        check_stacklevel=False,
    ):
        read_parquet(path, engine="auto")


def test_read_parquet_positional_args_deprecated(pa, temp_file):
    df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
    df.to_parquet(temp_file, engine=pa)
    msg = "all arguments of read_parquet except for the argument 'source'"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = read_parquet(temp_file, pa, ["a"])
    tm.assert_frame_equal(result, df[["a"]])


def test_options_py(df_compat, pa, using_infer_string, temp_file):
    # use the set option
    if using_infer_string and not pa_version_under19p0:
        df_compat.columns = df_compat.columns.astype("str")

    with pd.option_context("io.parquet.engine", "pyarrow"):
        check_round_trip(df_compat, temp_file)


@pytest.mark.xfail(using_string_dtype(), reason="TODO(infer_string) fastparquet")
def test_options_fp(df_compat, fp, temp_file):
    # use the set option
    msg = "The 'fastparquet' engine is deprecated"
    with pd.option_context("io.parquet.engine", "fastparquet"):
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            check_round_trip(df_compat, temp_file)


def test_options_auto(df_compat, fp, pa, temp_file):
    # use the set option

    with pd.option_context("io.parquet.engine", "auto"):
        check_round_trip(df_compat, temp_file)


def test_options_get_engine(fp, pa):
    msg = "The 'fastparquet' engine is deprecated"

    assert isinstance(get_engine("pyarrow"), PyArrowImpl)
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        assert isinstance(get_engine("fastparquet"), FastParquetImpl)

    with pd.option_context("io.parquet.engine", "pyarrow"):
        assert isinstance(get_engine("auto"), PyArrowImpl)
        assert isinstance(get_engine("pyarrow"), PyArrowImpl)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            assert isinstance(get_engine("fastparquet"), FastParquetImpl)

    with pd.option_context("io.parquet.engine", "fastparquet"):
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            assert isinstance(get_engine("auto"), FastParquetImpl)
        assert isinstance(get_engine("pyarrow"), PyArrowImpl)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            assert isinstance(get_engine("fastparquet"), FastParquetImpl)

    with pd.option_context("io.parquet.engine", "auto"):
        assert isinstance(get_engine("auto"), PyArrowImpl)
        assert isinstance(get_engine("pyarrow"), PyArrowImpl)
        with tm.assert_produces_warning(Pandas4Warning, match=msg):
            assert isinstance(get_engine("fastparquet"), FastParquetImpl)


def test_get_engine_auto_error_message():
    # Expect different error messages from get_engine(engine="auto")
    # if engines aren't installed vs. are installed but bad version
    from pandas.compat._optional import VERSIONS

    # Do we have engines installed, but a bad version of them?
    pa_min_ver = VERSIONS.get("pyarrow")
    fp_min_ver = VERSIONS.get("fastparquet")
    have_pa_bad_version = (
        False
        if not _HAVE_PYARROW
        else Version(pyarrow.__version__) < Version(pa_min_ver)
    )
    have_fp_bad_version = (
        False
        if not _HAVE_FASTPARQUET
        else Version(fastparquet.__version__) < Version(fp_min_ver)
    )
    # Do we have usable engines installed?
    have_usable_pa = _HAVE_PYARROW and not have_pa_bad_version
    have_usable_fp = _HAVE_FASTPARQUET and not have_fp_bad_version

    if not have_usable_pa and not have_usable_fp:
        # No usable engines found.
        if have_pa_bad_version:
            match = f"Pandas requires version .{pa_min_ver}. or newer of .pyarrow."
            with pytest.raises(ImportError, match=match):
                get_engine("auto")
        else:
            match = "Unable to find a usable engine; tried using: 'pyarrow'"
            with pytest.raises(ImportError, match=match):
                get_engine("auto")

        if have_fp_bad_version:
            match = f"Pandas requires version .{fp_min_ver}. or newer of .fastparquet."
            with pytest.raises(ImportError, match=match):
                get_engine("auto")
        else:
            match = (
                "Use pip, conda, or your preferred package management tool "
                "to install the fastparquet package"
            )
            with pytest.raises(ImportError, match=match):
                get_engine("auto")


@pytest.mark.xfail(using_string_dtype(), reason="TODO(infer_string) fastparquet")
def test_cross_engine_pa_fp(df_cross_compat, pa, fp, temp_file):
    # cross-compat with differing reading/writing engines
    msg = "The 'fastparquet' engine is deprecated"

    df = df_cross_compat
    df.to_parquet(temp_file, engine=pa, compression=None)

    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = read_parquet(temp_file, engine=fp)
    tm.assert_frame_equal(result, df)

    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = read_parquet(temp_file, engine=fp, columns=["a", "d"])
    tm.assert_frame_equal(result, df[["a", "d"]])


@pytest.mark.xfail(
    using_string_dtype() and _HAVE_PYARROW and _fp_version_lt_2026_5,
    reason="fastparquet < 2026.5.0 can't write ArrowStringArray",
)
def test_cross_engine_fp_pa(df_cross_compat, pa, fp, temp_file):
    # cross-compat with differing reading/writing engines
    msg = "The 'fastparquet' engine is deprecated"
    df = df_cross_compat

    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        df.to_parquet(temp_file, engine=fp, compression=None)

    result = read_parquet(temp_file, engine=pa)
    tm.assert_frame_equal(result, df)

    result = read_parquet(temp_file, engine=pa, columns=["a", "d"])
    tm.assert_frame_equal(result, df[["a", "d"]])


class Base:
    def check_error_on_write(self, df, engine, exc, err_msg, temp_file_path):
        # check that we are raising the exception on writing
        with pytest.raises(exc, match=err_msg):
            to_parquet(df, temp_file_path, engine, compression=None)

    def check_external_error_on_write(self, df, engine, exc, temp_file_path):
        # check that an external library is raising the exception on writing
        with tm.external_error_raised(exc):
            to_parquet(df, temp_file_path, engine, compression=None)


class TestBasic(Base):
    def test_error(self, engine, temp_file):
        for obj in [
            pd.Series([1, 2, 3]),
            1,
            "foo",
            pd.Timestamp("20130101"),
            np.array([1, 2, 3]),
        ]:
            msg = "to_parquet only supports IO with DataFrames"
            self.check_error_on_write(obj, engine, ValueError, msg, temp_file)

    def test_columns_dtypes(self, engine, request, temp_file):
        if engine == "fastparquet" and using_string_dtype():
            request.applymarker(
                pytest.mark.xfail(reason="TODO(infer_string) fastparquet")
            )
        df = pd.DataFrame({"string": list("abc"), "int": list(range(1, 4))})

        # unicode
        df.columns = ["foo", "bar"]
        check_round_trip(df, temp_file, engine)

    @pytest.mark.parametrize("compression", [None, "gzip", "snappy", "brotli"])
    def test_compression(self, engine, compression, temp_file):
        df = pd.DataFrame({"A": [1, 2, 3]})
        check_round_trip(
            df, temp_file, engine, write_kwargs={"compression": compression}
        )

    def test_read_columns(self, engine, request, temp_file):
        if engine == "fastparquet" and using_string_dtype():
            request.applymarker(
                pytest.mark.xfail(reason="TODO(infer_string) fastparquet")
            )
        # GH18154
        df = pd.DataFrame({"string": list("abc"), "int": list(range(1, 4))})

        expected = pd.DataFrame({"string": list("abc")})
        check_round_trip(
            df,
            temp_file,
            engine,
            expected=expected,
            read_kwargs={"columns": ["string"]},
        )

    def test_read_filters(self, engine, tmp_path):
        df = pd.DataFrame(
            {
                "int": list(range(4)),
                "part": list("aabb"),
            }
        )

        expected = pd.DataFrame({"int": [0, 1]})
        check_round_trip(
            df,
            tmp_path,
            engine,
            expected=expected,
            write_kwargs={"partition_cols": ["part"]},
            read_kwargs={"filters": [("part", "==", "a")], "columns": ["int"]},
            repeat=1,
        )

    def test_write_index(self, temp_file):
        pytest.importorskip("pyarrow")
        df = pd.DataFrame({"A": [1, 2, 3]})
        check_round_trip(df, temp_file, "pyarrow")

        indexes = [
            [2, 3, 4],
            pd.date_range("20130101", periods=3, unit="ns"),
            list("abc"),
            [1, 3, 4],
        ]
        # non-default index
        for index in indexes:
            df.index = index
            if isinstance(index, pd.DatetimeIndex):
                df.index = df.index._with_freq(None)  # freq doesn't round-trip
            check_round_trip(df, temp_file, "pyarrow")

        # index with meta-data
        df.index = [0, 1, 2]
        df.index.name = "foo"
        check_round_trip(df, temp_file, "pyarrow")

    def test_write_multiindex(self, pa, temp_file):
        # Not supported in fastparquet as of 0.1.3 or older pyarrow version
        engine = pa

        df = pd.DataFrame({"A": [1, 2, 3]})
        index = pd.MultiIndex.from_tuples([("a", 1), ("a", 2), ("b", 1)])
        df.index = index
        check_round_trip(df, temp_file, engine)

    @pytest.mark.xfail(
        using_string_dtype() and pa_version_under19p0,
        reason="With pyarrow<19 we pass a types_mapper to Table.to_pandas, which "
        "makes pyarrow drop the extension dtype of MultiIndex levels",
    )
    @pytest.mark.parametrize("freq", ["D", "M"])
    def test_write_multiindex_period_level(self, pa, temp_file, freq):
        # GH#49641 a PeriodIndex level of a MultiIndex round-tripped as the
        # underlying integer ordinals
        df = pd.DataFrame({"VALUE": [11, 22, 33]})
        periods = pd.period_range("2020-01-01", periods=3, freq=freq)
        df.index = pd.MultiIndex.from_arrays(
            [["A", "B", "C"], periods], names=["ID", "DATE"]
        )
        check_round_trip(df, temp_file, pa)

    def test_multiindex_with_columns(self, pa, temp_file):
        engine = pa
        dates = pd.date_range("01-Jan-2018", "01-Dec-2018", freq="MS", unit="ns")
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((2 * len(dates), 3)),
            columns=list("ABC"),
        )
        index1 = pd.MultiIndex.from_product(
            [["Level1", "Level2"], dates], names=["level", "date"]
        )
        index2 = index1.copy(names=None)
        for index in [index1, index2]:
            df.index = index

            check_round_trip(df, temp_file, engine)
            check_round_trip(
                df,
                temp_file,
                engine,
                read_kwargs={"columns": ["A", "B"]},
                expected=df[["A", "B"]],
            )

    def test_write_ignoring_index(self, engine, request, temp_file):
        if engine == "fastparquet" and using_string_dtype():
            request.applymarker(
                pytest.mark.xfail(reason="TODO(infer_string) fastparquet")
            )
        # ENH 20768
        # Ensure index=False omits the index from the written Parquet file.
        df = pd.DataFrame({"a": [1, 2, 3], "b": ["q", "r", "s"]})

        write_kwargs = {"compression": None, "index": False}

        # Because we're dropping the index, we expect the loaded dataframe to
        # have the default integer index.
        expected = df.reset_index(drop=True)

        check_round_trip(
            df, temp_file, engine, write_kwargs=write_kwargs, expected=expected
        )

        # Ignore custom index
        df = pd.DataFrame(
            {"a": [1, 2, 3], "b": ["q", "r", "s"]}, index=["zyx", "wvu", "tsr"]
        )

        check_round_trip(
            df, temp_file, engine, write_kwargs=write_kwargs, expected=expected
        )

        # Ignore multi-indexes as well.
        arrays = [
            ["bar", "bar", "baz", "baz", "foo", "foo", "qux", "qux"],
            ["one", "two", "one", "two", "one", "two", "one", "two"],
        ]
        df = pd.DataFrame(
            {"one": list(range(8)), "two": [-i for i in range(8)]},
            index=pd.MultiIndex.from_arrays(arrays),
        )

        expected = df.reset_index(drop=True)
        check_round_trip(
            df, temp_file, engine, write_kwargs=write_kwargs, expected=expected
        )

    def test_write_column_multiindex(self, engine, temp_file):
        # Not able to write column multi-indexes with non-string column names.
        mi_columns = pd.MultiIndex.from_tuples([("a", 1), ("a", 2), ("b", 1)])
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((4, 3)), columns=mi_columns
        )

        if engine == "fastparquet":
            self.check_error_on_write(
                df, engine, TypeError, "Column name must be a string", temp_file
            )
        elif engine == "pyarrow":
            check_round_trip(df, temp_file, engine)

    def test_write_column_multiindex_nonstring(self, engine, temp_file):
        # GH #34777

        # Not able to write column multi-indexes with non-string column names
        arrays = [
            ["bar", "bar", "baz", "baz", "foo", "foo", "qux", "qux"],
            [1, 2, 1, 2, 1, 2, 1, 2],
        ]
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((8, 8)),
            columns=pd.MultiIndex.from_arrays(arrays),
        )
        df.columns.names = ["Level1", "Level2"]
        if engine == "fastparquet":
            self.check_error_on_write(df, engine, ValueError, "Column name", temp_file)
        elif engine == "pyarrow":
            check_round_trip(df, temp_file, engine)

    def test_write_column_multiindex_string(self, pa, temp_file):
        # GH #34777
        # Not supported in fastparquet as of 0.1.3
        engine = pa

        # Write column multi-indexes with string column names
        arrays = [
            ["bar", "bar", "baz", "baz", "foo", "foo", "qux", "qux"],
            ["one", "two", "one", "two", "one", "two", "one", "two"],
        ]
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((8, 8)),
            columns=pd.MultiIndex.from_arrays(arrays),
        )
        df.columns.names = ["ColLevel1", "ColLevel2"]

        check_round_trip(df, temp_file, engine)

    def test_write_column_index_string(self, pa, temp_file):
        # GH #34777
        # Not supported in fastparquet as of 0.1.3
        engine = pa

        # Write column indexes with string column names
        arrays = ["bar", "baz", "foo", "qux"]
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((8, 4)), columns=arrays
        )
        df.columns.name = "StringCol"

        check_round_trip(df, temp_file, engine)

    def test_write_column_index_nonstring(self, engine, temp_file):
        # GH #34777

        # Write column indexes with string column names
        arrays = [1, 2, 3, 4]
        df = pd.DataFrame(
            np.random.default_rng(2).standard_normal((8, 4)), columns=arrays
        )
        df.columns.name = "NonStringCol"
        if engine == "fastparquet":
            self.check_error_on_write(
                df, engine, TypeError, "Column name must be a string", temp_file
            )
        else:
            check_round_trip(df, temp_file, engine)

    def test_dtype_backend(self, engine, request, temp_file):
        pq = pytest.importorskip("pyarrow.parquet")

        if engine == "fastparquet":
            # We are manually disabling fastparquet's
            # nullable dtype support pending discussion
            mark = pytest.mark.xfail(
                reason="Fastparquet nullable dtype support is disabled"
            )
            request.applymarker(mark)

        table = pyarrow.table(
            {
                "a": pyarrow.array([1, 2, 3, None], "int64"),
                "b": pyarrow.array([1, 2, 3, None], "uint8"),
                "c": pyarrow.array(["a", "b", "c", None]),
                "d": pyarrow.array([True, False, True, None]),
                # Test that nullable dtypes used even in absence of nulls
                "e": pyarrow.array([1, 2, 3, 4], "int64"),
                # GH 45694
                "f": pyarrow.array([1.0, 2.0, 3.0, None], "float32"),
                "g": pyarrow.array([1.0, 2.0, 3.0, None], "float64"),
            }
        )
        # write manually with pyarrow to write integers
        pq.write_table(table, temp_file)
        result1 = read_parquet(temp_file, engine=engine)
        result2 = read_parquet(temp_file, engine=engine, dtype_backend="numpy_nullable")

        assert result1["a"].dtype == np.dtype("float64")
        expected = pd.DataFrame(
            {
                "a": pd.array([1, 2, 3, None], dtype="Int64"),
                "b": pd.array([1, 2, 3, None], dtype="UInt8"),
                "c": pd.array(["a", "b", "c", None], dtype="string"),
                "d": pd.array([True, False, True, None], dtype="boolean"),
                "e": pd.array([1, 2, 3, 4], dtype="Int64"),
                "f": pd.array([1.0, 2.0, 3.0, None], dtype="Float32"),
                "g": pd.array([1.0, 2.0, 3.0, None], dtype="Float64"),
            }
        )
        if engine == "fastparquet":
            # Fastparquet doesn't support string columns yet
            # Only int and boolean
            result2 = result2.drop("c", axis=1)
            expected = expected.drop("c", axis=1)
        tm.assert_frame_equal(result2, expected)

    @pytest.mark.parametrize(
        "dtype",
        [
            "Int64",
            "UInt8",
            "boolean",
            "object",
            "datetime64[ns, UTC]",
            "float",
            "period[D]",
            "Float64",
            "string",
        ],
    )
    def test_read_empty_array(self, pa, dtype, temp_file):
        # GH #41241
        df = pd.DataFrame(
            {
                "value": pd.array([], dtype=dtype),
            }
        )
        # GH 45694
        expected = None
        if dtype == "float":
            expected = pd.DataFrame(
                {
                    "value": pd.array([], dtype="Float64"),
                }
            )
        check_round_trip(
            df,
            temp_file,
            pa,
            read_kwargs={"dtype_backend": "numpy_nullable"},
            expected=expected,
        )

    @pytest.mark.network
    @pytest.mark.single_cpu
    def test_parquet_read_from_url(
        self, request, httpserver, datapath, df_compat, engine
    ):
        if engine == "fastparquet" and using_string_dtype():
            request.applymarker(
                pytest.mark.xfail(reason="TODO(infer_string) fastparquet")
            )
        if engine != "auto":
            pytest.importorskip(engine)
        with open(datapath("io", "data", "parquet", "simple.parquet"), mode="rb") as f:
            httpserver.serve_content(content=f.read())
            df = read_parquet(httpserver.url, engine=engine)

        expected = df_compat
        if pa_version_under19p0:
            expected.columns = expected.columns.astype(object)
        tm.assert_frame_equal(df, expected)


class TestParquetPyArrow(Base):
    def test_basic(self, pa, df_full, temp_file):
        df = df_full

        # additional supported types for pyarrow
        dti = pd.date_range("20130101", periods=3, tz="Europe/Brussels")
        dti = dti._with_freq(None)  # freq doesn't round-trip
        df["datetime_tz"] = dti
        df["bool_with_none"] = [True, None, True]

        check_round_trip(df, temp_file, pa)

    def test_basic_subset_columns(self, pa, df_full, temp_file):
        # GH18628

        df = df_full
        # additional supported types for pyarrow
        df["datetime_tz"] = pd.date_range("20130101", periods=3, tz="Europe/Brussels")

        check_round_trip(
            df,
            temp_file,
            pa,
            expected=df[["string", "int"]],
            read_kwargs={"columns": ["string", "int"]},
        )

    def test_to_bytes_without_path_or_buf_provided(self, pa, df_full):
        # GH 37105
        buf_bytes = df_full.to_parquet(engine=pa)
        assert isinstance(buf_bytes, bytes)

        buf_stream = BytesIO(buf_bytes)
        res = read_parquet(buf_stream)

        expected = df_full.copy()
        expected.loc[1, "string_with_nan"] = None
        expected["datetime_with_nat"] = expected["datetime_with_nat"].astype("M8[us]")
        tm.assert_frame_equal(res, expected)

    def test_duplicate_columns(self, pa, temp_file):
        # not currently able to handle duplicate columns
        df = pd.DataFrame(np.arange(12).reshape(4, 3), columns=list("aaa")).copy()
        self.check_error_on_write(
            df, pa, ValueError, "Duplicate column names found", temp_file
        )

    def test_timedelta(self, pa, temp_file):
        df = pd.DataFrame({"a": pd.timedelta_range("1 day", periods=3)})
        check_round_trip(df, temp_file, pa)

    def test_unsupported(self, pa, temp_file):
        # mixed python objects
        df = pd.DataFrame({"a": ["a", 1, 2.0]})
        # pyarrow 0.11 raises ArrowTypeError
        # older pyarrows raise ArrowInvalid
        self.check_external_error_on_write(df, pa, pyarrow.ArrowException, temp_file)

    def test_float16(self, pa, temp_file):
        # #44847, #44914
        data = np.arange(2, 10, dtype=np.float16)
        df = pd.DataFrame(data=data, columns=["fp16"])
        check_round_trip(df, temp_file, pa)

    def test_categorical(self, pa, temp_file):
        # supported in >= 0.7.0
        df = pd.DataFrame(
            {
                "a": pd.Categorical(list("abcdef")),
                # test for null, out-of-order values, and unobserved category
                "b": pd.Categorical(
                    ["bar", "foo", "foo", "bar", None, "bar"],
                    dtype=pd.CategoricalDtype(["foo", "bar", "baz"]),
                ),
                # test for ordered flag
                "c": pd.Categorical(
                    [None, "b", "c", None, "c", "b"],
                    categories=["b", "c", "d"],
                    ordered=True,
                ),
            }
        )

        check_round_trip(df, temp_file, pa)

    def test_categorical_string_dtype_categories(
        self, pa, temp_file, string_dtype_no_object
    ):
        # GH#46863 append makes pyarrow-backed categories multi-chunk
        cats = pd.Index(["x", "y", "z"], dtype=string_dtype_no_object).append(
            pd.Index(["q"], dtype=string_dtype_no_object)
        )
        df = pd.DataFrame({"a": pd.Categorical.from_codes([0, -1, 2], categories=cats)})

        # categories are read back with the default string dtype
        expected = df.copy()
        expected["a"] = expected["a"].cat.set_categories(cats.astype("str"))
        check_round_trip(df, temp_file, pa, expected=expected)

    @pytest.mark.skipif(
        pa_version_under20p0, reason="pyarrow<20 reads dictionary indices as int32"
    )
    @pytest.mark.parametrize("n_categories, index_type", [(3, "int8"), (300, "int16")])
    def test_read_dtype_backend_pyarrow_category_index_type(
        self, pa, temp_file, n_categories, index_type
    ):
        # GH#58062
        df = pd.DataFrame({"a": pd.Categorical([f"c{i}" for i in range(n_categories)])})
        df.to_parquet(temp_file, engine=pa)

        result = read_parquet(temp_file, engine=pa, dtype_backend="pyarrow")
        assert str(result["a"].dtype.pyarrow_dtype.index_type) == index_type

    def test_read_dtype_backend_pyarrow_list_of_struct_null_field(self, pa, temp_file):
        # GH#58867 "b" holds only None, so pyarrow types it null; its child array
        #  came back too short, so reading the elements raised ArrowIndexError
        import pyarrow

        df = pd.DataFrame({"a": [[{"b": None}, {"g": "moo"}]]})
        df.to_parquet(temp_file, engine=pa)

        result = read_parquet(temp_file, engine=pa, dtype_backend="pyarrow")

        pa_type = pyarrow.list_(
            pyarrow.struct([("b", pyarrow.null()), ("g", pyarrow.string())])
        )
        assert result["a"].dtype == pd.ArrowDtype(pa_type)
        expected = [[{"b": None, "g": None}, {"b": None, "g": "moo"}]]
        assert result["a"].tolist() == expected

    @pytest.mark.single_cpu
    def test_s3_roundtrip_explicit_fs(
        self, df_compat, s3_bucket_public, s3so, pa, temp_file
    ):
        s3fs = pytest.importorskip("s3fs")
        s3 = s3fs.S3FileSystem(**s3so)
        kw = {"filesystem": s3}
        check_round_trip(
            df_compat,
            temp_file,
            pa,
            path=f"{s3_bucket_public.name}/pyarrow.parquet",
            read_kwargs=kw,
            write_kwargs=kw,
        )

    @pytest.mark.single_cpu
    def test_s3_roundtrip(self, df_compat, s3_bucket_public, s3so, pa, temp_file):
        # GH #19134
        s3so = {"storage_options": s3so}
        check_round_trip(
            df_compat,
            temp_file,
            pa,
            path=f"s3://{s3_bucket_public.name}/pyarrow.parquet",
            read_kwargs=s3so,
            write_kwargs=s3so,
        )

    @pytest.mark.single_cpu
    @pytest.mark.parametrize("partition_col", [["A"], []])
    def test_s3_roundtrip_for_dir(
        self, df_compat, s3_bucket_public, pa, partition_col, s3so, temp_file
    ):
        pytest.importorskip("s3fs")
        # GH #26388
        expected_df = df_compat.copy()

        # GH #35791
        if partition_col:
            expected_df = expected_df.astype(dict.fromkeys(partition_col, np.int32))
            partition_col_type = "category"

            expected_df[partition_col] = expected_df[partition_col].astype(
                partition_col_type
            )

        check_round_trip(
            df_compat,
            temp_file,
            pa,
            expected=expected_df,
            path=f"s3://{s3_bucket_public.name}/parquet_dir",
            read_kwargs={"storage_options": s3so},
            write_kwargs={
                "partition_cols": partition_col,
                "compression": None,
                "storage_options": s3so,
            },
            check_like=True,
            repeat=1,
        )

    def test_read_file_like_obj_support(self, df_compat, using_infer_string):
        pytest.importorskip("pyarrow")
        buffer = BytesIO()
        df_compat.to_parquet(buffer)
        df_from_buf = read_parquet(buffer)
        if using_infer_string and not pa_version_under19p0:
            df_compat.columns = df_compat.columns.astype("str")
        tm.assert_frame_equal(df_compat, df_from_buf)

    def test_expand_user(self, df_compat, monkeypatch):
        pytest.importorskip("pyarrow")
        monkeypatch.setenv("HOME", "TestingUser")
        monkeypatch.setenv("USERPROFILE", "TestingUser")
        with pytest.raises(OSError, match=r".*TestingUser.*"):
            read_parquet("~/file.parquet")
        with pytest.raises(OSError, match=r".*TestingUser.*"):
            df_compat.to_parquet("~/file.parquet")

    def test_partition_cols_supported(self, tmp_path, pa, df_full):
        # GH #23283
        partition_cols = ["bool", "int"]
        df = df_full
        df.to_parquet(tmp_path, partition_cols=partition_cols, compression=None)
        check_partition_names(tmp_path, partition_cols)
        assert read_parquet(tmp_path).shape == df.shape

    def test_partition_cols_string(self, tmp_path, pa, df_full):
        # GH #27117
        partition_cols = "bool"
        partition_cols_list = [partition_cols]
        df = df_full
        df.to_parquet(tmp_path, partition_cols=partition_cols, compression=None)
        check_partition_names(tmp_path, partition_cols_list)
        assert read_parquet(tmp_path).shape == df.shape

    @pytest.mark.parametrize(
        "path_type", [str, lambda x: x], ids=["string", "pathlib.Path"]
    )
    def test_partition_cols_pathlib(self, tmp_path, pa, df_compat, path_type):
        # GH 35902

        partition_cols = "B"
        partition_cols_list = [partition_cols]
        df = df_compat

        path = path_type(tmp_path)
        df.to_parquet(path, partition_cols=partition_cols_list)
        assert read_parquet(path).shape == df.shape

    def test_empty_dataframe(self, pa, temp_file):
        # GH #27339
        df = pd.DataFrame(index=[], columns=[])
        check_round_trip(df, temp_file, pa)

    def test_write_with_schema(self, pa, temp_file):
        import pyarrow

        df = pd.DataFrame({"x": [0, 1]})
        schema = pyarrow.schema([pyarrow.field("x", type=pyarrow.bool_())])
        out_df = df.astype(bool)
        check_round_trip(
            df, temp_file, pa, write_kwargs={"schema": schema}, expected=out_df
        )

    def test_additional_extension_arrays(self, pa, using_infer_string, temp_file):
        # test additional ExtensionArrays that are supported through the
        # __arrow_array__ protocol
        pytest.importorskip("pyarrow")
        df = pd.DataFrame(
            {
                "a": pd.Series([1, 2, 3], dtype="Int64"),
                "b": pd.Series([1, 2, 3], dtype="UInt32"),
                "c": pd.Series(["a", None, "c"], dtype="string"),
            }
        )
        if using_infer_string and pa_version_under19p0:
            check_round_trip(df, temp_file, pa, expected=df.astype({"c": "str"}))
        else:
            check_round_trip(df, temp_file, pa)

        df = pd.DataFrame({"a": pd.Series([1, 2, 3, None], dtype="Int64")})
        check_round_trip(df, temp_file, pa)

    def test_pyarrow_backed_string_array(
        self, pa, string_storage, using_infer_string, temp_file
    ):
        # test ArrowStringArray supported through the __arrow_array__ protocol
        pytest.importorskip("pyarrow")
        df = pd.DataFrame({"a": pd.Series(["a", None, "c"], dtype="string[pyarrow]")})
        with pd.option_context("string_storage", string_storage):
            if using_infer_string:
                if pa_version_under19p0:
                    expected = df.astype("str")
                else:
                    expected = df.astype(f"string[{string_storage}]")
                expected.columns = expected.columns.astype("str")
            else:
                expected = df.astype(f"string[{string_storage}]")
            check_round_trip(df, temp_file, pa, expected=expected)

    def test_additional_extension_types(self, pa, temp_file):
        # test additional ExtensionArrays that are supported through the
        # __arrow_array__ protocol + by defining a custom ExtensionType
        pytest.importorskip("pyarrow")
        df = pd.DataFrame(
            {
                "c": pd.IntervalIndex.from_tuples([(0, 1), (1, 2), (3, 4)]),
                "d": pd.period_range("2012-01-01", periods=3, freq="D"),
                # GH-45881 issue with interval with datetime64[ns] subtype
                "e": pd.IntervalIndex.from_breaks(
                    pd.date_range("2012-01-01", periods=4, freq="D")
                ),
            }
        )
        check_round_trip(df, temp_file, pa)

    def test_timestamp_nanoseconds(self, pa, temp_file):
        # with version 2.6, pyarrow defaults to writing the nanoseconds, so
        # this should work without error, even for pyarrow < 13
        ver = "2.6"
        df = pd.DataFrame({"a": pd.date_range("2017-01-01", freq="1ns", periods=10)})
        check_round_trip(df, temp_file, pa, write_kwargs={"version": ver})

    def test_timezone_aware_index(self, pa, timezone_aware_date_list, temp_file):
        idx = 5 * [timezone_aware_date_list]
        df = pd.DataFrame(index=idx, data={"index_as_col": idx})
        check_round_trip(df, temp_file, pa, check_dtype=False)

    @pytest.mark.parametrize("tz", ["UTC", "America/Denver"])
    def test_read_dtype_backend_pyarrow_timezone_aware_index(self, pa, tz, temp_file):
        # GH#56282
        idx = pd.date_range("2001-05-07", periods=3, tz=tz, unit="us", name="dt")
        df = pd.DataFrame({"a": [1, 2, 3]}, index=idx)
        df.to_parquet(temp_file, engine=pa)

        result = read_parquet(temp_file, engine=pa, dtype_backend="pyarrow")

        expected = df.astype("int64[pyarrow]")
        expected.index = idx.astype(pd.ArrowDtype(pyarrow.timestamp("us", tz=tz)))
        tm.assert_frame_equal(result, expected)

    def test_filter_row_groups(self, pa, temp_file):
        # https://github.com/pandas-dev/pandas/issues/26551
        pytest.importorskip("pyarrow")
        df = pd.DataFrame({"a": list(range(3))})
        df.to_parquet(temp_file, engine=pa)
        result = read_parquet(temp_file, engine=pa, filters=[("a", "==", 0)])
        assert len(result) == 1

    def test_nested_list_compliant(self, pa, temp_file):
        # GH#43689 nested lists use the Parquet-spec "element" field name
        pq = pytest.importorskip("pyarrow.parquet")
        df = pd.DataFrame({"a": [[[1, 2, 3]], [[4, 5, 6]]]})
        df.to_parquet(temp_file, engine=pa)

        result = pq.ParquetFile(temp_file).schema.column(0).path
        assert result == "a.list.element.list.element"

    # from the direct pyarrow.Table.from_pandas call, see GH#68426
    @pytest.mark.filterwarnings(
        "ignore:.*values returning.*:pandas.errors.Pandas4Warning"
    )
    def test_read_dtype_backend_pyarrow_config(self, pa, df_full, temp_file):
        import pyarrow

        df = df_full

        # additional supported types for pyarrow
        dti = pd.date_range("20130101", periods=3, tz="Europe/Brussels", unit="ns")
        dti = dti._with_freq(None)  # freq doesn't round-trip
        df["datetime_tz"] = dti
        df["bool_with_none"] = [True, None, True]

        pa_table = pyarrow.Table.from_pandas(df)
        expected = pa_table.to_pandas(types_mapper=pd.ArrowDtype)
        expected["datetime_with_nat"] = expected["datetime_with_nat"].astype(
            "timestamp[us][pyarrow]"
        )

        check_round_trip(
            df,
            temp_file,
            engine=pa,
            read_kwargs={"dtype_backend": "pyarrow"},
            expected=expected,
        )

    def test_read_dtype_backend_pyarrow_config_index(self, pa, temp_file):
        df = pd.DataFrame(
            {"a": [1, 2]}, index=pd.Index([3, 4], name="test"), dtype="int64[pyarrow]"
        )
        expected = df.copy()

        expected.index = expected.index.astype("int64[pyarrow]")
        check_round_trip(
            df,
            temp_file,
            engine=pa,
            read_kwargs={"dtype_backend": "pyarrow"},
            expected=expected,
        )

    @pytest.mark.parametrize(
        "columns",
        [
            [0, 1],
            pytest.param(
                [b"foo", b"bar"],
                marks=pytest.mark.xfail(
                    pa_version_under20p0,
                    raises=TypeError,
                    reason="https://github.com/apache/arrow/pull/44171",
                ),
            ),
            pytest.param(
                [
                    datetime.datetime(2011, 1, 1, 0, 0),
                    datetime.datetime(2011, 1, 1, 1, 1),
                ],
                marks=pytest.mark.xfail(
                    pa_version_under17p0,
                    reason="pa.pandas_compat passes 'datetime64' to .astype",
                ),
            ),
        ],
    )
    def test_columns_dtypes_not_invalid(self, pa, columns, temp_file):
        df = pd.DataFrame({"string": list("abc"), "int": list(range(1, 4))})

        df.columns = columns
        check_round_trip(df, temp_file, pa)

    def test_empty_columns(self, pa, temp_file):
        # GH 52034
        df = pd.DataFrame(index=pd.Index(["a", "b", "c"], name="custom name"))
        check_round_trip(df, temp_file, pa)

    def test_empty_column_multiindex(self, pa, temp_file):
        # GH#40173 reading back an empty frame with a column MultiIndex used to
        # raise inside pyarrow's metadata reconstruction
        df = pd.DataFrame(columns=pd.MultiIndex(levels=[["abc"], []], codes=[[], []]))
        # the unused "abc" level value is not preserved through the round-trip
        expected = df.copy()
        expected.columns = expected.columns.remove_unused_levels()
        check_round_trip(df, temp_file, pa, expected=expected)

    def test_df_attrs_persistence(self, temp_file, pa):
        df = pd.DataFrame(data={1: [1]})
        df.attrs = {"test_attribute": 1}
        df.to_parquet(temp_file, engine=pa)
        new_df = read_parquet(temp_file, engine=pa)
        assert new_df.attrs == df.attrs

    def test_string_inference(self, temp_file, pa, using_infer_string):
        # GH#54431
        df = pd.DataFrame(data={"a": ["x", "y"]}, index=["a", "b"])
        df.to_parquet(temp_file, engine=pa)
        result = read_parquet(temp_file, engine=pa)
        expected = df.copy()
        if pa_version_under19p0 and not using_infer_string:
            expected.columns = expected.columns.astype(object)
        tm.assert_frame_equal(result, expected)

    def test_roundtrip_decimal(self, temp_file, pa):
        # GH#54768
        import pyarrow as pa

        df = pd.DataFrame({"a": [Decimal("123.00")]}, dtype="string[pyarrow]")
        df.to_parquet(temp_file, schema=pa.schema([("a", pa.decimal128(5))]))
        result = read_parquet(temp_file)
        if pa_version_under19p0:
            expected = pd.DataFrame({"a": ["123"]}, dtype="string")
        else:
            expected = pd.DataFrame({"a": [Decimal("123.00")]}, dtype="object")
        tm.assert_frame_equal(result, expected)

    def test_infer_string_large_string_type(self, temp_file, pa):
        # GH#54798
        import pyarrow as pa
        import pyarrow.parquet as pq

        table = pa.table({"a": pa.array([None, "b", "c"], pa.large_string())})
        pq.write_table(table, temp_file)
        result = read_parquet(temp_file)
        expected = pd.DataFrame(data={"a": [None, "b", "c"]})
        tm.assert_frame_equal(result, expected)

    @pytest.mark.high_memory
    def test_string_column_above_2GB(self, temp_file, pa):
        # GH#55606 above 2GB of string data
        val1 = b"x" * 100000000
        val2 = b"x" * 147483646
        df = pd.DataFrame(
            {"strings": [val1] * 20 + [val2] + ["x"] * 20}, dtype="string"
        )
        df.to_parquet(temp_file)
        result = read_parquet(temp_file)
        assert result["strings"].dtype == "string"

    def test_non_nanosecond_timestamps(self, temp_file):
        # GH#49236
        pa = pytest.importorskip("pyarrow")
        pq = pytest.importorskip("pyarrow.parquet")

        arr = pa.array([datetime.datetime(1600, 1, 1)], type=pa.timestamp("us"))
        table = pa.table([arr], names=["timestamp"])
        pq.write_table(table, temp_file)
        result = read_parquet(temp_file)
        expected = pd.DataFrame(
            data={"timestamp": [datetime.datetime(1600, 1, 1)]},
            dtype="datetime64[us]",
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.skipif(
        pa_version_under18p0, reason="pyarrow < 18 writes unit-less datetime64 metadata"
    )
    def test_datetime64_column_index_roundtrip(self, pa, temp_file):
        # GH#55118
        df = pd.DataFrame([1, 2, 3])
        df.columns = df.columns.astype("datetime64[us]")
        check_round_trip(df, temp_file, pa)

    def test_maps_as_pydicts(self, pa, temp_file):
        pyarrow = pytest.importorskip("pyarrow")

        schema = pyarrow.schema(
            [("foo", pyarrow.map_(pyarrow.string(), pyarrow.int64()))]
        )
        df = pd.DataFrame([{"foo": {"A": 1}}, {"foo": {"B": 2}}])
        check_round_trip(
            df,
            temp_file,
            pa,
            write_kwargs={"schema": schema},
            read_kwargs={"to_pandas_kwargs": {"maps_as_pydicts": "strict"}},
        )

    def test_to_parquet_local_path_does_not_call_get_handle(
        self, pa, temp_file, monkeypatch
    ):
        # GH#65810 a local path must not go through get_handle: it opened the
        # path only to unwrap the name back to a string, so the path was opened
        # a second time and output was truncated to 0 bytes on filesystems that
        # finalize contents on close
        def fail(*args, **kwargs):
            pytest.fail("get_handle should not be called for a local path")

        monkeypatch.setattr("pandas.io.parquet.get_handle", fail)

        df = pd.DataFrame({"a": [1, 2, 3]})
        df.to_parquet(temp_file, engine=pa)

    def test_to_parquet_local_path_opens_destination_once(
        self, pa, temp_file, monkeypatch
    ):
        # GH#65810 the destination is opened once and in C++ -- pandas opens it
        # as a pa.OSFile for pyarrow to write into (GH#69022), so nothing opens
        # the path through builtins.open
        opens = []
        real_open = open
        target = os.fspath(temp_file)

        def spy_open(file, *args, **kwargs):
            if os.fspath(file) == target:
                opens.append(file)
            return real_open(file, *args, **kwargs)

        monkeypatch.setattr("builtins.open", spy_open)

        df = pd.DataFrame({"a": [1, 2, 3]})
        df.to_parquet(temp_file, engine=pa)
        assert opens == []

    def test_to_parquet_missing_parent_directory_raises(self, pa, tmp_path):
        # GH#65810 skipping get_handle must keep its parent-directory check
        df = pd.DataFrame({"a": [1, 2, 3]})
        path = tmp_path / "missing" / "out.parquet"
        msg = "Cannot save file into a non-existent directory"
        with pytest.raises(OSError, match=msg):
            df.to_parquet(path, engine=pa)

    def test_read_parquet_with_self_destruct(self, pa, temp_file):
        # GH#66509
        df = pd.DataFrame({0: [0.25]})
        check_round_trip(
            df,
            temp_file,
            engine=pa,
            read_kwargs={"to_pandas_kwargs": {"self_destruct": True}},
        )

    def test_read_parquet_url_still_uses_get_handle(self, pa, monkeypatch):
        # GH#65810 only local paths skip get_handle; non-fsspec URLs must still
        # be routed through it because pyarrow cannot fetch them
        url = "http://example.com/nonexistent.parquet"
        calls = []

        def stub(path, mode, **kwargs):
            calls.append((path, mode))
            raise ValueError("reached get_handle")

        monkeypatch.setattr("pandas.io.parquet.get_handle", stub)

        with pytest.raises(ValueError, match="reached get_handle"):
            read_parquet(url, engine=pa)
        assert calls == [(url, "rb")]

    @td.skip_if_windows  # os.chmod does not work in windows
    def test_to_parquet_unwritable_path_keeps_existing_file(self, pa, tmp_path):
        # GH#69022 pyarrow.parquet.write_table deletes a path-like target when
        # the write raises, so handing it the path let a failure to open the
        # destination destroy the file that was already there
        path = tmp_path / "out.parquet"
        pd.DataFrame({"a": [1, 2, 3]}).to_parquet(path, engine=pa)
        expected = path.read_bytes()
        path.chmod(0o444)

        try:
            with open(path, "r+b"):
                pytest.skip("Running as sudo.")
        except PermissionError:
            pass

        with pytest.raises(PermissionError, match="Failed to open local file"):
            pd.DataFrame({"a": [4, 5, 6]}).to_parquet(path, engine=pa)

        assert path.exists()
        assert path.read_bytes() == expected

    def test_to_parquet_invalid_kwarg_keeps_existing_file(self, pa, tmp_path):
        # GH#45815 pyarrow opens the destination before rejecting the kwarg
        path = tmp_path / "out.parquet"
        pd.DataFrame({"a": [1, 2, 3]}).to_parquet(path, engine=pa)
        expected = path.read_bytes()

        with pytest.raises(TypeError, match="partitions_cols"):
            pd.DataFrame({"a": [4, 5, 6]}).to_parquet(
                path, engine=pa, partitions_cols=["a"]
            )
        assert path.read_bytes() == expected

    def test_to_parquet_invalid_kwarg_directory_path(self, pa, tmp_path):
        # GH#45815 the misspelled kwarg is reported, not IsADirectoryError
        df = pd.DataFrame({"a": [1, 2, 3]})
        with pytest.raises(TypeError, match="partitions_cols"):
            df.to_parquet(tmp_path, engine=pa, partitions_cols=["a"])

    def test_to_parquet_metadata_collector(self, pa, temp_file):
        # GH#45815 the kwarg validation must not add to metadata_collector
        collector = []
        df = pd.DataFrame({"a": [1, 2, 3]})
        df.to_parquet(temp_file, engine=pa, metadata_collector=collector)
        assert len(collector) == 1
        assert collector[0].num_rows == 3

    def test_to_parquet_encryption_properties(self, pa, temp_file):
        # GH#45815 the kwarg validation must not use up encryption_properties,
        # which pyarrow<20 rejects on a second write
        pe = pytest.importorskip("pyarrow.parquet.encryption")

        class InMemoryKmsClient(pe.KmsClient):
            # toy client: wrapped key is base64(master key + data key)
            def __init__(self, config):
                pe.KmsClient.__init__(self)
                self.master_keys = config.custom_kms_conf

            def wrap_key(self, key_bytes, master_key_identifier):
                master_key = self.master_keys[master_key_identifier].encode()
                return base64.b64encode(master_key + key_bytes)

            def unwrap_key(self, wrapped_key, master_key_identifier):
                master_key = self.master_keys[master_key_identifier]
                return base64.b64decode(wrapped_key)[len(master_key) :]

        kms_config = pe.KmsConnectionConfig(
            custom_kms_conf={"footer": "0123456789012345", "col": "1234567890123450"}
        )
        factory = pe.CryptoFactory(InMemoryKmsClient)
        encryption_config = pe.EncryptionConfiguration(
            footer_key="footer", column_keys={"col": ["a"]}, double_wrapping=False
        )
        df = pd.DataFrame({"a": [1, 2, 3]})
        df.to_parquet(
            temp_file,
            engine=pa,
            encryption_properties=factory.file_encryption_properties(
                kms_config, encryption_config
            ),
        )

        result = read_parquet(
            temp_file,
            engine=pa,
            decryption_properties=factory.file_decryption_properties(kms_config),
        )
        tm.assert_frame_equal(result, df)


@pytest.mark.filterwarnings("ignore:.*values returning.*:pandas.errors.Pandas4Warning")
class TestParquetFastParquet(Base):
    def test_basic(self, fp, df_full, request, temp_file):
        if using_string_dtype():
            request.applymarker(
                pytest.mark.xfail(reason="TODO(infer_string) fastparquet")
            )
        pytz = pytest.importorskip("pytz")

        tz = pytz.timezone("America/New_York")
        df = df_full

        dti = pd.date_range("20130101", periods=3, tz=tz)
        dti = dti._with_freq(None)  # freq doesn't round-trip
        df["datetime_tz"] = dti
        df["timedelta"] = pd.timedelta_range("1 day", periods=3)
        check_round_trip(df, temp_file, fp)

    def test_columns_dtypes_invalid(self, fp, temp_file):
        df = pd.DataFrame({"string": list("abc"), "int": list(range(1, 4))})

        err = TypeError
        msg = "Column name must be a string"

        # numeric
        df.columns = [0, 1]
        self.check_error_on_write(df, fp, err, msg, temp_file)

        # bytes
        df.columns = [b"foo", b"bar"]
        self.check_error_on_write(df, fp, err, msg, temp_file)

        # python object
        df.columns = [
            datetime.datetime(2011, 1, 1, 0, 0),
            datetime.datetime(2011, 1, 1, 1, 1),
        ]
        self.check_error_on_write(df, fp, err, msg, temp_file)

    def test_duplicate_columns(self, fp, temp_file):
        # not currently able to handle duplicate columns
        df = pd.DataFrame(np.arange(12).reshape(4, 3), columns=list("aaa")).copy()
        msg = "Cannot create parquet dataset with duplicate column names"
        self.check_error_on_write(df, fp, ValueError, msg, temp_file)

    # astype(copy=False) usage in fastparquet/writer.py
    @pytest.mark.filterwarnings(
        "ignore:The copy keyword is deprecated and will:pandas.errors.Pandas4Warning"
    )
    def test_bool_with_none(self, fp, temp_file):
        df = pd.DataFrame({"a": [True, None, False]})
        expected = pd.DataFrame({"a": [1.0, np.nan, 0.0]}, dtype="float16")
        # Fastparquet bug in 0.7.1 makes it so that this dtype becomes
        # float64
        check_round_trip(df, temp_file, fp, expected=expected, check_dtype=False)

    def test_unsupported(self, fp, temp_file):
        # period
        df = pd.DataFrame({"a": pd.period_range("2013", freq="M", periods=3)})
        # error from fastparquet -> don't check exact error message
        self.check_error_on_write(df, fp, ValueError, None, temp_file)

        # mixed
        df = pd.DataFrame({"a": ["a", 1, 2.0]})
        msg = "Can't infer object conversion type"
        self.check_error_on_write(df, fp, ValueError, msg, temp_file)

    @pytest.mark.xfail(
        using_string_dtype() and _HAVE_PYARROW and _fp_version_lt_2026_5,
        reason="fastparquet < 2026.5.0 can't write ArrowStringArray",
    )
    def test_categorical(self, fp, temp_file):
        df = pd.DataFrame({"a": pd.Categorical(list("abc"))})
        check_round_trip(df, temp_file, fp)

    def test_filter_row_groups(self, fp, temp_file):
        d = {"a": list(range(3))}
        df = pd.DataFrame(d)
        df.to_parquet(temp_file, engine=fp, compression=None, row_group_offsets=1)
        result = read_parquet(temp_file, engine=fp, filters=[("a", "==", 0)])
        assert len(result) == 1

    @pytest.mark.xfail(
        using_string_dtype() and _HAVE_PYARROW,
        reason="fastparquet can't write ArrowStringArray",
    )
    @pytest.mark.single_cpu
    def test_s3_roundtrip(self, df_compat, s3_bucket_public, s3so, fp, temp_file):
        # GH #19134
        check_round_trip(
            df_compat,
            temp_file,
            fp,
            path=f"s3://{s3_bucket_public.name}/fastparquet.parquet",
            read_kwargs={"storage_options": s3so},
            write_kwargs={"compression": None, "storage_options": s3so},
        )

    @pytest.mark.xfail(
        using_string_dtype() and _HAVE_PYARROW and _fp_version_lt_2026_5,
        reason="fastparquet < 2026.5.0 can't write ArrowStringArray",
    )
    def test_partition_cols_supported(self, tmp_path, fp, df_full):
        # GH #23283
        partition_cols = ["bool", "int"]
        df = df_full
        df.to_parquet(
            tmp_path,
            engine="fastparquet",
            partition_cols=partition_cols,
            compression=None,
        )
        assert os.path.exists(tmp_path)
        import fastparquet

        actual_partition_cols = fastparquet.ParquetFile(str(tmp_path), False).cats
        assert len(actual_partition_cols) == 2

    @pytest.mark.xfail(
        using_string_dtype() and _HAVE_PYARROW and _fp_version_lt_2026_5,
        reason="fastparquet < 2026.5.0 can't write ArrowStringArray",
    )
    def test_partition_cols_string(self, tmp_path, fp, df_full):
        # GH #27117
        partition_cols = "bool"
        df = df_full
        df.to_parquet(
            tmp_path,
            engine="fastparquet",
            partition_cols=partition_cols,
            compression=None,
        )
        assert os.path.exists(tmp_path)
        import fastparquet

        actual_partition_cols = fastparquet.ParquetFile(str(tmp_path), False).cats
        assert len(actual_partition_cols) == 1

    @pytest.mark.xfail(
        using_string_dtype() and _HAVE_PYARROW and _fp_version_lt_2026_5,
        reason="fastparquet < 2026.5.0 can't write ArrowStringArray",
    )
    def test_partition_on_supported(self, tmp_path, fp, df_full):
        # GH #23283
        partition_cols = ["bool", "int"]
        df = df_full
        df.to_parquet(
            tmp_path,
            engine="fastparquet",
            compression=None,
            partition_on=partition_cols,
        )
        assert os.path.exists(tmp_path)
        import fastparquet

        actual_partition_cols = fastparquet.ParquetFile(str(tmp_path), False).cats
        assert len(actual_partition_cols) == 2

    def test_error_on_using_partition_cols_and_partition_on(
        self, tmp_path, fp, df_full
    ):
        # GH #23283
        partition_cols = ["bool", "int"]
        df = df_full
        msg = (
            "Cannot use both partition_on and partition_cols. Use partition_cols for "
            "partitioning data"
        )
        with pytest.raises(ValueError, match=msg):
            df.to_parquet(
                tmp_path,
                engine="fastparquet",
                compression=None,
                partition_on=partition_cols,
                partition_cols=partition_cols,
            )

    def test_empty_dataframe(self, fp, temp_file):
        # GH #27339
        df = pd.DataFrame()
        expected = df.copy()
        check_round_trip(df, temp_file, fp, expected=expected)

    def test_timezone_aware_index(
        self, fp, timezone_aware_date_list, request, temp_file
    ):
        idx = 5 * [timezone_aware_date_list]

        df = pd.DataFrame(index=idx, data={"index_as_col": idx})

        expected = df.copy()
        expected.index.name = "index"
        check_round_trip(df, temp_file, fp, expected=expected)

    def test_close_file_handle_on_read_error(self, temp_file):
        pathlib.Path(temp_file).write_bytes(b"breakit")
        with tm.external_error_raised(Exception):  # Not important which exception
            read_parquet(temp_file, engine="fastparquet")
        # The next line raises an error on Windows if the file is still open
        pathlib.Path(temp_file).unlink(missing_ok=False)

    def test_bytes_file_name(self, engine, temp_file):
        # GH#48944
        df = pd.DataFrame(data={"A": [0, 1], "B": [1, 0]})
        with open(temp_file, "wb") as f:
            df.to_parquet(f)

        result = read_parquet(temp_file, engine=engine)
        tm.assert_frame_equal(result, df)

    def test_filesystem_notimplemented(self, temp_file):
        pytest.importorskip("fastparquet")
        df = pd.DataFrame(data={"A": [0, 1], "B": [1, 0]})
        with pytest.raises(NotImplementedError, match="filesystem is not implemented"):
            df.to_parquet(temp_file, engine="fastparquet", filesystem="foo")

        pathlib.Path(temp_file).write_bytes(b"foo")
        with pytest.raises(NotImplementedError, match="filesystem is not implemented"):
            read_parquet(temp_file, engine="fastparquet", filesystem="foo")

    def test_invalid_filesystem(self, temp_file):
        pytest.importorskip("pyarrow")
        df = pd.DataFrame(data={"A": [0, 1], "B": [1, 0]})

        with pytest.raises(
            ValueError, match="filesystem must be a pyarrow or fsspec FileSystem"
        ):
            df.to_parquet(temp_file, engine="pyarrow", filesystem="foo")

        pathlib.Path(temp_file).write_bytes(b"foo")
        with pytest.raises(
            ValueError, match="filesystem must be a pyarrow or fsspec FileSystem"
        ):
            read_parquet(temp_file, engine="pyarrow", filesystem="foo")

    def test_unsupported_pa_filesystem_storage_options(self, temp_file):
        pa_fs = pytest.importorskip("pyarrow.fs")
        df = pd.DataFrame(data={"A": [0, 1], "B": [1, 0]})

        with pytest.raises(
            NotImplementedError,
            match="storage_options not supported with a pyarrow FileSystem.",
        ):
            df.to_parquet(
                temp_file,
                engine="pyarrow",
                filesystem=pa_fs.LocalFileSystem(),
                storage_options={"foo": "bar"},
            )

        pathlib.Path(temp_file).write_bytes(b"foo")
        with pytest.raises(
            NotImplementedError,
            match="storage_options not supported with a pyarrow FileSystem.",
        ):
            read_parquet(
                temp_file,
                engine="pyarrow",
                filesystem=pa_fs.LocalFileSystem(),
                storage_options={"foo": "bar"},
            )

    def test_invalid_dtype_backend(self, engine, temp_file):
        msg = (
            "dtype_backend numpy is invalid, only 'numpy_nullable' and "
            "'pyarrow' are allowed."
        )
        df = pd.DataFrame({"int": list(range(1, 4))})
        df.to_parquet(temp_file)
        with pytest.raises(ValueError, match=msg):
            read_parquet(temp_file, dtype_backend="numpy")


@pytest.mark.xfail(
    pa_version_under26p0,
    reason="Upstream PyArrow fails to cast FIXED_LEN_BYTE_ARRAY to UUID - GH 61602",
)
@td.skip_if_no("pyarrow", min_version="24.0.0")
def test_to_parquet_uuid_supported(temp_file):
    # GH 61602
    expected = pd.DataFrame({"id": [uuid.uuid4(), uuid.uuid4()]})

    expected.to_parquet(temp_file, engine="pyarrow")

    result = read_parquet(temp_file, engine="pyarrow")

    tm.assert_frame_equal(result, expected)


class TestParquetChunksize(Base):
    def test_read_parquet_chunksize_preserves_all_rows(self, pa, tmp_path):
        path = tmp_path / "test.parquet"
        df = pd.DataFrame({"a": range(100)})
        df.to_parquet(path, engine=pa)

        chunks = list(read_parquet(path, engine=pa, chunksize=30))
        result = pd.concat(chunks, ignore_index=True)
        tm.assert_frame_equal(result, df)

    @pytest.mark.parametrize("directory", [False, True])
    def test_read_parquet_chunksize_spans_row_groups(self, pa, tmp_path, directory):
        path = tmp_path / "test.parquet"
        pd.DataFrame({"a": range(500)}).to_parquet(path, engine=pa, row_group_size=200)
        source = tmp_path if directory else path

        chunks = list(read_parquet(source, engine=pa, chunksize=300))
        assert [len(c) for c in chunks] == [300, 200]

    @pytest.mark.parametrize("directory", [False, True])
    def test_read_parquet_chunksize_no_columns(self, pa, tmp_path, directory):
        # chunks without columns still count their rows
        path = tmp_path / "test.parquet"
        pd.DataFrame({"a": range(5)}).to_parquet(path, engine=pa)
        source = tmp_path if directory else path

        chunks = list(read_parquet(source, engine=pa, columns=[], chunksize=2))
        assert [chunk.shape for chunk in chunks] == [(2, 0), (2, 0), (1, 0)]

    def test_read_parquet_chunksize_fastparquet_not_implemented(self, fp, tmp_path):
        path = tmp_path / "test.parquet"
        pd.DataFrame({"a": range(10)}).to_parquet(path, engine=fp)

        with pytest.raises(NotImplementedError, match="chunksize"):
            read_parquet(path, engine=fp, chunksize=5)

    def test_read_parquet_chunksize_context_manager(self, pa, tmp_path):
        path = tmp_path / "test.parquet"
        pd.DataFrame({"a": range(10)}).to_parquet(path, engine=pa)

        with read_parquet(path, engine=pa, chunksize=5) as reader:
            assert isinstance(reader, pd.api.typing.ParquetFileReader)
            chunks = list(reader)
        assert len(chunks) == 2

    def test_read_parquet_chunksize_close_closes_file(self, pa, tmp_path):
        # pyarrow opens a local path itself, so there is no pandas handle and
        # closing the reader has to close pyarrow's ParquetFile
        path = tmp_path / "test.parquet"
        pd.DataFrame({"a": range(10)}).to_parquet(path, engine=pa)

        with read_parquet(path, engine=pa, chunksize=5) as reader:
            next(reader)
        assert reader._source.closed

    @pytest.mark.parametrize(
        "index", [pd.RangeIndex(10), pd.RangeIndex(10, 30, 2, name="r")]
    )
    @pytest.mark.parametrize("chunksize", [3, 10])
    def test_read_parquet_chunksize_continues_index(
        self, pa, tmp_path, index, chunksize
    ):
        # Chunked readers (read_csv, read_json, ...) yield a running row
        # position across chunks rather than restarting at 0 each time.
        path = tmp_path / "test.parquet"
        df = pd.DataFrame({"a": range(10)}, index=index)
        df.to_parquet(path, engine=pa)

        chunks = list(read_parquet(path, engine=pa, chunksize=chunksize))
        result = pd.concat(chunks)
        tm.assert_index_equal(result.index, df.index, exact=True)

    def test_read_parquet_chunksize_preserves_attrs(self, pa, tmp_path):
        path = tmp_path / "test.parquet"
        df = pd.DataFrame({"a": range(10)})
        df.attrs["foo"] = "bar"
        df.to_parquet(path, engine=pa)

        chunk = next(read_parquet(path, engine=pa, chunksize=5))
        assert chunk.attrs == {"foo": "bar"}

    @pytest.mark.parametrize("columns", [None, ["a", "part"]])
    def test_read_parquet_chunksize_partitioned_directory(self, pa, tmp_path, columns):
        df = pd.DataFrame({"a": range(20), "part": [0] * 10 + [1] * 10})
        df.to_parquet(tmp_path, engine=pa, partition_cols=["part"])

        chunks = list(read_parquet(tmp_path, engine=pa, columns=columns, chunksize=3))
        # chunks run across the files of the partitions
        assert [len(chunk) for chunk in chunks] == [3] * 6 + [2]
        expected = read_parquet(tmp_path, engine=pa, columns=columns)
        tm.assert_frame_equal(pd.concat(chunks), expected)

    @pytest.mark.parametrize("partition_cols", [None, ["part"]])
    def test_read_parquet_chunksize_columns_keeps_index(
        self, pa, tmp_path, partition_cols
    ):
        path = tmp_path if partition_cols else tmp_path / "test.parquet"
        df = pd.DataFrame(
            {"a": range(4), "part": ["x", "x", "y", "y"]},
            index=pd.Index(list("wxyz"), name="key"),
        )
        df.to_parquet(path, engine=pa, partition_cols=partition_cols)

        chunks = list(read_parquet(path, engine=pa, columns=["a"], chunksize=2))
        expected = read_parquet(path, engine=pa, columns=["a"])
        tm.assert_index_equal(expected.index, df.index)
        tm.assert_frame_equal(pd.concat(chunks), expected)

    def test_read_parquet_chunksize_filters_not_implemented(self, pa, tmp_path):
        path = tmp_path / "test.parquet"
        df = pd.DataFrame({"a": range(10), "b": ["x"] * 5 + ["y"] * 5})
        df.to_parquet(path, engine=pa)

        with pytest.raises(NotImplementedError, match="filters"):
            list(read_parquet(path, engine=pa, chunksize=5, filters=[("b", "==", "x")]))

    @pytest.mark.parametrize("chunksize", [0, -1, 2.5, True, "5"])
    def test_read_parquet_chunksize_invalid_raises(self, pa, tmp_path, chunksize):
        path = tmp_path / "test.parquet"
        pd.DataFrame({"a": range(10)}).to_parquet(path, engine=pa)

        with pytest.raises(ValueError, match="'chunksize' must be an integer >=1"):
            read_parquet(path, engine=pa, chunksize=chunksize)

    def test_read_parquet_chunksize_unsupported_kwarg_raises(self, pa, tmp_path):
        path = tmp_path / "test.parquet"
        pd.DataFrame({"a": range(10)}).to_parquet(path, engine=pa)

        with pytest.raises(TypeError, match="this_is_bogus"):
            list(read_parquet(path, engine=pa, chunksize=5, this_is_bogus=True))

    def test_read_parquet_chunksize_forwards_kwargs(self, pa, tmp_path):
        path = tmp_path / "test.parquet"
        df = pd.DataFrame({"a": range(10)})
        df.to_parquet(path, engine=pa)

        chunks = list(read_parquet(path, engine=pa, chunksize=5, use_threads=False))
        result = pd.concat(chunks)
        tm.assert_frame_equal(result, df)

    def test_read_parquet_chunksize_forwards_kwargs_partitioned_directory(
        self, pa, tmp_path
    ):
        df = pd.DataFrame({"a": range(20), "part": [0] * 10 + [1] * 10})
        df.to_parquet(tmp_path, engine=pa, partition_cols=["part"])

        chunks = list(read_parquet(tmp_path, engine=pa, chunksize=5, use_threads=False))
        assert sum(len(chunk) for chunk in chunks) == 20

    @pytest.mark.parametrize("partition_cols", [None, ["part"]])
    def test_read_parquet_chunksize_read_table_kwargs(
        self, pa, tmp_path, partition_cols
    ):
        # read_table()'s options for how to read the data, such as
        # read_dictionary, apply with chunksize too
        path = tmp_path if partition_cols else tmp_path / "test.parquet"
        df = pd.DataFrame({"a": list("xyzx"), "part": ["p", "p", "q", "q"]})
        df.to_parquet(path, engine=pa, partition_cols=partition_cols)

        # whether the dictionary becomes a categorical depends on the pyarrow
        # version, so compare with a read without chunksize (categories differ
        # between chunks, so only the type of dtype)
        full = read_parquet(path, engine=pa, read_dictionary=["a"])
        expected = type(full["a"].dtype)
        reader = read_parquet(path, engine=pa, chunksize=2, read_dictionary=["a"])
        for chunk in reader:
            assert type(chunk["a"].dtype) is expected

    @pytest.mark.skipif(pa_version_under19p0, reason="pyarrow.json_ is new in 19.0")
    def test_read_parquet_chunksize_directory_extension_types(self, pa, tmp_path):
        # Without a stored Arrow schema, as non-Arrow writers produce, a Parquet
        # JSON column is read as arrow.json only with read_table()'s default
        # arrow_extensions_enabled=True (pyarrow >= 21)
        pq = pytest.importorskip("pyarrow.parquet")
        table = pyarrow.table(
            {"j": pyarrow.array(['{"k": 1}', '{"k": 2}'], type=pyarrow.json_())}
        )
        for part in ["x", "y"]:
            (tmp_path / f"part={part}").mkdir()
            pq.write_table(
                table, tmp_path / f"part={part}" / "0.parquet", store_schema=False
            )

        reader = read_parquet(tmp_path, engine=pa, dtype_backend="pyarrow", chunksize=2)
        expected = read_parquet(tmp_path, engine=pa, dtype_backend="pyarrow")
        tm.assert_frame_equal(pd.concat(reader), expected)

    def test_read_parquet_without_pyarrow_dataset(self, pa, tmp_path, monkeypatch):
        # pyarrow.dataset is an optional part of pyarrow, which reading a file
        # doesn't need, with or without chunksize
        path = tmp_path / "test.parquet"
        df = pd.DataFrame({"a": range(10)})
        df.to_parquet(path, engine=pa)
        monkeypatch.setitem(sys.modules, "pyarrow.dataset", None)

        tm.assert_frame_equal(read_parquet(path, engine=pa), df)
        tm.assert_frame_equal(pd.concat(read_parquet(path, engine=pa, chunksize=5)), df)

    @pytest.mark.parametrize("directory", [False, True])
    def test_read_parquet_chunksize_bounded_memory(self, pa, tmp_path, directory):
        # pyarrow's default pre-buffering keeps the row groups it buffers until
        # the file is closed, and a dataset scan reads ahead of a slow
        # consumer, so a chunked read could end up holding the whole file
        path = tmp_path / "test.parquet"
        n = 200_000
        pd.DataFrame({"a": np.arange(n)}).to_parquet(
            path, engine=pa, row_group_size=2_000, compression=None
        )
        source = tmp_path if directory else path

        before = pyarrow.total_allocated_bytes()
        peak = 0
        for _ in read_parquet(source, engine=pa, chunksize=2_000):
            # give a scan that reads ahead time to do so
            time.sleep(0.001)
            peak = max(peak, pyarrow.total_allocated_bytes() - before)
        assert peak < n * 8 / 4

    @pytest.mark.parametrize("partition_cols", [None, ["part"]])
    def test_read_parquet_chunksize_missing_column_raises(
        self, pa, tmp_path, partition_cols
    ):
        # like read_table(), raise for a column that isn't in the data rather
        # than leaving it out of the chunks
        path = tmp_path if partition_cols else tmp_path / "test.parquet"
        df = pd.DataFrame({"a": range(4), "part": ["x", "x", "y", "y"]})
        df.to_parquet(path, engine=pa, partition_cols=partition_cols)

        with pytest.raises(ValueError, match="typo"):
            list(read_parquet(path, engine=pa, columns=["a", "typo"], chunksize=2))

    def test_read_parquet_chunksize_nested_field_not_implemented(self, pa, tmp_path):
        # iter_batches() gives the dotted path to a field inside a nested column
        # as that column cut down to the field, where read_table() gives the
        # field itself
        path = tmp_path / "test.parquet"
        pd.DataFrame({"s": [{"x": 1, "y": 2}, {"x": 3, "y": 4}]}).to_parquet(
            path, engine=pa
        )

        with pytest.raises(NotImplementedError, match="nested"):
            read_parquet(path, engine=pa, columns=["s.x"], chunksize=1)

    @pytest.mark.parametrize("keyword", ["schema", "partitioning", "ignore_prefixes"])
    def test_read_parquet_chunksize_dataset_kwargs_not_implemented(
        self, pa, tmp_path, keyword
    ):
        # read_table() reads a file through a ParquetDataset, which takes these,
        # but ParquetFile doesn't
        path = tmp_path / "test.parquet"
        pd.DataFrame({"a": range(4)}).to_parquet(path, engine=pa)
        value = {
            "schema": pyarrow.schema([("a", pyarrow.int32())]),
            "partitioning": "hive",
            "ignore_prefixes": ["_"],
        }[keyword]

        with pytest.raises(NotImplementedError, match=keyword):
            read_parquet(path, engine=pa, chunksize=2, **{keyword: value})

    @pytest.mark.parametrize("directory", [False, True])
    def test_read_parquet_chunksize_empty(self, pa, tmp_path, directory):
        # like read_csv(chunksize=...), yield one empty chunk with the columns
        # rather than none
        path = tmp_path / "test.parquet"
        pd.DataFrame({"a": pd.Series([], dtype="int64")}).to_parquet(path, engine=pa)
        source = tmp_path if directory else path

        chunks = list(read_parquet(source, engine=pa, chunksize=5))
        assert len(chunks) == 1
        tm.assert_frame_equal(chunks[0], read_parquet(source, engine=pa))
