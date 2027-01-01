from contextlib import closing
import re

import numpy as np
import pytest

from pandas.compat import is_platform_windows
from pandas.errors import Pandas4Warning

import pandas as pd
import pandas._testing as tm

from pandas.io.pytables import TableIterator

tables = pytest.importorskip("tables")

pytestmark = [pytest.mark.single_cpu]


def test_read_missing_key_close_store(temp_h5_path):
    # GH 25766
    df = pd.DataFrame({"a": range(2), "b": range(2)})
    df.to_hdf(temp_h5_path, key="k1")

    with pytest.raises(KeyError, match="'No object named k2 in the file'"):
        pd.read_hdf(temp_h5_path, "k2")

    # smoke test to test that file is properly closed after
    # read with KeyError before another write
    df.to_hdf(temp_h5_path, key="k2")


def test_read_index_error_close_store(temp_h5_path):
    # GH 25766
    df = pd.DataFrame({"A": [], "B": []}, index=[])
    df.to_hdf(temp_h5_path, key="k1")

    with pytest.raises(IndexError, match=r"list index out of range"):
        pd.read_hdf(temp_h5_path, "k1", stop=0)

    # smoke test to test that file is properly closed after
    # read with IndexError before another write
    df.to_hdf(temp_h5_path, key="k1")


def test_read_other_error_closes_store(temp_h5_path, monkeypatch):
    # GH 28430 read_hdf must close a store it opened on *any* error from
    # select, not only ValueError/TypeError/LookupError
    df = pd.DataFrame({"a": range(2), "b": range(2)})
    df.to_hdf(temp_h5_path, key="k1")

    def raise_assertion(*args, **kwargs):
        raise AssertionError("gaps in blocks ref_loc")

    monkeypatch.setattr(pd.HDFStore, "select", raise_assertion)

    with pytest.raises(AssertionError, match="gaps in blocks ref_loc"):
        pd.read_hdf(temp_h5_path, "k1")

    # smoke test to test that file is properly closed after the error,
    # so we can reopen it for writing
    df.to_hdf(temp_h5_path, key="k1")


def test_read_missing_key_opened_store(temp_h5_path):
    # GH 28699
    df = pd.DataFrame({"a": range(2), "b": range(2)})
    df.to_hdf(temp_h5_path, key="k1")

    with pd.HDFStore(temp_h5_path, "r") as store:
        with pytest.raises(KeyError, match="'No object named k2 in the file'"):
            pd.read_hdf(store, "k2")

        # Test that the file is still open after a KeyError and that we can
        # still read from it.
        pd.read_hdf(store, "k1")


def test_read_column(temp_hdfstore):
    df = pd.DataFrame(
        np.random.default_rng(2).standard_normal((10, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.date_range("2000-01-01", periods=10, freq="B"),
    )

    # GH 17912
    # HDFStore.select_column should raise a KeyError
    # exception if the key is not a valid store
    with pytest.raises(KeyError, match="No object named df in the file"):
        temp_hdfstore.select_column("df", "index")

    temp_hdfstore.append("df", df)
    # error
    with pytest.raises(
        KeyError, match=re.escape("'column [foo] not found in the table'")
    ):
        temp_hdfstore.select_column("df", "foo")

    msg = re.escape("select_column() got an unexpected keyword argument 'where'")
    with pytest.raises(TypeError, match=msg):
        temp_hdfstore.select_column("df", "index", where=["index>5"])

    # valid
    result = temp_hdfstore.select_column("df", "index")
    tm.assert_almost_equal(result.values, pd.Series(df.index).values)
    assert isinstance(result, pd.Series)

    # not a data indexable column
    msg = re.escape(
        "column [values_block_0] can not be extracted individually; "
        "it is not data indexable"
    )
    with pytest.raises(ValueError, match=msg):
        temp_hdfstore.select_column("df", "values_block_0")

    # a data column
    df2 = df.copy()
    df2["string"] = "foo"
    temp_hdfstore.append("df2", df2, data_columns=["string"])
    result = temp_hdfstore.select_column("df2", "string")
    tm.assert_almost_equal(result.values, df2["string"].values)

    # a data column with NaNs, result excludes the NaNs
    df3 = df.copy()
    df3["string"] = "foo"
    df3.loc[df3.index[4:6], "string"] = np.nan
    temp_hdfstore.append("df3", df3, data_columns=["string"])
    result = temp_hdfstore.select_column("df3", "string")
    tm.assert_almost_equal(result.values, df3["string"].values)

    # start/stop
    result = temp_hdfstore.select_column("df3", "string", start=2)
    tm.assert_almost_equal(result.values, df3["string"].values[2:])

    result = temp_hdfstore.select_column("df3", "string", start=-2)
    tm.assert_almost_equal(result.values, df3["string"].values[-2:])

    result = temp_hdfstore.select_column("df3", "string", stop=2)
    tm.assert_almost_equal(result.values, df3["string"].values[:2])

    result = temp_hdfstore.select_column("df3", "string", stop=-2)
    tm.assert_almost_equal(result.values, df3["string"].values[:-2])

    result = temp_hdfstore.select_column("df3", "string", start=2, stop=-2)
    tm.assert_almost_equal(result.values, df3["string"].values[2:-2])

    result = temp_hdfstore.select_column("df3", "string", start=-2, stop=2)
    tm.assert_almost_equal(result.values, df3["string"].values[-2:2])

    # GH 10392 - make sure column name is preserved
    df4 = pd.DataFrame({"A": np.random.default_rng(2).standard_normal(10), "B": "foo"})
    temp_hdfstore.append("df4", df4, data_columns=True)
    expected = df4["B"]
    result = temp_hdfstore.select_column("df4", "B")
    tm.assert_series_equal(result, expected)


def test_pytables_native_read(datapath):
    with pd.HDFStore(
        datapath("io", "data", "legacy_hdf/pytables_native.h5"), mode="r"
    ) as store:
        d2 = store["detector/readout"]
    assert isinstance(d2, pd.DataFrame)


@pytest.mark.skipif(is_platform_windows(), reason="native2 read fails oddly on windows")
def test_pytables_native2_read(datapath):
    with pd.HDFStore(
        datapath("io", "data", "legacy_hdf", "pytables_native2.h5"), mode="r"
    ) as store:
        str(store)
        d1 = store["detector"]
    assert isinstance(d1, pd.DataFrame)


def test_read_hdf_legacy_freq_none_attr(temp_h5_path):
    # GH#33186 old versions of pandas (<=0.15.x) wrote a freq=None attr on
    # every index node, including non-datetimelike ones. Reading such a file
    # must not try to coerce e.g. a string/integer index into a TimedeltaIndex.
    df = pd.DataFrame(
        {"x": [1.0, 2.0, 3.0], "frame": [0, 0, 0]},
        index=pd.Index([0, 1, 2]),
    )
    df.to_hdf(temp_h5_path, key="features", mode="w")

    with tables.open_file(temp_h5_path, mode="a") as handle:
        for name in ["axis1", "block0_items", "block1_items"]:
            handle.get_node(f"/features/{name}")._v_attrs.freq = None

    result = pd.read_hdf(temp_h5_path, "features")
    tm.assert_frame_equal(result, df)


def test_read_hdf_open_store(temp_h5_path):
    # GH10330
    # No check for non-string path_or-buf, and no test of open store
    df = pd.DataFrame(
        np.random.default_rng(2).random((4, 5)),
        index=list("abcd"),
        columns=list("ABCDE"),
    )
    df.index.name = "letters"
    df = df.set_index(keys="E", append=True)

    df.to_hdf(temp_h5_path, key="df", mode="w")
    direct = pd.read_hdf(temp_h5_path, "df")
    with pd.HDFStore(temp_h5_path, mode="r") as store:
        indirect = pd.read_hdf(store, "df")
        tm.assert_frame_equal(direct, indirect)
        assert store.is_open


def test_read_hdf_index_not_view(temp_h5_path):
    # GH 37441
    # Ensure that the index of the DataFrame is not a view
    # into the original recarray that pytables reads in
    df = pd.DataFrame(
        np.random.default_rng(2).random((4, 5)),
        index=[0, 1, 2, 3],
        columns=list("ABCDE"),
    )

    df.to_hdf(temp_h5_path, key="df", mode="w", format="table")

    df2 = pd.read_hdf(temp_h5_path, "df")
    assert df2.index._data.base is None
    tm.assert_frame_equal(df, df2)


def test_read_hdf_iterator(temp_h5_path):
    df = pd.DataFrame(
        np.random.default_rng(2).random((4, 5)),
        index=list("abcd"),
        columns=list("ABCDE"),
    )
    df.index.name = "letters"
    df = df.set_index(keys="E", append=True)

    df.to_hdf(temp_h5_path, key="df", mode="w", format="t")
    direct = pd.read_hdf(temp_h5_path, "df")
    iterator = pd.read_hdf(temp_h5_path, "df", iterator=True)
    with closing(iterator.store):
        assert isinstance(iterator, TableIterator)
        indirect = next(iterator.__iter__())
    tm.assert_frame_equal(direct, indirect)


def test_read_nokey(temp_h5_path):
    # GH10443
    df = pd.DataFrame(
        np.random.default_rng(2).random((4, 5)),
        index=list("abcd"),
        columns=list("ABCDE"),
    )

    # Categorical dtype not supported for "fixed" format. So no need
    # to test with that dtype in the dataframe here.
    df.to_hdf(temp_h5_path, key="df", mode="a")
    reread = pd.read_hdf(temp_h5_path)
    tm.assert_frame_equal(df, reread)
    df.to_hdf(temp_h5_path, key="df2", mode="a")

    msg = "key must be provided when HDF5 file contains multiple datasets."
    with pytest.raises(ValueError, match=msg):
        pd.read_hdf(temp_h5_path)


def test_read_nokey_table(temp_h5_path):
    # GH13231
    df = pd.DataFrame({"i": range(5), "c": pd.Series(list("abacd"), dtype="category")})

    df.to_hdf(temp_h5_path, key="df", mode="a", format="table")
    reread = pd.read_hdf(temp_h5_path)
    tm.assert_frame_equal(df, reread)
    df.to_hdf(temp_h5_path, key="df2", mode="a", format="table")

    msg = "key must be provided when HDF5 file contains multiple datasets."
    with pytest.raises(ValueError, match=msg):
        pd.read_hdf(temp_h5_path)


def test_read_nokey_empty(temp_h5_path):
    store = pd.HDFStore(temp_h5_path)
    store.close()
    msg = re.escape(
        "Dataset(s) incompatible with Pandas data types, not table, or no "
        "datasets found in HDF5 file."
    )
    with pytest.raises(ValueError, match=msg):
        pd.read_hdf(temp_h5_path)


def test_read_from_pathlib_path(temp_h5_path):
    # GH11773
    expected = pd.DataFrame(
        np.random.default_rng(2).random((4, 5)),
        index=list("abcd"),
        columns=list("ABCDE"),
    )

    expected.to_hdf(temp_h5_path, key="df", mode="a")
    actual = pd.read_hdf(temp_h5_path, key="df")

    tm.assert_frame_equal(expected, actual)


@pytest.mark.parametrize("format", ["fixed", "table"])
def test_read_hdf_series_mode_r(temp_h5_path, format):
    # GH 16583
    # Tests that reading a Series saved to an HDF file
    # still works if a mode='r' argument is supplied
    series = pd.Series(range(10), dtype=np.float64)
    series.to_hdf(temp_h5_path, key="data", format=format)
    result = pd.read_hdf(temp_h5_path, key="data", mode="r")
    tm.assert_series_equal(result, series)


def test_read_infer_string(temp_h5_path):
    # GH#54431
    df = pd.DataFrame({"a": ["a", "b", np.nan]})
    df.to_hdf(temp_h5_path, key="data", format="table")
    result = pd.read_hdf(temp_h5_path, key="data", mode="r")
    tm.assert_frame_equal(result, df)


def test_read_hdf_positional_args_deprecated(temp_h5_path):
    df = pd.DataFrame({"a": [1, 2]})
    df.to_hdf(temp_h5_path, key="df")
    with tm.assert_produces_warning(None):
        result = pd.read_hdf(temp_h5_path, "df")
    tm.assert_frame_equal(result, df)

    msg = "all arguments of read_hdf except for the arguments 'source' and 'key'"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        result = pd.read_hdf(temp_h5_path, "df", "r")
    tm.assert_frame_equal(result, df)


def test_hdfstore_read_datetime64_unit_s(temp_hdfstore):
    # GH 59004
    df_s = pd.DataFrame(["2001-01-01", "2002-02-02"], dtype="datetime64[s]")
    temp_hdfstore.put("df_s", df_s, track_times=False)
    df_fromstore = temp_hdfstore.get("df_s")
    tm.assert_frame_equal(df_s, df_fromstore)
