"""
Tests for the pandas.io.common functionalities
"""

import codecs
import contextlib
import errno
from functools import partial
import inspect
from io import (
    BytesIO,
    IOBase,
    StringIO,
)
import mmap
import os
from pathlib import Path
import pickle
import re
import sqlite3
import tempfile

import numpy as np
import pytest

from pandas.compat import (
    PY314,
    WASM,
    is_platform_windows,
)
from pandas.compat.pyarrow import pa_version_under19p0
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm

from pandas.io import sql
import pandas.io.common as icom


class CustomFSPath:
    """For testing fspath on unknown objects"""

    def __init__(self, path) -> None:
        self.path = path

    def __fspath__(self):
        return self.path


class CustomFSPathReadWrite(CustomFSPath):
    """PathLike with read/write convenience methods, like py.path.local"""

    def read(self, mode="r"):
        with open(self.path, mode) as fh:
            return fh.read()

    def write(self, data, mode="w"):
        with open(self.path, mode) as fh:
            fh.write(data)


HERE = os.path.abspath(os.path.dirname(__file__))


# https://github.com/cython/cython/issues/1720
class TestCommonIOCapabilities:
    data1 = """index,A,B,C,D
foo,2,3,4,5
bar,7,8,9,10
baz,12,13,14,15
qux,12,13,14,15
foo2,12,13,14,15
bar2,12,13,14,15
"""

    def test_expand_user(self):
        filename = "~/sometest"
        expanded_name = icom._expand_user(filename)

        assert expanded_name != filename
        assert os.path.isabs(expanded_name)
        assert os.path.expanduser(filename) == expanded_name

    def test_expand_user_normal_path(self):
        filename = "/somefolder/sometest"
        expanded_name = icom._expand_user(filename)

        assert expanded_name == filename
        assert os.path.expanduser(filename) == expanded_name

    def test_stringify_path_pathlib(self):
        rel_path = icom.stringify_path(Path("."))
        assert rel_path == "."
        redundant_path = icom.stringify_path(Path("foo//bar"))
        assert redundant_path == os.path.join("foo", "bar")

    @pytest.mark.parametrize("path_cls", [CustomFSPath, CustomFSPathReadWrite])
    def test_stringify_path_fspath(self, path_cls):
        # GH#71769 for CustomFSPathReadWrite
        p = path_cls("foo/bar.csv")
        result = icom.stringify_path(p)
        assert result == "foo/bar.csv"

    def test_stringify_file_and_path_like(self, temp_file):
        # GH 38125: do not stringify file objects that are also path-like
        fsspec = pytest.importorskip("fsspec")
        with fsspec.open(f"file://{temp_file}", mode="wb") as fsspec_obj:
            assert fsspec_obj == icom.stringify_path(fsspec_obj)

    @pytest.mark.parametrize("path_type", [str, CustomFSPath, Path])
    def test_infer_compression_from_path(self, compression_format, path_type):
        extension, expected = compression_format
        path = path_type("foo/bar.csv" + extension)
        compression = icom.infer_compression(path, compression="infer")
        assert compression == expected

    @pytest.mark.parametrize(
        "url, expected",
        [
            ("http://example.com/data.csv.gz?sig=abc", "gzip"),
            ("https://example.com/data.csv.gz", "gzip"),
            ("https://example.com/data.csv.gz?sig=abc", "gzip"),
            ("https://example.com/data.csv.gz?sig=abc#fragment", "gzip"),
            ("https://example.com/data.csv.bz2?download=1", "bz2"),
            ("s3://bucket/data.csv.zip?versionId=123", "zip"),
            ("memory://archive.zip", "zip"),
            ("memory://name?tag.zip", "zip"),
            ("memory://archive.zip?sig=abc", None),
            ("memory://archive.zip#frag", None),
            ("file:///tmp/data%3Fdraft.csv.gz", "gzip"),
            ("file:///tmp/data.csv.gz%3Fdraft", None),
            ("ftp://example.com/data?draft.csv.gz", "gzip"),
            ("ftp://example.com/data.csv.gz?draft", None),
            ("https://example.com/data.csv?sig=abc", None),
        ],
    )
    def test_infer_compression_from_url_path(self, url, expected):
        # GH#72546 query and fragment semantics depend on the storage protocol
        assert icom.infer_compression(url, compression="infer") == expected

    @pytest.mark.parametrize(
        "path", ["data?draft.csv.gz", "data#draft.csv.gz", "//[pending]/data.csv.gz"]
    )
    def test_infer_compression_local_path_special_characters(self, path):
        assert icom.infer_compression(path, compression="infer") == "gzip"

    @pytest.mark.parametrize("scheme", ["s3", "s3a", "s3n"])
    @pytest.mark.parametrize(
        "name, expected",
        [
            ("data#v1.csv.gz", "gzip"),
            ("data?tag.csv.gz", "gzip"),
            ("data#v1.csv.gz?versionId=123", "gzip"),
            ("data.csv.gz#v1", None),
            ("data.csv.gz?ordinary", None),
        ],
    )
    def test_infer_compression_from_s3_url_key(self, scheme, name, expected):
        # GH#72546 s3fs split_path partitions on "?versionId="; literal "#" and
        # other "?" characters belong to the key
        url = f"{scheme}://bucket/{name}"
        assert icom.infer_compression(url, compression="infer") == expected

    @pytest.mark.parametrize("path_type", [str, CustomFSPath, Path])
    def test_get_handle_with_path(self, path_type):
        with tempfile.TemporaryDirectory(dir=Path.home()) as tmp:
            filename = path_type("~/" + Path(tmp).name + "/sometest")
            with icom.get_handle(filename, "w") as handles:
                assert Path(handles.handle.name).is_absolute()
                assert os.path.expanduser(filename) == handles.handle.name

    def test_get_handle_with_buffer(self):
        with StringIO() as input_buffer:
            with icom.get_handle(input_buffer, "r") as handles:
                assert handles.handle == input_buffer
            assert not input_buffer.closed
        assert input_buffer.closed

    # Test that BytesIOWrapper(get_handle) returns correct amount of bytes every time
    def test_bytesiowrapper_returns_correct_bytes(self):
        # Test latin1, ucs-2, and ucs-4 chars
        data = """a,b,c
1,2,3
©,®,®
Look,a snake,🐍"""
        with icom.get_handle(StringIO(data), "rb", is_text=False) as handles:
            result = b""
            chunksize = 5
            while True:
                chunk = handles.handle.read(chunksize)
                # Make sure each chunk is correct amount of bytes
                assert len(chunk) <= chunksize
                if len(chunk) < chunksize:
                    # Can be less amount of bytes, but only at EOF
                    # which happens when read returns empty
                    assert len(handles.handle.read()) == 0
                    result += chunk
                    break
                result += chunk
            assert result == data.encode("utf-8")

    # Test that pyarrow can handle a file opened with get_handle
    def test_get_handle_pyarrow_compat(sel, using_infer_string):
        pa_csv = pytest.importorskip("pyarrow.csv")

        # Test latin1, ucs-2, and ucs-4 chars
        data = """a,b,c
1,2,3
©,®,®
Look,a snake,🐍"""
        expected = pd.DataFrame(
            {"a": ["1", "©", "Look"], "b": ["2", "®", "a snake"], "c": ["3", "®", "🐍"]}
        )
        s = StringIO(data)
        with icom.get_handle(s, "rb", is_text=False) as handles:
            df = pa_csv.read_csv(handles.handle).to_pandas()
            if pa_version_under19p0:
                expected = expected.astype("object")
            elif not using_infer_string:
                expected = expected.astype(pd.StringDtype(na_value=np.nan))
            tm.assert_frame_equal(df, expected)
            assert not s.closed

    def test_iterator(self):
        with pd.read_csv(StringIO(self.data1), chunksize=1) as reader:
            result = pd.concat(reader, ignore_index=True)
        expected = pd.read_csv(StringIO(self.data1))
        tm.assert_frame_equal(result, expected)

        # GH12153
        with pd.read_csv(StringIO(self.data1), chunksize=1) as it:
            first = next(it)
            tm.assert_frame_equal(first, expected.iloc[[0]])
            tm.assert_frame_equal(pd.concat(it), expected.iloc[1:])

    @pytest.mark.parametrize(
        "reader, module, error_class, fn_ext",
        [
            (pd.read_csv, "os", FileNotFoundError, "csv"),
            (pd.read_fwf, "os", FileNotFoundError, "txt"),
            (pd.read_excel, "xlrd", FileNotFoundError, "xlsx"),
            (pd.read_feather, "pyarrow", OSError, "feather"),
            (pd.read_hdf, "tables", FileNotFoundError, "h5"),
            (pd.read_stata, "os", FileNotFoundError, "dta"),
            (pd.read_sas, "os", FileNotFoundError, "sas7bdat"),
            (pd.read_json, "os", FileNotFoundError, "json"),
            (pd.read_pickle, "os", FileNotFoundError, "pickle"),
        ],
    )
    def test_read_non_existent(self, reader, module, error_class, fn_ext):
        pytest.importorskip(module)

        path = os.path.join(HERE, "data", "does_not_exist." + fn_ext)
        enoent = rf"\[Errno {errno.ENOENT}\]"
        msg1 = rf"File (b')?.+does_not_exist\.{fn_ext}'? does not exist"
        msg2 = rf"{enoent} No such file or directory: '.+does_not_exist\.{fn_ext}'"
        msg3 = "Expected object or value"
        msg4 = "path_or_buf needs to be a string file path or file-like"
        msg5 = (
            rf"{enoent} File .+does_not_exist\.{fn_ext} does not exist: "
            rf"'.+does_not_exist\.{fn_ext}'"
        )
        msg6 = rf"{enoent} 没有那个文件或目录: '.+does_not_exist\.{fn_ext}'"
        msg7 = rf"{enoent} File o directory non esistente: '.+does_not_exist\.{fn_ext}'"
        msg8 = rf"Failed to open local file.+does_not_exist\.{fn_ext}"

        with pytest.raises(
            error_class,
            match=rf"({msg1}|{msg2}|{msg3}|{msg4}|{msg5}|{msg6}|{msg7}|{msg8})",
        ):
            reader(path)

    @pytest.mark.parametrize(
        "method, module, error_class, fn_ext",
        [
            (pd.DataFrame.to_csv, "os", OSError, "csv"),
            (pd.DataFrame.to_html, "os", OSError, "html"),
            (pd.DataFrame.to_excel, "xlrd", OSError, "xlsx"),
            (pd.DataFrame.to_feather, "pyarrow", OSError, "feather"),
            (pd.DataFrame.to_parquet, "pyarrow", OSError, "parquet"),
            (pd.DataFrame.to_stata, "os", OSError, "dta"),
            (pd.DataFrame.to_json, "os", OSError, "json"),
            (pd.DataFrame.to_pickle, "os", OSError, "pickle"),
        ],
    )
    # NOTE: Missing parent directory for pd.DataFrame.to_hdf is handled by PyTables
    def test_write_missing_parent_directory(self, method, module, error_class, fn_ext):
        pytest.importorskip(module)

        dummy_frame = pd.DataFrame({"a": [1, 2, 3], "b": [2, 3, 4], "c": [3, 4, 5]})

        path = os.path.join(HERE, "data", "missing_folder", "does_not_exist." + fn_ext)

        with pytest.raises(
            error_class,
            match=r"Cannot save file into a non-existent directory: .*missing_folder",
        ):
            method(dummy_frame, path)

    @pytest.mark.parametrize(
        "reader, module, error_class, fn_ext",
        [
            (pd.read_csv, "os", FileNotFoundError, "csv"),
            (pd.read_table, "os", FileNotFoundError, "csv"),
            (pd.read_fwf, "os", FileNotFoundError, "txt"),
            (pd.read_excel, "xlrd", FileNotFoundError, "xlsx"),
            (pd.read_feather, "pyarrow", OSError, "feather"),
            (pd.read_hdf, "tables", FileNotFoundError, "h5"),
            (pd.read_stata, "os", FileNotFoundError, "dta"),
            (pd.read_sas, "os", FileNotFoundError, "sas7bdat"),
            (pd.read_json, "os", FileNotFoundError, "json"),
            (pd.read_pickle, "os", FileNotFoundError, "pickle"),
        ],
    )
    def test_read_expands_user_home_dir(
        self, reader, module, error_class, fn_ext, monkeypatch
    ):
        pytest.importorskip(module)

        path = os.path.join("~", "does_not_exist." + fn_ext)
        monkeypatch.setattr(icom, "_expand_user", lambda x: os.path.join("foo", x))

        enoent = rf"\[Errno {errno.ENOENT}\]"
        msg1 = rf"File (b')?.+does_not_exist\.{fn_ext}'? does not exist"
        msg2 = rf"{enoent} No such file or directory: '.+does_not_exist\.{fn_ext}'"
        msg3 = "Unexpected character found when decoding 'false'"
        msg4 = "path_or_buf needs to be a string file path or file-like"
        msg5 = (
            rf"{enoent} File .+does_not_exist\.{fn_ext} does not exist: "
            rf"'.+does_not_exist\.{fn_ext}'"
        )
        msg6 = rf"{enoent} 没有那个文件或目录: '.+does_not_exist\.{fn_ext}'"
        msg7 = rf"{enoent} File o directory non esistente: '.+does_not_exist\.{fn_ext}'"
        msg8 = rf"Failed to open local file.+does_not_exist\.{fn_ext}"

        with pytest.raises(
            error_class,
            match=rf"({msg1}|{msg2}|{msg3}|{msg4}|{msg5}|{msg6}|{msg7}|{msg8})",
        ):
            reader(path)

    @pytest.mark.parametrize(
        "reader, module, path",
        [
            (pd.read_csv, "os", ("io", "data", "csv", "iris.csv")),
            (pd.read_table, "os", ("io", "data", "csv", "iris.csv")),
            (
                pd.read_fwf,
                "os",
                ("io", "data", "fixed_width", "fixed_width_format.txt"),
            ),
            (pd.read_excel, "xlrd", ("io", "data", "excel", "test1.xlsx")),
            (
                pd.read_feather,
                "pyarrow",
                ("io", "data", "feather", "simple_dataset.feather"),
            ),
            (
                pd.read_hdf,
                "tables",
                ("io", "data", "legacy_hdf", "pytables_native2.h5"),
            ),
            (pd.read_stata, "os", ("io", "data", "stata", "stata10_115.dta")),
            (pd.read_sas, "os", ("io", "sas", "data", "test1.sas7bdat")),
            (pd.read_json, "os", ("io", "json", "data", "tsframe_v012.json")),
            (
                pd.read_pickle,
                "os",
                ("io", "data", "pickle", "categorical.0.25.0.pickle"),
            ),
        ],
    )
    @pytest.mark.filterwarnings(
        "ignore:The default engine for reading:pandas.errors.Pandas4Warning"
    )
    @pytest.mark.filterwarnings(
        "ignore:The default value of 'encoding':pandas.errors.Pandas4Warning"
    )
    @pytest.mark.parametrize("path_cls", [CustomFSPath, CustomFSPathReadWrite])
    def test_read_fspath_all(self, reader, module, path, path_cls, datapath):
        # GH#71769 for CustomFSPathReadWrite
        pytest.importorskip(module)
        path = datapath(*path)

        mypath = path_cls(path)
        result = reader(mypath)
        expected = reader(path)

        if path.endswith(".pickle"):
            # categorical
            tm.assert_categorical_equal(result, expected)
        else:
            tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "writer_name, writer_kwargs, module",
        [
            ("to_csv", {}, "os"),
            ("to_excel", {"engine": "openpyxl"}, "openpyxl"),
            ("to_feather", {}, "pyarrow"),
            ("to_html", {}, "os"),
            ("to_json", {}, "os"),
            ("to_latex", {}, "os"),
            ("to_pickle", {}, "os"),
            ("to_stata", {"time_stamp": pd.to_datetime("2019-01-01 00:00")}, "os"),
        ],
    )
    @pytest.mark.parametrize("path_cls", [CustomFSPath, CustomFSPathReadWrite])
    def test_write_fspath_all(
        self, writer_name, writer_kwargs, module, path_cls, tmp_path
    ):
        # GH#71769 for CustomFSPathReadWrite
        if writer_name in ["to_latex"]:  # uses Styler implementation
            pytest.importorskip("jinja2")
        string = str(tmp_path / "string")
        fspath = str(tmp_path / "fspath")
        df = pd.DataFrame({"A": [1, 2]})

        pytest.importorskip(module)
        mypath = path_cls(fspath)
        writer = getattr(df, writer_name)

        writer(string, **writer_kwargs)
        writer(mypath, **writer_kwargs)
        with open(string, "rb") as f_str, open(fspath, "rb") as f_path:
            if writer_name == "to_excel":
                # binary representation of excel contains time creation
                # data that causes flaky CI failures
                result = pd.read_excel(f_str, **writer_kwargs)
                expected = pd.read_excel(f_path, **writer_kwargs)
                tm.assert_frame_equal(result, expected)
            else:
                result = f_str.read()
                expected = f_path.read()
                assert result == expected

    @pytest.mark.parametrize("path_cls", [CustomFSPath, CustomFSPathReadWrite])
    def test_write_fspath_hdf5(self, path_cls, tmp_path):
        # Same test as write_fspath_all, except HDF5 files aren't
        # necessarily byte-for-byte identical for a given dataframe, so we'll
        # have to read and compare equality
        pytest.importorskip("tables")

        df = pd.DataFrame({"A": [1, 2]})
        string = str(tmp_path / "string")
        fspath = str(tmp_path / "fspath")

        mypath = path_cls(fspath)
        df.to_hdf(mypath, key="bar")
        df.to_hdf(string, key="bar")

        result = pd.read_hdf(fspath, key="bar")
        expected = pd.read_hdf(string, key="bar")

        tm.assert_frame_equal(result, expected)


@pytest.fixture
def mmap_file(datapath):
    return datapath("io", "data", "csv", "test_mmap.csv")


class TestMMapWrapper:
    @pytest.mark.skipif(
        WASM, reason="mmap does not reject an invalid file descriptor on WASM"
    )
    def test_constructor_bad_file(self, mmap_file):
        non_file = StringIO("I am not a file")
        non_file.fileno = lambda: -1

        # the error raised is different on Windows
        if is_platform_windows():
            msg = "The parameter is incorrect"
            err = OSError
        else:
            msg = "[Errno 22]"
            err = mmap.error

        with pytest.raises(err, match=msg):
            icom._maybe_memory_map(non_file, True)

        with open(mmap_file, encoding="utf-8") as target:
            pass

        msg = "I/O operation on closed file"
        with pytest.raises(ValueError, match=msg):
            icom._maybe_memory_map(target, True)

    def test_next(self, mmap_file):
        with open(mmap_file, encoding="utf-8") as target:
            lines = target.readlines()

            with icom.get_handle(
                target, "r", is_text=True, memory_map=True
            ) as wrappers:
                wrapper = wrappers.handle
                assert isinstance(wrapper.buffer.buffer, mmap.mmap)

                for line in lines:
                    next_line = next(wrapper)
                    assert next_line.strip() == line.strip()

                with pytest.raises(StopIteration, match=r"^$"):
                    next(wrapper)

    def test_unknown_engine(self, temp_file):
        df = pd.DataFrame(
            1.1 * np.arange(120).reshape((30, 4)),
            columns=pd.Index(list("ABCD")),
            index=pd.Index([f"i-{i}" for i in range(30)]),
        )
        df.to_csv(temp_file)
        with pytest.raises(ValueError, match="Unknown engine"):
            pd.read_csv(temp_file, engine="pyt")

    def test_binary_mode(self, temp_file):
        """
        'encoding' shouldn't be passed to 'open' in binary mode.

        GH 35058
        """
        df = pd.DataFrame(
            1.1 * np.arange(120).reshape((30, 4)),
            columns=pd.Index(list("ABCD")),
            index=pd.Index([f"i-{i}" for i in range(30)]),
        )
        df.to_csv(temp_file, mode="w+b")
        tm.assert_frame_equal(df, pd.read_csv(temp_file, index_col=0))

    @pytest.mark.parametrize("encoding", ["utf-16", "utf-32"])
    @pytest.mark.parametrize("compression_", ["bz2", "xz"])
    def test_warning_missing_utf_bom(self, encoding, compression_, temp_file):
        """
        bz2 and xz do not write the byte order mark (BOM) for utf-16/32.

        https://stackoverflow.com/questions/55171439

        GH 35681
        """
        df = pd.DataFrame(
            1.1 * np.arange(120).reshape((30, 4)),
            columns=pd.Index(list("ABCD")),
            index=pd.Index([f"i-{i}" for i in range(30)]),
        )
        with tm.assert_produces_warning(UnicodeWarning, match="byte order mark"):
            df.to_csv(temp_file, compression=compression_, encoding=encoding)

        # reading should fail (otherwise we wouldn't need the warning)
        msg = "|".join(
            [
                r"UTF-\d+ stream does not start with BOM",
                r"'utf-\d+' codec can't decode byte",
            ]
        )
        with pytest.raises(UnicodeError, match=msg):
            pd.read_csv(temp_file, compression=compression_, encoding=encoding)


def test_is_fsspec_url():
    assert icom.is_fsspec_url("gcs://pandas/somethingelse.com")
    assert icom.is_fsspec_url("gs://pandas/somethingelse.com")
    # the following is the only remote URL that is handled without fsspec
    assert not icom.is_fsspec_url("http://pandas/somethingelse.com")
    assert not icom.is_fsspec_url("random:pandas/somethingelse.com")
    assert not icom.is_fsspec_url("/local/path")
    assert not icom.is_fsspec_url("relative/local/path")
    # fsspec URL in string should not be recognized
    assert not icom.is_fsspec_url("this is not fsspec://url")
    assert not icom.is_fsspec_url("{'url': 'gs://pandas/somethingelse.com'}")
    # accept everything that conforms to RFC 3986 schema
    assert icom.is_fsspec_url("RFC-3986+compliant.spec://something")


def test_is_fsspec_url_chained():
    # GH#48978 Support chained fsspec URLs
    # See https://filesystem-spec.readthedocs.io/en/latest/features.html#url-chaining.
    assert icom.is_fsspec_url("filecache::s3://pandas/test.csv")
    assert icom.is_fsspec_url("zip://test.csv::filecache::gcs://bucket/file.zip")
    assert icom.is_fsspec_url("filecache::zip://test.csv::gcs://bucket/file.zip")
    assert icom.is_fsspec_url("filecache::dask::s3://pandas/test.csv")
    assert not icom.is_fsspec_url("filecache:s3://pandas/test.csv")
    assert not icom.is_fsspec_url("filecache:::s3://pandas/test.csv")
    assert not icom.is_fsspec_url("filecache::://pandas/test.csv")


@pytest.mark.parametrize(
    "url, expected",
    [
        (
            "https://bücher.de/ü?q=%C3%A9é#ß",
            "https://bücher.de/%C3%BC?q=%C3%A9%C3%A9#%C3%9F",
        ),
        ("file:sub/ü.csv", "file:sub/ü.csv"),
        ("ftp://h/ü.csv", "ftp://h/ü.csv"),
    ],
)
def test_quote_non_ascii_url(url, expected):
    # GH#21499 only HTTP(S) URLs are rewritten, and never their host
    assert icom._quote_non_ascii_url(url) == expected


@pytest.mark.parametrize("host", ["", "localhost", "LOCALHOST"])
@pytest.mark.parametrize("exists", [False, True])
def test_to_csv_file_url(tmp_path, host, exists):
    # GH#55828 writing to a file:// URL raised for a new file and was silently
    # discarded for an existing one
    path = tmp_path / "a b.csv"
    if exists:
        path.write_text("old", encoding="utf-8")
    url = path.as_uri().replace("file://", f"file://{host}", 1)
    df = pd.DataFrame({"a": [1, 2]})

    df.to_csv(url)

    tm.assert_frame_equal(pd.read_csv(path, index_col=0), df)


@pytest.mark.skipif(is_platform_windows(), reason="'?' is not valid in a file name")
def test_to_csv_file_url_query(tmp_path):
    # GH#55828 write to the file that reading the URL opens; whether the query is
    # part of the file name depends on the Python version
    url = (tmp_path / "a.csv").as_uri() + "?v=1"
    df = pd.DataFrame({"a": [1, 2]})

    df.to_csv(url)

    tm.assert_frame_equal(pd.read_csv(url, index_col=0), df)


@pytest.mark.skipif(is_platform_windows(), reason="'?' is not valid in a file name")
@pytest.mark.parametrize(
    "raw_query",
    [
        False,
        pytest.param(
            True,
            marks=pytest.mark.skipif(
                PY314, reason="urllib discards file URL queries starting in Python 3.14"
            ),
        ),
    ],
)
def test_read_csv_file_url_compression_with_question_mark(tmp_path, raw_query):
    # GH#72546 urllib treated a raw question mark as part of the local filename
    # before Python 3.14. Percent-encoded filenames work across versions.
    path = tmp_path / "data?draft.csv.gz"
    url = (tmp_path / "data").as_uri() + "?draft.csv.gz" if raw_query else path.as_uri()
    df = pd.DataFrame({"a": [1, 2]})
    df.to_csv(path, index=False)

    tm.assert_frame_equal(pd.read_csv(url), df)


@pytest.mark.parametrize("url_prefix", ["file://127.0.0.1", "http://127.0.0.1:1"])
def test_to_csv_unwritable_url_raises(tmp_path, monkeypatch, url_prefix):
    # GH#55828 raise instead of reading the URL and discarding the write
    def fail_urlopen(*args, **kwargs):
        raise AssertionError("urlopen should not be called")

    monkeypatch.setattr(icom, "urlopen", fail_urlopen)
    path = tmp_path / "a.csv"
    path.write_text("old", encoding="utf-8")
    url = url_prefix + path.as_uri().removeprefix("file://")
    df = pd.DataFrame({"a": [1, 2]})

    with pytest.raises(ValueError, match="Cannot write to URL"):
        df.to_csv(url)
    assert path.read_text(encoding="utf-8") == "old"


def test_excel_writer_append_file_url(tmp_path):
    # GH#55828 ExcelWriter's mode="a" opens the file with "r+b"
    pytest.importorskip("openpyxl")
    path = tmp_path / "a.xlsx"
    df = pd.DataFrame({"a": [1, 2]})
    df.to_excel(path, sheet_name="s1")

    with pd.ExcelWriter(path.as_uri(), mode="a", engine="openpyxl") as writer:
        df.to_excel(writer, sheet_name="s2")

    assert pd.ExcelFile(path, engine="openpyxl").sheet_names == ["s1", "s2"]


@pytest.mark.parametrize("format", ["csv", "json"])
def test_codecs_encoding(format, temp_file):
    # GH39247
    expected = pd.DataFrame(
        1.1 * np.arange(120).reshape((30, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.Index([f"i-{i}" for i in range(30)]),
    )
    with open(temp_file, mode="w", encoding="utf-8") as handle:
        getattr(expected, f"to_{format}")(handle)
    with open(temp_file, encoding="utf-8") as handle:
        if format == "csv":
            df = pd.read_csv(handle, index_col=0)
        else:
            df = pd.read_json(handle)
    tm.assert_frame_equal(expected, df)


def test_codecs_get_writer_reader(temp_file):
    # GH39247
    expected = pd.DataFrame(
        1.1 * np.arange(120).reshape((30, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.Index([f"i-{i}" for i in range(30)]),
    )
    with open(temp_file, "wb") as handle:
        with codecs.getwriter("utf-8")(handle) as encoded:
            expected.to_csv(encoded)
    with open(temp_file, "rb") as handle:
        with codecs.getreader("utf-8")(handle) as encoded:
            df = pd.read_csv(encoded, index_col=0)
    tm.assert_frame_equal(expected, df)


@pytest.mark.parametrize(
    "io_class,mode,msg",
    [
        (BytesIO, "t", "a bytes-like object is required, not 'str'"),
        (StringIO, "b", "string argument expected, got 'bytes'"),
    ],
)
def test_explicit_encoding(io_class, mode, msg):
    # GH39247; this test makes sure that if a user provides mode="*t" or "*b",
    # it is used. In the case of this test it leads to an error as intentionally the
    # wrong mode is requested
    expected = pd.DataFrame(
        1.1 * np.arange(120).reshape((30, 4)),
        columns=pd.Index(list("ABCD")),
        index=pd.Index([f"i-{i}" for i in range(30)]),
    )
    with io_class() as buffer:
        with pytest.raises(TypeError, match=msg):
            expected.to_csv(buffer, mode=f"w{mode}")


@pytest.mark.parametrize("encoding_errors", ["strict", "replace"])
@pytest.mark.parametrize("format", ["csv", "json"])
def test_encoding_errors(encoding_errors, format, temp_file):
    # GH39450
    msg = "'utf-8' codec can't decode byte"
    bad_encoding = b"\xe4"

    if format == "csv":
        content = b"," + bad_encoding + b"\n" + bad_encoding * 2 + b"," + bad_encoding
        reader = partial(pd.read_csv, index_col=0)
    else:
        content = (
            b'{"'
            + bad_encoding * 2
            + b'": {"'
            + bad_encoding
            + b'":"'
            + bad_encoding
            + b'"}}'
        )
        reader = partial(pd.read_json, orient="index")
    file = temp_file
    file.write_bytes(content)

    if encoding_errors != "replace":
        with pytest.raises(UnicodeDecodeError, match=msg):
            reader(temp_file, encoding_errors=encoding_errors)
    else:
        df = reader(temp_file, encoding_errors=encoding_errors)
        decoded = bad_encoding.decode(errors=encoding_errors)
        expected = pd.DataFrame({decoded: [decoded]}, index=[decoded * 2])
        tm.assert_frame_equal(df, expected)


@pytest.mark.parametrize("encoding_errors", [0, None])
def test_encoding_errors_badtype(encoding_errors):
    # GH 59075
    content = StringIO("A,B\n1,2\n3,4\n")
    reader = partial(pd.read_csv, encoding_errors=encoding_errors)
    expected_error = "encoding_errors must be a string, got "
    expected_error += f"{type(encoding_errors).__name__}"
    with pytest.raises(ValueError, match=expected_error):
        reader(content)


def test_bad_encoding_errors(temp_file):
    # GH 39777
    with pytest.raises(LookupError, match="unknown error handler name"):
        icom.get_handle(temp_file, "w", errors="bad")


def test_errno_attribute():
    # GH 13872
    with pytest.raises(FileNotFoundError, match=rf"\[Errno {errno.ENOENT}\]") as err:
        pd.read_csv("doesnt_exist")
        assert err.errno == errno.ENOENT


@pytest.mark.parametrize("encoding", ["cp1252", "ISO-8859-1"])
def test_binary_buffer_without_mode_respects_encoding(encoding):
    # GH#52252 a binary buffer that is neither a Raw/BufferedIOBase subclass nor
    # has a "mode" attribute was treated as a text buffer, so "encoding" was
    # ignored and the bytes were decoded as utf-8
    data = "X,Y\nm,\N{DEGREE SIGN}\n1,2\n".encode(encoding)
    expected = pd.read_csv(BytesIO(data), encoding=encoding)

    with mmap.mmap(-1, len(data)) as buffer:
        buffer.write(data)
        buffer.seek(0)
        result = pd.read_csv(buffer, encoding=encoding)
    tm.assert_frame_equal(result, expected)

    # botocore's StreamingBody subclasses IOBase directly
    class StreamingBuffer(IOBase):
        def __init__(self, data) -> None:
            self.buffer = BytesIO(data)

        def readable(self) -> bool:
            return True

        def read(self, amt=None):
            return self.buffer.read(-1 if amt is None else amt)

    result = pd.read_csv(StreamingBuffer(data), encoding=encoding)
    tm.assert_frame_equal(result, expected)


class AutoClosingBuffer(IOBase):
    # mimics a urllib3 response (e.g. requests' Response.raw), which reports
    # closed once exhausted
    auto_close = True

    def __init__(self, data) -> None:
        self.buffer = BytesIO(data)

    def readable(self) -> bool:
        return True

    @property
    def closed(self) -> bool:
        return self.buffer.closed

    def read(self, amt=None):
        if self.buffer.closed:
            return b""
        data = self.buffer.read(-1 if amt is None else amt)
        if amt is None or not data:
            self.buffer.close()
        return data

    def flush(self) -> None:
        # urllib3 also skips flushing a closed response
        pass


@pytest.mark.parametrize(
    "reader, kwargs, data",
    [
        (pd.read_csv, {"encoding": "latin1"}, "a,b\n1,\N{DEGREE SIGN}\n"),
        (pd.read_csv, {"engine": "python"}, "a,b\n1,x\n"),
        (pd.read_json, {}, '{"a":{"0":1},"b":{"0":"x"}}'),
        (pd.read_xml, {"engine": "etree"}, "<data><row><a>1</a><b>x</b></row></data>"),
    ],
)
def test_read_auto_closing_buffer(reader, kwargs, data):
    # GH#71883 wrapping a buffer that closes itself at EOF in a TextIOWrapper
    # raised "I/O operation on closed file"
    encoding = kwargs.get("encoding", "utf-8")
    expected = reader(BytesIO(data.encode(encoding)), **kwargs)
    result = reader(AutoClosingBuffer(data.encode(encoding)), **kwargs)
    tm.assert_frame_equal(result, expected)


def test_fail_mmap():
    # GH#45630 raise a clear ValueError instead of the cryptic
    # UnsupportedOperation("fileno") from BytesIO
    msg = "memory_map=True is only supported when reading from a file path"
    with pytest.raises(ValueError, match=msg):
        with BytesIO() as buffer:
            icom.get_handle(buffer, "rb", memory_map=True)


def test_close_on_error():
    # GH 47136
    class TestError:
        def close(self):
            raise OSError("test")

    with pytest.raises(OSError, match="test"):
        with BytesIO() as buffer:
            with icom.get_handle(buffer, "rb") as handles:
                handles.created_handles.append(TestError())


@td.skip_if_no("fsspec")
@pytest.mark.parametrize("compression", [None, "infer"])
def test_read_csv_chained_url_no_error(datapath, compression):
    # GH 60100
    tar_file_path = datapath("io", "data", "tar", "test-csv.tar")
    chained_file_url = f"tar://test.csv::file://{tar_file_path}"

    result = pd.read_csv(chained_file_url, compression=compression, sep=";")
    expected = pd.DataFrame({"1": {0: 3}, "2": {0: 4}})

    tm.assert_frame_equal(expected, result)


@pytest.mark.parametrize(
    "reader",
    [
        pd.read_csv,
        pd.read_fwf,
        pd.read_excel,
        pd.read_feather,
        pd.read_hdf,
        pd.read_stata,
        pd.read_sas,
        pd.read_json,
        pd.read_pickle,
    ],
)
def test_pickle_reader(reader):
    # GH 22265
    with BytesIO() as buffer:
        pickle.dump(reader, buffer)


@td.skip_if_no("pyarrow")
def test_pyarrow_read_csv_datetime_dtype():
    # GH 59904
    data = '"date"\n"20/12/2025"\n""\n"31/12/2020"'
    result = pd.read_csv(
        StringIO(data), parse_dates=["date"], dayfirst=True, dtype_backend="pyarrow"
    )

    expect_data = pd.to_datetime(["20/12/2025", pd.NaT, "31/12/2020"], dayfirst=True)
    expect = pd.DataFrame({"date": expect_data})

    tm.assert_frame_equal(expect, result)


@pytest.mark.skipif(
    is_platform_windows(), reason="Windows reports a directory as a permission error"
)
@pytest.mark.parametrize(
    "reader, module, fn_ext",
    [
        (pd.read_csv, "os", "csv"),
        (pd.read_excel, "openpyxl", "xlsx"),
        (pd.read_fwf, "os", "txt"),
        (pd.read_html, "lxml", "html"),
        (pd.read_json, "os", "json"),
        (pd.read_pickle, "os", "pickle"),
        (pd.read_stata, "os", "dta"),
        (pd.read_xml, "lxml", "xml"),
    ],
)
def test_read_directory_not_reported_as_missing(reader, module, fn_ext, tmp_path):
    # GH#29125 readers must not report every I/O failure as a missing file
    pytest.importorskip(module)

    path = tmp_path / f"a_directory.{fn_ext}"
    path.mkdir()

    # the strerror text is locale-dependent, so only the path is matched
    with pytest.raises(IsADirectoryError, match=re.escape(str(path))):
        reader(path)


# not in test_sql.py, whose single_cpu mark keeps it out of the CI jobs
# that lack sqlalchemy
@td.skip_if_installed("sqlalchemy")
def test_con_unknown_dbapi2_class_does_not_error_without_sql_alchemy_installed():
    class MockSqliteConnection:
        def __init__(self, *args, **kwargs) -> None:
            self.conn = sqlite3.Connection(*args, **kwargs)

        def __getattr__(self, name):
            return getattr(self.conn, name)

        def close(self):
            self.conn.close()

    with contextlib.closing(MockSqliteConnection(":memory:")) as conn:
        with tm.assert_produces_warning(UserWarning, match="only supports SQLAlchemy"):
            sql.read_sql("SELECT 1", conn)


@pytest.mark.parametrize(
    "reader, old_name, module, path",
    [
        (pd.read_csv, "filepath_or_buffer", "os", ("io", "data", "csv", "iris.csv")),
        (pd.read_table, "filepath_or_buffer", "os", ("io", "data", "csv", "iris.csv")),
        (
            pd.read_fwf,
            "filepath_or_buffer",
            "os",
            ("io", "data", "fixed_width", "fixed_width_format.txt"),
        ),
        (pd.read_excel, "io", "openpyxl", ("io", "data", "excel", "test1.xlsx")),
        (pd.read_html, "io", "lxml", ("io", "data", "html", "spam.html")),
        (
            pd.read_json,
            "path_or_buf",
            "os",
            ("io", "json", "data", "tsframe_v012.json"),
        ),
        (pd.read_xml, "path_or_buffer", "lxml", ("io", "data", "xml", "books.xml")),
        (
            pd.read_hdf,
            "path_or_buf",
            "tables",
            ("io", "data", "legacy_hdf", "pytables_native2.h5"),
        ),
        (
            pd.read_feather,
            "path",
            "pyarrow",
            ("io", "data", "feather", "simple_dataset.feather"),
        ),
        (
            pd.read_parquet,
            "path",
            "pyarrow",
            ("io", "data", "parquet", "simple.parquet"),
        ),
        (
            pd.read_orc,
            "path",
            "pyarrow.orc",
            ("io", "data", "orc", "TestOrcFile.test1.orc"),
        ),
        (
            pd.read_spss,
            "path",
            "pyreadstat",
            ("io", "data", "spss", "labelled-num.sav"),
        ),
        (
            pd.read_pickle,
            "filepath_or_buffer",
            "os",
            ("io", "data", "pickle", "categorical.0.25.0.pickle"),
        ),
        (
            pd.read_sas,
            "filepath_or_buffer",
            "os",
            ("io", "sas", "data", "test1.sas7bdat"),
        ),
        (
            pd.read_stata,
            "filepath_or_buffer",
            "os",
            ("io", "data", "stata", "stata10_115.dta"),
        ),
    ],
)
def test_read_first_arg_old_keyword_deprecated(
    reader, old_name, module, path, datapath
):
    # GH#54616
    param = inspect.signature(reader).parameters["source"]
    assert param.kind is inspect.Parameter.POSITIONAL_ONLY

    pytest.importorskip(module)
    path = datapath(*path)
    # silence unrelated deprecations
    kwargs = {"read_excel": {"engine": "openpyxl"}, "read_sas": {"encoding": None}}
    kwargs = kwargs.get(reader.__name__, {})
    expected = reader(path, **kwargs)

    msg = f"Passing '{old_name}' as a keyword argument to {reader.__name__}"
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match=msg):
        result = reader(**{old_name: path}, **kwargs)

    if isinstance(expected, list):
        # read_html
        assert len(result) == len(expected)
        for res, exp in zip(result, expected, strict=True):
            tm.assert_frame_equal(res, exp)
    else:
        tm.assert_equal(result, expected)


def test_read_first_arg_passed_twice():
    # GH#54616
    with pytest.raises(
        TypeError, match="got multiple values for argument 'filepath_or_buffer'"
    ):
        pd.read_csv(StringIO("a"), filepath_or_buffer=StringIO("a"))


@pytest.mark.parametrize(
    "reader", [pd.read_fwf, pd.read_hdf, pd.read_orc, pd.read_parquet, pd.read_spss]
)
def test_read_first_arg_new_keyword_raises(reader):
    # GH#54616 readers taking **kwargs must not swallow source=
    msg = (
        rf"{reader.__name__}\(\) got some positional-only arguments passed as "
        "keyword arguments: 'source'"
    )
    with pytest.raises(TypeError, match=msg):
        reader("foo", source="foo")


def _make_writer_obj(kind):
    df = pd.DataFrame({"a": [1, 2], "b": ["x", "y"]})
    if kind == "Series":
        return df["a"]
    if kind == "Styler":
        pytest.importorskip("jinja2")
        return df.style
    return df


@pytest.mark.parametrize(
    "kind, method, old_name, module",
    [
        ("DataFrame", "to_csv", "path_or_buf", None),
        ("DataFrame", "to_json", "path_or_buf", None),
        ("DataFrame", "to_xml", "path_or_buffer", "lxml"),
        ("DataFrame", "to_html", "buf", None),
        ("DataFrame", "to_latex", "buf", "jinja2"),
        ("DataFrame", "to_string", "buf", None),
        ("DataFrame", "to_markdown", "buf", "tabulate"),
        ("Series", "to_csv", "path_or_buf", None),
        ("Series", "to_json", "path_or_buf", None),
        ("Series", "to_latex", "buf", "jinja2"),
        ("Series", "to_string", "buf", None),
        ("Series", "to_markdown", "buf", "tabulate"),
        ("Styler", "to_html", "buf", None),
        ("Styler", "to_latex", "buf", None),
        ("Styler", "to_string", "buf", None),
        ("Styler", "to_typst", "buf", None),
    ],
)
def test_to_text_first_arg_old_keyword_deprecated(
    kind, method, old_name, module, tmp_path
):
    # GH#54616
    if module is not None:
        pytest.importorskip(module)
    writer = getattr(_make_writer_obj(kind), method)
    param = inspect.signature(writer).parameters["destination"]
    assert param.kind is inspect.Parameter.POSITIONAL_ONLY

    expected_path = tmp_path / "expected"
    result_path = tmp_path / "result"
    writer(expected_path)
    msg = f"Passing '{old_name}' as a keyword argument to {kind}.{method}"
    with tm.assert_produces_warning(pd.errors.Pandas4Warning, match=msg):
        result = writer(**{old_name: result_path})
    assert result is None
    assert result_path.read_bytes() == expected_path.read_bytes()


@pytest.mark.parametrize(
    "kind, method, old_name, module, reader",
    [
        ("DataFrame", "to_parquet", "path", "pyarrow", pd.read_parquet),
        ("DataFrame", "to_feather", "path", "pyarrow", pd.read_feather),
        ("DataFrame", "to_orc", "path", "pyarrow.orc", pd.read_orc),
        ("DataFrame", "to_stata", "path", None, pd.read_stata),
        ("DataFrame", "to_pickle", "path", None, pd.read_pickle),
        (
            "DataFrame",
            "to_excel",
            "excel_writer",
            "openpyxl",
            partial(pd.read_excel, engine="openpyxl"),
        ),
        ("DataFrame", "to_hdf", "path_or_buf", "tables", pd.read_hdf),
        ("Series", "to_pickle", "path", None, pd.read_pickle),
        (
            "Series",
            "to_excel",
            "excel_writer",
            "openpyxl",
            partial(pd.read_excel, engine="openpyxl"),
        ),
        ("Series", "to_hdf", "path_or_buf", "tables", pd.read_hdf),
        (
            "Styler",
            "to_excel",
            "excel_writer",
            "openpyxl",
            partial(pd.read_excel, engine="openpyxl"),
        ),
    ],
)
def test_to_file_first_arg_old_keyword_deprecated(
    kind, method, old_name, module, reader, tmp_path
):
    # GH#54616
    if module is not None:
        pytest.importorskip(module)
    writer = getattr(_make_writer_obj(kind), method)
    param = inspect.signature(writer).parameters["destination"]
    assert param.kind is inspect.Parameter.POSITIONAL_ONLY

    suffix = {"to_excel": ".xlsx", "to_hdf": ".h5"}.get(method, "")
    kwargs = {"key": "data"} if method == "to_hdf" else {}
    expected_path = tmp_path / f"expected{suffix}"
    result_path = tmp_path / f"result{suffix}"
    writer(expected_path, **kwargs)
    msg = f"Passing '{old_name}' as a keyword argument to {kind}.{method}"
    # PyTables can emit PickleSecurityWarning while writing
    with tm.assert_produces_warning(
        pd.errors.Pandas4Warning,
        match=msg,
        raise_on_extra_warnings=method != "to_hdf",
    ):
        writer(**{old_name: result_path}, **kwargs)
    tm.assert_equal(reader(result_path), reader(expected_path))


def test_to_first_arg_passed_twice():
    # GH#54616
    df = pd.DataFrame({"a": [1]})
    msg = r"DataFrame.to_csv\(\) got multiple values for argument 'path_or_buf'"
    with pytest.raises(TypeError, match=msg):
        df.to_csv(StringIO(), path_or_buf=StringIO())


@pytest.mark.parametrize(
    "kind, method, module",
    [
        ("DataFrame", "to_csv", None),
        ("DataFrame", "to_parquet", "pyarrow"),
        ("DataFrame", "to_markdown", "tabulate"),
        ("Styler", "to_html", None),
    ],
)
def test_to_first_arg_new_keyword_raises(kind, method, module, tmp_path):
    # GH#54616 methods taking **kwargs must not swallow destination=
    if module is not None:
        pytest.importorskip(module)
    writer = getattr(_make_writer_obj(kind), method)
    path = tmp_path / "out"
    msg = (
        rf"{kind}.{method}\(\) got some positional-only arguments passed as "
        "keyword arguments: 'destination'"
    )
    with pytest.raises(TypeError, match=msg):
        writer(destination=path)
    assert not path.exists()
