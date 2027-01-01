from collections.abc import Iterator
import errno
from functools import partial
from io import (
    BytesIO,
    StringIO,
)
import os
from pathlib import Path
import re
import sys
import threading

import numpy as np
import pytest

from pandas.compat import (
    is_platform_windows,
)
from pandas.errors import Pandas4Warning
import pandas.util._test_decorators as td

import pandas as pd
import pandas._testing as tm

from pandas.io.common import file_path_to_url


@pytest.fixture(
    params=[
        "chinese_utf-16.html",
        "chinese_utf-32.html",
        "chinese_utf-8.html",
        "letz_latin1.html",
    ]
)
def html_encoding_file(request, datapath):
    """Parametrized fixture for HTML encoding test filenames."""
    return datapath("io", "data", "html_encoding", request.param)


def assert_framelist_equal(list1, list2, *args, **kwargs):
    assert len(list1) == len(list2), (
        "lists are not of equal size "
        f"len(list1) == {len(list1)}, "
        f"len(list2) == {len(list2)}"
    )
    msg = "not all list elements are DataFrames"
    both_frames = all(
        map(
            lambda x, y: isinstance(x, pd.DataFrame) and isinstance(y, pd.DataFrame),
            list1,
            list2,
        )
    )
    assert both_frames, msg
    for frame_i, frame_j in zip(list1, list2, strict=True):
        tm.assert_frame_equal(frame_i, frame_j, *args, **kwargs)
        assert not frame_i.empty, "frames are both empty"


class MockFile:
    def __init__(self, data) -> None:
        self.data = data
        self.at_end = False

    def read(self, size=None):
        data = "" if self.at_end else self.data
        self.at_end = True
        return data

    def seek(self, offset):
        self.at_end = False

    def seekable(self):
        return True

    def __next__(self): ...

    def __iter__(self) -> Iterator[str]:
        # `is_file_like` depends on the presence of
        # the __iter__ attribute.
        return self


def test_bs4_version_fails(monkeypatch, datapath):
    bs4 = pytest.importorskip("bs4")
    pytest.importorskip("html5lib")

    monkeypatch.setattr(bs4, "__version__", "4.2")
    with pytest.raises(ImportError, match="Pandas requires version"):
        pd.read_html(datapath("io", "data", "html", "spam.html"), engine="bs4")


def test_default_flavor_falls_back_to_bs4_without_lxml(monkeypatch):
    # GH#30281
    pytest.importorskip("bs4")
    pytest.importorskip("html5lib")
    monkeypatch.setitem(sys.modules, "lxml.etree", None)
    html = "<table><tr><td>1</td></tr></table>"

    result = pd.read_html(StringIO(html))
    expected = [pd.DataFrame([[1]])]
    assert_framelist_equal(result, expected)

    with pytest.raises(ImportError, match="lxml"):
        pd.read_html(StringIO(html), engine="lxml")

    monkeypatch.setitem(sys.modules, "html5lib", None)
    with pytest.raises(ImportError, match="lxml"):
        pd.read_html(StringIO(html))


def test_invalid_flavor():
    url = "google.com"
    flavor = "invalid flavor"
    msg = r"\{" + flavor + r"\} is not a valid set of engines"

    with pytest.raises(ValueError, match=msg):
        pd.read_html(StringIO(url), match="google", engine=flavor)


def test_flavor_deprecated():
    # GH#72566
    html = "<table><tr><td>1</td></tr></table>"
    msg = "The 'flavor' keyword in read_html is deprecated"
    with tm.assert_produces_warning(Pandas4Warning, match=msg):
        with pytest.raises(ValueError, match="not a valid set of engines"):
            pd.read_html(StringIO(html), flavor="bad")

    with pytest.raises(TypeError, match="Cannot specify both"):
        pd.read_html(StringIO(html), engine="lxml", flavor="lxml")


@td.skip_if_no("lxml")
def test_flavor_deprecated_result_matches_engine():
    # GH#72566
    html = "<table><tr><td>1</td></tr></table>"
    with tm.assert_produces_warning(Pandas4Warning, match="'flavor'"):
        result = pd.read_html(StringIO(html), flavor=["lxml"])
    expected = pd.read_html(StringIO(html), engine=["lxml"])
    assert_framelist_equal(result, expected)

    # explicit None is still the deprecated keyword
    with tm.assert_produces_warning(Pandas4Warning, match="'flavor'"):
        result = pd.read_html(StringIO(html), flavor=None)
    assert_framelist_equal(result, expected)


def test_same_ordering(datapath):
    pytest.importorskip("bs4")
    pytest.importorskip("lxml")
    pytest.importorskip("html5lib")

    filename = datapath("io", "data", "html", "valid_markup.html")
    dfs_lxml = pd.read_html(filename, index_col=0, engine=["lxml"])
    dfs_bs4 = pd.read_html(filename, index_col=0, engine=["bs4"])
    assert_framelist_equal(dfs_lxml, dfs_bs4)


@pytest.fixture(
    params=[
        pytest.param("bs4", marks=[td.skip_if_no("bs4"), td.skip_if_no("html5lib")]),
        pytest.param("lxml", marks=td.skip_if_no("lxml")),
    ],
)
def flavor_read_html(request):
    return partial(pd.read_html, engine=request.param)


def test_duplicate_tables_are_returned(flavor_read_html):
    # GH#49934 identical tables are distinct tables and should all be returned
    html = (
        "<html><body>"
        "<table><tr><td>a</td></tr></table>"
        "<table><tr><td>a</td></tr></table>"
        "</body></html>"
    )
    result = flavor_read_html(StringIO(html))
    assert len(result) == 2
    tm.assert_frame_equal(result[0], result[1])


class TestReadHtml:
    def test_literal_html_deprecation(self, flavor_read_html):
        # GH 53785
        with pytest.raises(OSError, match=r"\[Errno \d+\]") as excinfo:
            flavor_read_html(
                """<table>
                <thead>
                    <tr>
                        <th>A</th>
                        <th>B</th>
                    </tr>
                </thead>
                <tbody>
                    <tr>
                        <td>1</td>
                        <td>2</td>
                    </tr>
                </tbody>
                <tbody>
                    <tr>
                        <td>3</td>
                        <td>4</td>
                    </tr>
                </tbody>
            </table>"""
            )

        # Windows rejects the literal as a filename with EINVAL rather than ENOENT.
        # Compare the errno symbolically; WASM numbers them differently.
        assert excinfo.value.errno in (errno.ENOENT, errno.EINVAL)

    @pytest.mark.skipif(
        is_platform_windows(),
        reason="Windows reports a directory as a permission error",
    )
    def test_directory_not_reported_as_missing(self, flavor_read_html, tmp_path):
        # GH#29125 both flavors must surface the real error, not a missing file
        path = tmp_path / "a_directory.html"
        path.mkdir()

        # the strerror text is locale-dependent, so only the path is matched
        with pytest.raises(IsADirectoryError, match=re.escape(str(path))):
            flavor_read_html(path)

    @pytest.fixture
    def spam_data(self, datapath):
        return datapath("io", "data", "html", "spam.html")

    @pytest.fixture
    def banklist_data(self, datapath):
        return datapath("io", "data", "html", "banklist.html")

    def test_to_html_compat(self, flavor_read_html):
        df = (
            pd.DataFrame(
                np.random.default_rng(2).random((4, 3)),
                columns=pd.Index(list("abc")),
            )
            .map("{:.3f}".format)
            .astype(float)
        )
        out = df.to_html()
        res = flavor_read_html(
            StringIO(out), attrs={"class": "dataframe"}, index_col=0
        )[0]
        tm.assert_frame_equal(res, df)

    def test_dtype_backend(self, string_storage, dtype_backend, flavor_read_html):
        # GH#50286
        df = pd.DataFrame(
            {
                "a": pd.Series([1, pd.NA, 3], dtype="Int64"),
                "b": pd.Series([1, 2, 3], dtype="Int64"),
                "c": pd.Series([1.5, pd.NA, 2.5], dtype="Float64"),
                "d": pd.Series([1.5, 2.0, 2.5], dtype="Float64"),
                "e": [True, False, None],
                "f": [True, False, True],
                "g": ["a", "b", "c"],
                "h": ["a", "b", None],
            }
        )

        out = df.to_html(index=False)
        with pd.option_context("mode.string_storage", string_storage):
            result = flavor_read_html(StringIO(out), dtype_backend=dtype_backend)[0]

        if dtype_backend == "pyarrow":
            pa = pytest.importorskip("pyarrow")
            string_dtype = pd.ArrowDtype(pa.string())
        else:
            string_dtype = pd.StringDtype(string_storage)

        expected = pd.DataFrame(
            {
                "a": pd.Series([1, pd.NA, 3], dtype="Int64"),
                "b": pd.Series([1, 2, 3], dtype="Int64"),
                "c": pd.Series([1.5, pd.NA, 2.5], dtype="Float64"),
                "d": pd.Series([1.5, 2.0, 2.5], dtype="Float64"),
                "e": pd.Series([True, False, pd.NA], dtype="boolean"),
                "f": pd.Series([True, False, True], dtype="boolean"),
                "g": pd.Series(["a", "b", "c"], dtype=string_dtype),
                "h": pd.Series(["a", "b", None], dtype=string_dtype),
            }
        )

        if dtype_backend == "pyarrow":
            import pyarrow as pa

            from pandas.arrays import ArrowExtensionArray

            expected = pd.DataFrame(
                {
                    col: ArrowExtensionArray(pa.array(expected[col], from_pandas=True))
                    for col in expected.columns
                }
            )

        # the storage of the str columns' Index is also affected by the
        # string_storage setting -> ignore that for checking the result
        tm.assert_frame_equal(result, expected, check_column_type=False)

    @pytest.mark.network
    @pytest.mark.single_cpu
    def test_banklist_url(self, httpserver, banklist_data, flavor_read_html):
        with open(banklist_data, encoding="utf-8") as f:
            httpserver.serve_content(content=f.read())
            df1 = flavor_read_html(
                # lxml cannot find attrs leave out for now
                httpserver.url,
                match="First Federal Bank of Florida",  # attrs={"class": "dataTable"}
            )
            # lxml cannot find attrs leave out for now
            df2 = flavor_read_html(
                httpserver.url,
                match="Metcalf Bank",
            )  # attrs={"class": "dataTable"})

        assert_framelist_equal(df1, df2)

    @pytest.mark.network
    @pytest.mark.single_cpu
    def test_spam_url(self, httpserver, spam_data, flavor_read_html):
        with open(spam_data, encoding="utf-8") as f:
            httpserver.serve_content(content=f.read())
            df1 = flavor_read_html(httpserver.url, match=".*Water.*")
            df2 = flavor_read_html(httpserver.url, match="Unit")

        assert_framelist_equal(df1, df2)

    @pytest.mark.slow
    def test_banklist(self, banklist_data, flavor_read_html):
        df1 = flavor_read_html(
            banklist_data, match=".*Florida.*", attrs={"id": "table"}
        )
        df2 = flavor_read_html(
            banklist_data, match="Metcalf Bank", attrs={"id": "table"}
        )

        assert_framelist_equal(df1, df2)

    def test_spam(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*")
        df2 = flavor_read_html(spam_data, match="Unit")
        assert_framelist_equal(df1, df2)

        assert df1[0].iloc[0, 0] == "Proximates"
        assert df1[0].columns[0] == "Nutrient"

    def test_spam_no_match(self, spam_data, flavor_read_html):
        dfs = flavor_read_html(spam_data)
        for df in dfs:
            assert isinstance(df, pd.DataFrame)

    def test_banklist_no_match(self, banklist_data, flavor_read_html):
        dfs = flavor_read_html(banklist_data, attrs={"id": "table"})
        for df in dfs:
            assert isinstance(df, pd.DataFrame)

    def test_spam_header(self, spam_data, flavor_read_html):
        df = flavor_read_html(spam_data, match=".*Water.*", header=2)[0]
        assert df.columns[0] == "Proximates"
        assert not df.empty

    def test_skiprows_int(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", skiprows=1)
        df2 = flavor_read_html(spam_data, match="Unit", skiprows=1)

        assert_framelist_equal(df1, df2)

    def test_skiprows_range(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", skiprows=range(2))
        df2 = flavor_read_html(spam_data, match="Unit", skiprows=range(2))

        assert_framelist_equal(df1, df2)

    def test_skiprows_list(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", skiprows=[1, 2])
        df2 = flavor_read_html(spam_data, match="Unit", skiprows=[2, 1])

        assert_framelist_equal(df1, df2)

    def test_skiprows_set(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", skiprows={1, 2})
        df2 = flavor_read_html(spam_data, match="Unit", skiprows={2, 1})

        assert_framelist_equal(df1, df2)

    def test_skiprows_slice(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", skiprows=1)
        df2 = flavor_read_html(spam_data, match="Unit", skiprows=1)

        assert_framelist_equal(df1, df2)

    def test_skiprows_slice_short(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", skiprows=slice(2))
        df2 = flavor_read_html(spam_data, match="Unit", skiprows=slice(2))

        assert_framelist_equal(df1, df2)

    def test_skiprows_slice_long(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", skiprows=slice(2, 5))
        df2 = flavor_read_html(spam_data, match="Unit", skiprows=slice(4, 1, -1))

        assert_framelist_equal(df1, df2)

    def test_skiprows_ndarray(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", skiprows=np.arange(2))
        df2 = flavor_read_html(spam_data, match="Unit", skiprows=np.arange(2))

        assert_framelist_equal(df1, df2)

    def test_skiprows_invalid(self, spam_data, flavor_read_html):
        with pytest.raises(TypeError, match=("is not a valid type for skipping rows")):
            flavor_read_html(spam_data, match=".*Water.*", skiprows="asdf")

    def test_index(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", index_col=0)
        df2 = flavor_read_html(spam_data, match="Unit", index_col=0)
        assert_framelist_equal(df1, df2)

    def test_header_and_index_no_types(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", header=1, index_col=0)
        df2 = flavor_read_html(spam_data, match="Unit", header=1, index_col=0)
        assert_framelist_equal(df1, df2)

    def test_header_and_index_with_types(self, spam_data, flavor_read_html):
        df1 = flavor_read_html(spam_data, match=".*Water.*", header=1, index_col=0)
        df2 = flavor_read_html(spam_data, match="Unit", header=1, index_col=0)
        assert_framelist_equal(df1, df2)

    def test_infer_types(self, spam_data, flavor_read_html):
        # 10892 infer_types removed
        df1 = flavor_read_html(spam_data, match=".*Water.*", index_col=0)
        df2 = flavor_read_html(spam_data, match="Unit", index_col=0)
        assert_framelist_equal(df1, df2)

    def test_string_io(self, spam_data, flavor_read_html):
        with open(spam_data, encoding="UTF-8") as f:
            data1 = StringIO(f.read())

        with open(spam_data, encoding="UTF-8") as f:
            data2 = StringIO(f.read())

        df1 = flavor_read_html(data1, match=".*Water.*")
        df2 = flavor_read_html(data2, match="Unit")
        assert_framelist_equal(df1, df2)

    def test_string(self, spam_data, flavor_read_html):
        with open(spam_data, encoding="UTF-8") as f:
            data = f.read()

        df1 = flavor_read_html(StringIO(data), match=".*Water.*")
        df2 = flavor_read_html(StringIO(data), match="Unit")

        assert_framelist_equal(df1, df2)

    def test_file_like(self, spam_data, flavor_read_html):
        with open(spam_data, encoding="UTF-8") as f:
            df1 = flavor_read_html(f, match=".*Water.*")

        with open(spam_data, encoding="UTF-8") as f:
            df2 = flavor_read_html(f, match="Unit")

        assert_framelist_equal(df1, df2)

    def test_bad_url_protocol(self, flavor_read_html):
        # GH#46765 schemes urllib cannot open go to fsspec
        pytest.importorskip("fsspec")
        with pytest.raises(ValueError, match="Protocol not known: telnet"):
            flavor_read_html("telnet://github.com", match=".*Water.*")

    @pytest.mark.slow
    @pytest.mark.network
    @pytest.mark.single_cpu
    def test_invalid_url(self, httpserver, flavor_read_html):
        httpserver.serve_content("Name or service not known", code=404)
        with tm.raises_http_error(match="HTTP Error 404: NOT FOUND"):
            flavor_read_html(httpserver.url, match=".*Water.*")

    @pytest.mark.slow
    def test_file_url(self, banklist_data, flavor_read_html):
        url = banklist_data
        dfs = flavor_read_html(
            file_path_to_url(os.path.abspath(url)), match="First", attrs={"id": "table"}
        )
        assert isinstance(dfs, list)
        for df in dfs:
            assert isinstance(df, pd.DataFrame)

    @pytest.mark.slow
    def test_invalid_table_attrs(self, banklist_data, flavor_read_html):
        url = banklist_data
        with pytest.raises(ValueError, match="No tables found"):
            flavor_read_html(
                url, match="First Federal Bank of Florida", attrs={"id": "tasdfable"}
            )

    @pytest.mark.slow
    def test_multiindex_header(self, banklist_data, flavor_read_html):
        df = flavor_read_html(
            banklist_data, match="Metcalf", attrs={"id": "table"}, header=[0, 1]
        )[0]
        assert isinstance(df.columns, pd.MultiIndex)

    @pytest.mark.slow
    def test_multiindex_index(self, banklist_data, flavor_read_html):
        df = flavor_read_html(
            banklist_data, match="Metcalf", attrs={"id": "table"}, index_col=[0, 1]
        )[0]
        assert isinstance(df.index, pd.MultiIndex)

    @pytest.mark.slow
    def test_multiindex_header_index(self, banklist_data, flavor_read_html):
        df = flavor_read_html(
            banklist_data,
            match="Metcalf",
            attrs={"id": "table"},
            header=[0, 1],
            index_col=[0, 1],
        )[0]
        assert isinstance(df.columns, pd.MultiIndex)
        assert isinstance(df.index, pd.MultiIndex)

    @pytest.mark.slow
    def test_multiindex_header_skiprows_tuples(self, banklist_data, flavor_read_html):
        df = flavor_read_html(
            banklist_data,
            match="Metcalf",
            attrs={"id": "table"},
            header=[0, 1],
            skiprows=1,
        )[0]
        assert isinstance(df.columns, pd.MultiIndex)

    @pytest.mark.slow
    def test_multiindex_header_skiprows(self, banklist_data, flavor_read_html):
        df = flavor_read_html(
            banklist_data,
            match="Metcalf",
            attrs={"id": "table"},
            header=[0, 1],
            skiprows=1,
        )[0]
        assert isinstance(df.columns, pd.MultiIndex)

    @pytest.mark.slow
    def test_multiindex_header_index_skiprows(self, banklist_data, flavor_read_html):
        df = flavor_read_html(
            banklist_data,
            match="Metcalf",
            attrs={"id": "table"},
            header=[0, 1],
            index_col=[0, 1],
            skiprows=1,
        )[0]
        assert isinstance(df.index, pd.MultiIndex)
        assert isinstance(df.columns, pd.MultiIndex)

    def test_multiindex_header_not_increasing(self, flavor_read_html):
        # GH#47011
        data = """<table>
            <thead>
                <tr><th>a</th><th>b</th></tr>
                <tr><th>c</th><th>d</th></tr>
            </thead>
            <tbody>
                <tr><td>1</td><td>2</td></tr>
                <tr><td>3</td><td>4</td></tr>
            </tbody>
        </table>"""
        result = flavor_read_html(StringIO(data), header=[1, 0])[0]
        expected = pd.DataFrame(
            [[1, 2], [3, 4]],
            columns=pd.MultiIndex.from_arrays([["c", "d"], ["a", "b"]]),
        )
        tm.assert_frame_equal(result, expected)

    @pytest.mark.slow
    def test_regex_idempotency(self, banklist_data, flavor_read_html):
        url = banklist_data
        dfs = flavor_read_html(
            file_path_to_url(os.path.abspath(url)),
            match=re.compile(re.compile("Florida")),
            attrs={"id": "table"},
        )
        assert isinstance(dfs, list)
        for df in dfs:
            assert isinstance(df, pd.DataFrame)

    def test_negative_skiprows(self, spam_data, flavor_read_html):
        msg = r"\(you passed a negative value\)"
        with pytest.raises(ValueError, match=msg):
            flavor_read_html(spam_data, match="Water", skiprows=-1)

    @pytest.fixture
    def python_docs(self):
        return """
          <table class="contentstable" align="center"><tr>
            <td width="50%">
            <p class="biglink"><a class="biglink" href="whatsnew/2.7.html">What's new in Python 2.7?</a><br/>
                <span class="linkdescr">or <a href="whatsnew/index.html">all "What's new" documents</a> since 2.0</span></p>
            <p class="biglink"><a class="biglink" href="tutorial/index.html">Tutorial</a><br/>
                <span class="linkdescr">start here</span></p>
            <p class="biglink"><a class="biglink" href="library/index.html">Library Reference</a><br/>
                <span class="linkdescr">keep this under your pillow</span></p>
            <p class="biglink"><a class="biglink" href="reference/index.html">Language Reference</a><br/>
                <span class="linkdescr">describes syntax and language elements</span></p>
            <p class="biglink"><a class="biglink" href="using/index.html">Python Setup and Usage</a><br/>
                <span class="linkdescr">how to use Python on different platforms</span></p>
            <p class="biglink"><a class="biglink" href="howto/index.html">Python HOWTOs</a><br/>
                <span class="linkdescr">in-depth documents on specific topics</span></p>
            </td><td width="50%">
            <p class="biglink"><a class="biglink" href="installing/index.html">Installing Python Modules</a><br/>
                <span class="linkdescr">installing from the Python Package Index &amp; other sources</span></p>
            <p class="biglink"><a class="biglink" href="distributing/index.html">Distributing Python Modules</a><br/>
                <span class="linkdescr">publishing modules for installation by others</span></p>
            <p class="biglink"><a class="biglink" href="extending/index.html">Extending and Embedding</a><br/>
                <span class="linkdescr">tutorial for C/C++ programmers</span></p>
            <p class="biglink"><a class="biglink" href="c-api/index.html">Python/C API</a><br/>
                <span class="linkdescr">reference for C/C++ programmers</span></p>
            <p class="biglink"><a class="biglink" href="faq/index.html">FAQs</a><br/>
                <span class="linkdescr">frequently asked questions (with answers!)</span></p>
            </td></tr>
        </table>

        <p><strong>Indices and tables:</strong></p>
        <table class="contentstable" align="center"><tr>
            <td width="50%">
            <p class="biglink"><a class="biglink" href="py-modindex.html">Python Global Module Index</a><br/>
                <span class="linkdescr">quick access to all modules</span></p>
            <p class="biglink"><a class="biglink" href="genindex.html">General Index</a><br/>
                <span class="linkdescr">all functions, classes, terms</span></p>
            <p class="biglink"><a class="biglink" href="glossary.html">Glossary</a><br/>
                <span class="linkdescr">the most important terms explained</span></p>
            </td><td width="50%">
            <p class="biglink"><a class="biglink" href="search.html">Search page</a><br/>
                <span class="linkdescr">search this documentation</span></p>
            <p class="biglink"><a class="biglink" href="contents.html">Complete Table of Contents</a><br/>
                <span class="linkdescr">lists all sections and subsections</span></p>
            </td></tr>
        </table>
        """  # noqa: E501

    @pytest.mark.network
    @pytest.mark.single_cpu
    def test_multiple_matches(self, python_docs, httpserver, flavor_read_html):
        httpserver.serve_content(content=python_docs)
        dfs = flavor_read_html(httpserver.url, match="Python")
        assert len(dfs) > 1

    @pytest.mark.network
    @pytest.mark.single_cpu
    def test_python_docs_table(self, python_docs, httpserver, flavor_read_html):
        httpserver.serve_content(content=python_docs)
        dfs = flavor_read_html(httpserver.url, match="Python")
        zz = [df.iloc[0, 0][0:4] for df in dfs]
        assert sorted(zz) == ["Pyth", "What"]

    def test_empty_tables(self, flavor_read_html):
        """
        Make sure that read_html ignores empty tables.
        """
        html = """
            <table>
                <thead>
                    <tr>
                        <th>A</th>
                        <th>B</th>
                    </tr>
                </thead>
                <tbody>
                    <tr>
                        <td>1</td>
                        <td>2</td>
                    </tr>
                </tbody>
            </table>
            <table>
                <tbody>
                </tbody>
            </table>
        """
        result = flavor_read_html(StringIO(html))
        assert len(result) == 1

    def test_multiple_tbody(self, flavor_read_html):
        # GH-20690
        # Read all tbody tags within a single table.
        result = flavor_read_html(
            StringIO(
                """<table>
            <thead>
                <tr>
                    <th>A</th>
                    <th>B</th>
                </tr>
            </thead>
            <tbody>
                <tr>
                    <td>1</td>
                    <td>2</td>
                </tr>
            </tbody>
            <tbody>
                <tr>
                    <td>3</td>
                    <td>4</td>
                </tr>
            </tbody>
        </table>"""
            )
        )[0]

        expected = pd.DataFrame(data=[[1, 2], [3, 4]], columns=["A", "B"])

        tm.assert_frame_equal(result, expected)

    def test_nested_table(self, flavor_read_html):
        # GH-64524
        tables = flavor_read_html(
            StringIO("""
                <table>
                    <thead>
                        <tr>
                            <th></th>
                        </tr>
                    </thead>
                    <tbody>
                        <tr>
                            <td>
                                <table id="descendant">
                                    <thead>
                                        <tr>
                                            <th>A</th>
                                            <th>B</th>
                                        </tr>
                                    </thead>
                                    <tbody>
                                        <tr>
                                            <td>1</td>
                                            <td>2</td>
                                        </tr>
                                    </tbody>
                                </table>
                            </td>
                        </tr>
                    </tbody>
                </table>
            """),
            attrs={"id": "descendant"},
        )
        assert len(tables) == 1
        result = tables[0]

        expected = pd.DataFrame(data=[[1, 2]], columns=["A", "B"])

        tm.assert_frame_equal(result, expected)

    def test_nested_table_rows_not_in_outer_table(self, flavor_read_html):
        # GH#58461
        nested = (
            "<table><thead><tr><th>x</th></tr></thead>"
            "<tbody><tr><td>y</td></tr></tbody>"
            "<tfoot><tr><td>z</td></tr></tfoot></table>"
        )
        result = flavor_read_html(
            StringIO(f"""
                <table>
                    <thead><tr><th>A</th><th>B</th></tr></thead>
                    <tbody>
                        <tr><td rowspan="2">1</td><td>{nested}</td></tr>
                        <tr><td>2</td></tr>
                    </tbody>
                    <tfoot><tr><td>3</td><td>4</td></tr></tfoot>
                </table>
            """)
        )[0]

        expected = pd.DataFrame({"A": [1, 1, 3], "B": ["xyz", "2", "4"]})

        tm.assert_frame_equal(result, expected)

    def test_rows_inside_form(self, flavor_read_html):
        # GH#58461 lxml keeps the form between the table and its rows
        result = flavor_read_html(
            StringIO("""
                <table><form>
                    <thead><tr><th>A</th></tr></thead>
                    <tbody><tr><td>1</td></tr></tbody>
                    <tfoot><tr><td>2</td></tr></tfoot>
                </form></table>
            """)
        )[0]

        expected = pd.DataFrame({"A": [1, 2]})

        tm.assert_frame_equal(result, expected)

    def test_header_and_one_column(self, flavor_read_html):
        """
        Don't fail with bs4 when there is a header and only one column
        as described in issue #9178
        """
        result = flavor_read_html(
            StringIO(
                """<table>
                <thead>
                    <tr>
                        <th>Header</th>
                    </tr>
                </thead>
                <tbody>
                    <tr>
                        <td>first</td>
                    </tr>
                </tbody>
            </table>"""
            )
        )[0]

        expected = pd.DataFrame(data={"Header": "first"}, index=[0])

        tm.assert_frame_equal(result, expected)

    def test_thead_without_tr(self, flavor_read_html):
        """
        Ensure parser adds <tr> within <thead> on malformed HTML.
        """
        result = flavor_read_html(
            StringIO(
                """<table>
            <thead>
                <tr>
                    <th>Country</th>
                    <th>Municipality</th>
                    <th>Year</th>
                </tr>
            </thead>
            <tbody>
                <tr>
                    <td>Ukraine</td>
                    <th>Odessa</th>
                    <td>1944</td>
                </tr>
            </tbody>
        </table>"""
            )
        )[0]

        expected = pd.DataFrame(
            data=[["Ukraine", "Odessa", 1944]],
            columns=["Country", "Municipality", "Year"],
        )

        tm.assert_frame_equal(result, expected)

    def test_tfoot_read(self, flavor_read_html):
        """
        Make sure that read_html reads tfoot, containing td or th.
        Ignores empty tfoot
        """
        data_template = """<table>
            <thead>
                <tr>
                    <th>A</th>
                    <th>B</th>
                </tr>
            </thead>
            <tbody>
                <tr>
                    <td>bodyA</td>
                    <td>bodyB</td>
                </tr>
            </tbody>
            <tfoot>
                {footer}
            </tfoot>
        </table>"""

        expected1 = pd.DataFrame(data=[["bodyA", "bodyB"]], columns=["A", "B"])

        expected2 = pd.DataFrame(
            data=[["bodyA", "bodyB"], ["footA", "footB"]], columns=["A", "B"]
        )

        data1 = data_template.format(footer="")
        data2 = data_template.format(footer="<tr><td>footA</td><th>footB</th></tr>")

        result1 = flavor_read_html(StringIO(data1))[0]
        result2 = flavor_read_html(StringIO(data2))[0]

        tm.assert_frame_equal(result1, expected1)
        tm.assert_frame_equal(result2, expected2)

    def test_parse_header_of_non_string_column(self, flavor_read_html):
        # GH5048: if header is specified explicitly, an int column should be
        # parsed as int while its header is parsed as str
        result = flavor_read_html(
            StringIO(
                """
            <table>
                <tr>
                    <td>S</td>
                    <td>I</td>
                </tr>
                <tr>
                    <td>text</td>
                    <td>1944</td>
                </tr>
            </table>
        """
            ),
            header=0,
        )[0]

        expected = pd.DataFrame([["text", 1944]], columns=("S", "I"))

        tm.assert_frame_equal(result, expected)

    @pytest.mark.slow
    def test_banklist_header(self, banklist_data, datapath, flavor_read_html):
        from pandas.io.html import _remove_whitespace

        def try_remove_ws(x):
            try:
                return _remove_whitespace(x)
            except AttributeError:
                return x

        df = flavor_read_html(banklist_data, match="Metcalf", attrs={"id": "table"})[0]
        ground_truth = pd.read_csv(
            datapath("io", "data", "csv", "banklist.csv"),
            converters={"Updated Date": pd.Timestamp, "Closing Date": pd.Timestamp},
        )
        # html is a truncated version of banklist since bs4 is slow to parse it
        assert df.shape == (len(df), ground_truth.shape[1])
        old = [
            "First Vietnamese American Bank In Vietnamese",
            "Westernbank Puerto Rico En Espanol",
            "R-G Premier Bank of Puerto Rico En Espanol",
            "Eurobank En Espanol",
            "Sanderson State Bank En Espanol",
            "Washington Mutual Bank (Including its subsidiary Washington "
            "Mutual Bank FSB)",
            "Silver State Bank En Espanol",
            "AmTrade International Bank En Espanol",
            "Hamilton Bank, NA En Espanol",
            "The Citizens Savings Bank Pioneer Community Bank, Inc.",
        ]
        new = [
            "First Vietnamese American Bank",
            "Westernbank Puerto Rico",
            "R-G Premier Bank of Puerto Rico",
            "Eurobank",
            "Sanderson State Bank",
            "Washington Mutual Bank",
            "Silver State Bank",
            "AmTrade International Bank",
            "Hamilton Bank, NA",
            "The Citizens Savings Bank",
        ]
        dfnew = df.map(try_remove_ws).replace(old, new)
        gtnew = ground_truth.map(try_remove_ws)
        converted = dfnew
        date_cols = ["Closing Date", "Updated Date"]
        converted[date_cols] = converted[date_cols].apply(pd.to_datetime)
        gtnew = gtnew[gtnew["Bank Name"].isin(converted["Bank Name"])].reset_index(
            drop=True
        )
        tm.assert_frame_equal(converted, gtnew)

    @pytest.mark.slow
    def test_heartland_bank(self, banklist_data, flavor_read_html):
        gc = "Heartland Bank"
        with open(banklist_data, encoding="utf-8") as f:
            raw_text = f.read()

        assert gc in raw_text
        df = flavor_read_html(banklist_data, match=gc, attrs={"id": "table"})[0]
        assert gc in df.to_string()

    def test_different_number_of_cols(self, flavor_read_html):
        expected = flavor_read_html(
            StringIO(
                """<table>
                        <thead>
                            <tr style="text-align: right;">
                            <th></th>
                            <th>C_l0_g0</th>
                            <th>C_l0_g1</th>
                            <th>C_l0_g2</th>
                            <th>C_l0_g3</th>
                            <th>C_l0_g4</th>
                            </tr>
                        </thead>
                        <tbody>
                            <tr>
                            <th>R_l0_g0</th>
                            <td> 0.763</td>
                            <td> 0.233</td>
                            <td> nan</td>
                            <td> nan</td>
                            <td> nan</td>
                            </tr>
                            <tr>
                            <th>R_l0_g1</th>
                            <td> 0.244</td>
                            <td> 0.285</td>
                            <td> 0.392</td>
                            <td> 0.137</td>
                            <td> 0.222</td>
                            </tr>
                        </tbody>
                    </table>"""
            ),
            index_col=0,
        )[0]

        result = flavor_read_html(
            StringIO(
                """<table>
                    <thead>
                        <tr style="text-align: right;">
                        <th></th>
                        <th>C_l0_g0</th>
                        <th>C_l0_g1</th>
                        <th>C_l0_g2</th>
                        <th>C_l0_g3</th>
                        <th>C_l0_g4</th>
                        </tr>
                    </thead>
                    <tbody>
                        <tr>
                        <th>R_l0_g0</th>
                        <td> 0.763</td>
                        <td> 0.233</td>
                        </tr>
                        <tr>
                        <th>R_l0_g1</th>
                        <td> 0.244</td>
                        <td> 0.285</td>
                        <td> 0.392</td>
                        <td> 0.137</td>
                        <td> 0.222</td>
                        </tr>
                    </tbody>
                 </table>"""
            ),
            index_col=0,
        )[0]

        tm.assert_frame_equal(result, expected)

    def test_colspan_rowspan_1(self, flavor_read_html):
        # GH17054
        result = flavor_read_html(
            StringIO(
                """
            <table>
                <tr>
                    <th>A</th>
                    <th colspan="1">B</th>
                    <th rowspan="1">C</th>
                </tr>
                <tr>
                    <td>a</td>
                    <td>b</td>
                    <td>c</td>
                </tr>
            </table>
        """
            )
        )[0]

        expected = pd.DataFrame([["a", "b", "c"]], columns=["A", "B", "C"])

        tm.assert_frame_equal(result, expected)

    def test_colspan_rowspan_copy_values(self, flavor_read_html):
        # GH17054

        # In ASCII, with lowercase letters being copies:
        #
        # X x Y Z W
        # A B b z C

        result = flavor_read_html(
            StringIO(
                """
            <table>
                <tr>
                    <td colspan="2">X</td>
                    <td>Y</td>
                    <td rowspan="2">Z</td>
                    <td>W</td>
                </tr>
                <tr>
                    <td>A</td>
                    <td colspan="2">B</td>
                    <td>C</td>
                </tr>
            </table>
        """
            ),
            header=0,
        )[0]

        expected = pd.DataFrame(
            data=[["A", "B", "B", "Z", "C"]], columns=["X", "X.1", "Y", "Z", "W"]
        )

        tm.assert_frame_equal(result, expected)

    def test_colspan_rowspan_both_not_1(self, flavor_read_html):
        # GH17054

        # In ASCII, with lowercase letters being copies:
        #
        # A B b b C
        # a b b b D

        result = flavor_read_html(
            StringIO(
                """
            <table>
                <tr>
                    <td rowspan="2">A</td>
                    <td rowspan="2" colspan="3">B</td>
                    <td>C</td>
                </tr>
                <tr>
                    <td>D</td>
                </tr>
            </table>
        """
            ),
            header=0,
        )[0]

        expected = pd.DataFrame(
            data=[["A", "B", "B", "B", "D"]], columns=["A", "B", "B.1", "B.2", "C"]
        )

        tm.assert_frame_equal(result, expected)

    def test_rowspan_at_end_of_row(self, flavor_read_html):
        # GH17054

        # In ASCII, with lowercase letters being copies:
        #
        # A B
        # C b

        result = flavor_read_html(
            StringIO(
                """
            <table>
                <tr>
                    <td>A</td>
                    <td rowspan="2">B</td>
                </tr>
                <tr>
                    <td>C</td>
                </tr>
            </table>
        """
            ),
            header=0,
        )[0]

        expected = pd.DataFrame(data=[["C", "B"]], columns=["A", "B"])

        tm.assert_frame_equal(result, expected)

    def test_rowspan_only_rows(self, flavor_read_html):
        # GH17054

        result = flavor_read_html(
            StringIO(
                """
            <table>
                <tr>
                    <td rowspan="3">A</td>
                    <td rowspan="3">B</td>
                </tr>
            </table>
        """
            ),
            header=0,
        )[0]

        expected = pd.DataFrame(data=[["A", "B"], ["A", "B"]], columns=["A", "B"])

        tm.assert_frame_equal(result, expected)

    def test_rowspan_in_header_overflowing_to_body(self, flavor_read_html):
        # GH60210

        result = flavor_read_html(
            StringIO(
                """
            <table>
                <tr>
                    <th rowspan="2">A</th>
                    <th>B</th>
                </tr>
                <tr>
                    <td>1</td>
                </tr>
                <tr>
                    <td>C</td>
                    <td>2</td>
                </tr>
            </table>
        """
            )
        )[0]

        expected = pd.DataFrame(data=[["A", 1], ["C", 2]], columns=["A", "B"])

        tm.assert_frame_equal(result, expected)

    def test_header_inferred_from_rows_with_only_th(self, flavor_read_html):
        # GH17054
        result = flavor_read_html(
            StringIO(
                """
            <table>
                <tr>
                    <th>A</th>
                    <th>B</th>
                </tr>
                <tr>
                    <th>a</th>
                    <th>b</th>
                </tr>
                <tr>
                    <td>1</td>
                    <td>2</td>
                </tr>
            </table>
        """
            )
        )[0]

        columns = pd.MultiIndex(levels=[["A", "B"], ["a", "b"]], codes=[[0, 1], [0, 1]])
        expected = pd.DataFrame(data=[[1, 2]], columns=columns)

        tm.assert_frame_equal(result, expected)

    def test_parse_dates_list(self, flavor_read_html):
        df = pd.DataFrame({"date": pd.date_range("1/1/2001", periods=10)})

        expected = df[:]
        expected["date"] = expected["date"].dt.as_unit("us")

        str_df = df.to_html()
        res = flavor_read_html(StringIO(str_df), parse_dates=[1], index_col=0)
        tm.assert_frame_equal(expected, res[0])
        res = flavor_read_html(StringIO(str_df), parse_dates=["date"], index_col=0)
        tm.assert_frame_equal(expected, res[0])

    def test_wikipedia_states_table(self, datapath, flavor_read_html):
        data = datapath("io", "data", "html", "wikipedia_states.html")
        assert os.path.isfile(data), f"{data!r} is not a file"
        assert os.path.getsize(data), f"{data!r} is an empty file"
        result = flavor_read_html(data, match="Arizona", header=1)[0]
        assert result.shape == (60, 12)
        assert "Unnamed" in result.columns[-1]
        assert result["sq mi"].dtype == np.dtype("float64")
        assert np.allclose(result.loc[0, "sq mi"], 665384.04)

    def test_wikipedia_states_multiindex(self, datapath, flavor_read_html):
        data = datapath("io", "data", "html", "wikipedia_states.html")
        result = flavor_read_html(data, match="Arizona", index_col=0)[0]
        assert result.shape == (60, 11)
        assert "Unnamed" in result.columns[-1][1]
        assert result.columns.nlevels == 2
        assert np.allclose(result.loc["Alaska", ("Total area[2]", "sq mi")], 665384.04)

    def test_parser_error_on_empty_header_row(self, flavor_read_html):
        result = flavor_read_html(
            StringIO(
                """
                <table>
                    <thead>
                        <tr><th></th><th></tr>
                        <tr><th>A</th><th>B</th></tr>
                    </thead>
                    <tbody>
                        <tr><td>a</td><td>b</td></tr>
                    </tbody>
                </table>
            """
            ),
            header=[0, 1],
        )
        expected = pd.DataFrame(
            [["a", "b"]],
            columns=pd.MultiIndex.from_tuples(
                [("Unnamed: 0_level_0", "A"), ("Unnamed: 1_level_0", "B")]
            ),
        )
        tm.assert_frame_equal(result[0], expected)

    def test_decimal_rows(self, flavor_read_html):
        # GH 12907
        result = flavor_read_html(
            StringIO(
                """<html>
            <body>
             <table>
                <thead>
                    <tr>
                        <th>Header</th>
                    </tr>
                </thead>
                <tbody>
                    <tr>
                        <td>1100#101</td>
                    </tr>
                </tbody>
            </table>
            </body>
        </html>"""
            ),
            decimal="#",
        )[0]

        expected = pd.DataFrame(data={"Header": 1100.101}, index=[0])

        assert result["Header"].dtype == np.dtype("float64")
        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("arg", [True, False])
    def test_bool_header_arg(self, spam_data, arg, flavor_read_html):
        # GH 6114
        msg = re.escape(
            "Passing a bool to header is invalid. Use header=None for no header or "
            "header=int or list-like of ints to specify the row(s) making up the "
            "column names"
        )
        with pytest.raises(TypeError, match=msg):
            flavor_read_html(spam_data, header=arg)

    def test_converters(self, flavor_read_html):
        # GH 13461
        result = flavor_read_html(
            StringIO(
                """<table>
                 <thead>
                   <tr>
                     <th>a</th>
                    </tr>
                 </thead>
                 <tbody>
                   <tr>
                     <td> 0.763</td>
                   </tr>
                   <tr>
                     <td> 0.244</td>
                   </tr>
                 </tbody>
               </table>"""
            ),
            converters={"a": str},
        )[0]

        expected = pd.DataFrame({"a": ["0.763", "0.244"]})

        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize(
        "dtype, expected",
        [
            (
                {"id": str, "val": str, "n": "Int64"},
                {"val": ["1,000", "2.5"], "n": pd.array([1, None], dtype="Int64")},
            ),
            (
                {0: str, 1: str, 2: "Int64"},
                {"val": ["1,000", "2.5"], "n": pd.array([1, None], dtype="Int64")},
            ),
            (str, {"val": ["1,000", "2.5"], "n": pd.Series(["1", np.nan], dtype=str)}),
        ],
    )
    def test_dtype(self, flavor_read_html, dtype, expected):
        # GH#39804 a str dtype skips thousands parsing
        html = """<table>
            <thead><tr><th>id</th><th>val</th><th>n</th></tr></thead>
            <tbody>
              <tr><td>007</td><td>1,000</td><td>1</td></tr>
              <tr><td>010</td><td>2.5</td><td></td></tr>
            </tbody>
          </table>"""
        result = flavor_read_html(StringIO(html), dtype=dtype)[0]
        expected = pd.DataFrame(
            {
                "id": pd.array(["007", "010"], dtype=str),
                "val": pd.array(expected["val"], dtype=str),
                "n": expected["n"],
            }
        )
        tm.assert_frame_equal(result, expected)

    def test_na_values_dict_unnamed_index(self, flavor_read_html):
        # GH#73365
        data = """<table>
            <tr><th></th><th>a</th></tr>
            <tr><td>1</td><td>1</td></tr>
            <tr><td>NA</td><td>-</td></tr>
        </table>"""
        dfs = flavor_read_html(StringIO(data), index_col=0, na_values={"a": ["-"]})
        expected = pd.DataFrame({"a": [1.0, np.nan]}, index=[1.0, np.nan])
        tm.assert_frame_equal(dfs[0], expected)

    def test_na_values(self, flavor_read_html):
        # GH 13461
        result = flavor_read_html(
            StringIO(
                """<table>
                 <thead>
                   <tr>
                     <th>a</th>
                   </tr>
                 </thead>
                 <tbody>
                   <tr>
                     <td> 0.763</td>
                   </tr>
                   <tr>
                     <td> 0.244</td>
                   </tr>
                 </tbody>
               </table>"""
            ),
            na_values=[0.244],
        )[0]

        expected = pd.DataFrame({"a": [0.763, np.nan]})

        tm.assert_frame_equal(result, expected)

    def test_keep_default_na(self, flavor_read_html):
        html_data = """<table>
                        <thead>
                            <tr>
                            <th>a</th>
                            </tr>
                        </thead>
                        <tbody>
                            <tr>
                            <td> N/A</td>
                            </tr>
                            <tr>
                            <td> NA</td>
                            </tr>
                        </tbody>
                    </table>"""

        expected_df = pd.DataFrame({"a": ["N/A", "NA"]})
        html_df = flavor_read_html(StringIO(html_data), keep_default_na=False)[0]
        tm.assert_frame_equal(expected_df, html_df)

        expected_df = pd.DataFrame({"a": [np.nan, np.nan]})
        html_df = flavor_read_html(StringIO(html_data), keep_default_na=True)[0]
        tm.assert_frame_equal(expected_df, html_df)

    def test_keep_default_na_not_bool(self, flavor_read_html):
        # GH#68341 a non-bool was taken for its truthiness
        html_data = "<table><tr><th>a</th></tr><tr><td>1</td></tr></table>"
        msg = 'For argument "keep_default_na" expected type bool'
        with pytest.raises(ValueError, match=msg):
            flavor_read_html(StringIO(html_data), keep_default_na="False")

    def test_preserve_empty_rows(self, flavor_read_html):
        result = flavor_read_html(
            StringIO(
                """
            <table>
                <tr>
                    <th>A</th>
                    <th>B</th>
                </tr>
                <tr>
                    <td>a</td>
                    <td>b</td>
                </tr>
                <tr>
                    <td></td>
                    <td></td>
                </tr>
            </table>
        """
            )
        )[0]

        expected = pd.DataFrame(data=[["a", "b"], [np.nan, np.nan]], columns=["A", "B"])

        tm.assert_frame_equal(result, expected)

    def test_ignore_empty_rows_when_inferring_header(self, flavor_read_html):
        result = flavor_read_html(
            StringIO(
                """
            <table>
                <thead>
                    <tr><th></th><th></tr>
                    <tr><th>A</th><th>B</th></tr>
                    <tr><th>a</th><th>b</th></tr>
                </thead>
                <tbody>
                    <tr><td>1</td><td>2</td></tr>
                </tbody>
            </table>
        """
            )
        )[0]

        columns = pd.MultiIndex(levels=[["A", "B"], ["a", "b"]], codes=[[0, 1], [0, 1]])
        expected = pd.DataFrame(data=[[1, 2]], columns=columns)

        tm.assert_frame_equal(result, expected)

    def test_multiple_header_rows(self, flavor_read_html):
        # Issue #13434
        expected_df = pd.DataFrame(
            data=[("Hillary", 68, "D"), ("Bernie", 74, "D"), ("Donald", 69, "R")]
        )
        expected_df.columns = pd.MultiIndex.from_arrays(
            [
                ["Unnamed: 0_level_0", "Age", "Party"],
                ["Name", "Unnamed: 1_level_1", "Unnamed: 2_level_1"],
            ]
        )
        html = expected_df.to_html(index=False)
        html_df = flavor_read_html(StringIO(html))[0]
        tm.assert_frame_equal(expected_df, html_df)

    @pytest.mark.parametrize(
        "index, columns",
        [
            (pd.Index(["a", "b"], name="idx"), pd.Index(["A", "B"])),
            (
                pd.MultiIndex.from_tuples([("a", 1), ("b", 2)], names=["i0", None]),
                pd.Index(["A", "B"]),
            ),
            (
                pd.Index(["a", "b"], name="idx"),
                pd.MultiIndex.from_tuples([("X", "A"), ("Y", "B")], names=["c0", "c1"]),
            ),
        ],
    )
    def test_to_html_roundtrip_index_names(self, flavor_read_html, index, columns):
        # GH#8897
        df = pd.DataFrame([[0, 1], [2, 3]], index=index, columns=columns)
        index_col = 0 if index.nlevels == 1 else list(range(index.nlevels))
        result = flavor_read_html(StringIO(df.to_html()), index_col=index_col)[0]
        tm.assert_frame_equal(result, df)

        # skiprows counts the index-names row; skip the first data row
        nrows = columns.nlevels + 1
        result = flavor_read_html(
            StringIO(df.to_html()), index_col=index_col, skiprows=[nrows]
        )[0]
        tm.assert_frame_equal(result, df.iloc[1:])

    def test_works_on_valid_markup(self, datapath, flavor_read_html):
        filename = datapath("io", "data", "html", "valid_markup.html")
        dfs = flavor_read_html(filename, index_col=0)
        assert isinstance(dfs, list)
        assert isinstance(dfs[0], pd.DataFrame)

    @pytest.mark.slow
    def test_fallback_success(self, datapath, flavor_read_html):
        banklist_data = datapath("io", "data", "html", "banklist.html")

        flavor_read_html(banklist_data, match=".*Water.*", engine=["lxml", "html5lib"])

    def test_to_html_timestamp(self):
        rng = pd.date_range("2000-01-01", periods=10)
        df = pd.DataFrame(np.random.default_rng(2).standard_normal((10, 4)), index=rng)

        result = df.to_html()
        assert "2000-01-01" in result

    def test_to_html_borderless(self):
        df = pd.DataFrame([{"A": 1, "B": 2}])
        out_border_default = df.to_html()
        out_border_true = df.to_html(border=True)
        out_border_explicit_default = df.to_html(border=1)
        out_border_nondefault = df.to_html(border=2)
        out_border_zero = df.to_html(border=0)

        out_border_false = df.to_html(border=False)

        assert ' border="1"' in out_border_default
        assert out_border_true == out_border_default
        assert out_border_default == out_border_explicit_default
        assert out_border_default != out_border_nondefault
        assert ' border="2"' in out_border_nondefault
        assert ' border="0"' not in out_border_zero
        assert " border" not in out_border_false
        assert out_border_zero == out_border_false

    @pytest.mark.parametrize(
        "displayed_only,exp0,exp1",
        [
            (True, ["foo"], None),
            (False, ["foo  bar  baz  qux"], pd.DataFrame(["foo"])),
        ],
    )
    def test_displayed_only(self, displayed_only, exp0, exp1, flavor_read_html):
        # GH 20027
        data = """<html>
          <body>
            <table>
              <tr>
                <td>
                  foo
                  <span style="display:none;text-align:center">bar</span>
                  <span style="display:none">baz</span>
                  <span style="display: none">qux</span>
                </td>
              </tr>
            </table>
            <table style="display: none">
              <tr>
                <td>foo</td>
              </tr>
            </table>
          </body>
        </html>"""

        exp0 = pd.DataFrame(exp0)
        dfs = flavor_read_html(StringIO(data), displayed_only=displayed_only)
        tm.assert_frame_equal(dfs[0], exp0)

        if exp1 is not None:
            tm.assert_frame_equal(dfs[1], exp1)
        else:
            assert len(dfs) == 1  # Should not parse hidden table

    @pytest.mark.parametrize("displayed_only", [True, False])
    def test_displayed_only_with_many_elements(self, displayed_only, flavor_read_html):
        html_table = """
        <table>
            <tr>
                <th>A</th>
                <th>B</th>
            </tr>
            <tr>
                <td>1</td>
                <td>2</td>
            </tr>
            <tr>
                <td><span style="display:none"></span>4</td>
                <td>5</td>
            </tr>
        </table>
        """
        result = flavor_read_html(StringIO(html_table), displayed_only=displayed_only)[
            0
        ]
        expected = pd.DataFrame({"A": [1, 4], "B": [2, 5]})
        tm.assert_frame_equal(result, expected)

    @pytest.mark.filterwarnings(
        "ignore:You provided Unicode markup but also provided a value for "
        "from_encoding.*:UserWarning"
    )
    def test_encode(self, html_encoding_file, flavor_read_html):
        base_path = os.path.basename(html_encoding_file)
        root = os.path.splitext(base_path)[0]
        _, encoding = root.split("_")

        try:
            with open(html_encoding_file, "rb") as fobj:
                from_string = flavor_read_html(
                    BytesIO(fobj.read()), encoding=encoding, index_col=0
                ).pop()

            with open(html_encoding_file, "rb") as fobj:
                from_file_like = flavor_read_html(
                    BytesIO(fobj.read()), encoding=encoding, index_col=0
                ).pop()

            from_filename = flavor_read_html(
                html_encoding_file, encoding=encoding, index_col=0
            ).pop()
            tm.assert_frame_equal(from_string, from_file_like)
            tm.assert_frame_equal(from_string, from_filename)
        except Exception:
            # seems utf-16/32 fail on windows
            if is_platform_windows():
                if "16" in encoding or "32" in encoding:
                    pytest.skip()
            raise

    @pytest.mark.filterwarnings(
        "ignore:You provided Unicode markup but also provided a value for "
        "from_encoding.*:UserWarning"
    )
    @pytest.mark.parametrize(
        "encoding, text",
        [
            ("latin-1", "café"),
            ("latin1", "café"),
            ("iso-8859-1", "café"),
            ("cp1252", "café"),
            ("euc-jp", "日本"),
            ("iso-2022-jp", "日本"),
            ("utf-16le", "日本"),
            ("utf_8", "café"),
            ("u8", "café"),
            ("koi8_r", "привет"),
        ],
    )
    def test_encoding_name_normalized(self, flavor_read_html, tmp_path, encoding, text):
        # GH#72551
        path = tmp_path / "table.html"
        html = f"<table><tr><th>a</th></tr><tr><td>{text}</td></tr></table>"
        path.write_bytes(html.encode(encoding))
        result = flavor_read_html(path, encoding=encoding)[0]
        expected = pd.DataFrame({"a": [text]})
        tm.assert_frame_equal(result, expected)

    def test_parse_failure_unseekable(self, flavor_read_html):
        # Issue #17975

        if flavor_read_html.keywords.get("engine") == "lxml":
            pytest.skip("Not applicable for lxml")

        class UnseekableStringIO(StringIO):
            def seekable(self):
                return False

        bad = UnseekableStringIO(
            """
            <table><tr><td>spam<foobr />eggs</td></tr></table>"""
        )

        assert flavor_read_html(bad)

        with pytest.raises(ValueError, match="passed a non-rewindable file object"):
            flavor_read_html(bad)

    def test_parse_failure_rewinds(self, flavor_read_html):
        # Issue #17975

        good = MockFile("<table><tr><td>spam<br />eggs</td></tr></table>")
        bad = MockFile("<table><tr><td>spam<foobr />eggs</td></tr></table>")

        assert flavor_read_html(good)
        assert flavor_read_html(bad)

    @pytest.mark.slow
    @pytest.mark.single_cpu
    def test_importcheck_thread_safety(self, datapath, flavor_read_html):
        # see gh-16928

        class ErrorThread(threading.Thread):
            def run(self):
                try:
                    super().run()
                except Exception as err:
                    self.err = err
                else:
                    self.err = None

        filename = datapath("io", "data", "html", "valid_markup.html")
        helper_thread1 = ErrorThread(target=flavor_read_html, args=(filename,))
        helper_thread2 = ErrorThread(target=flavor_read_html, args=(filename,))

        helper_thread1.start()
        helper_thread2.start()

        while helper_thread1.is_alive() or helper_thread2.is_alive():
            pass
        assert None is helper_thread1.err is helper_thread2.err

    def test_parse_path_object(self, datapath, flavor_read_html):
        # GH 37705
        file_path_string = datapath("io", "data", "html", "spam.html")
        file_path = Path(file_path_string)
        df1 = flavor_read_html(file_path_string)[0]
        df2 = flavor_read_html(file_path)[0]
        tm.assert_frame_equal(df1, df2)

    def test_parse_br_as_space(self, flavor_read_html):
        # GH 29528: pd.read_html() convert <br> to space
        result = flavor_read_html(
            StringIO(
                """
            <table>
                <tr>
                    <th>A</th>
                </tr>
                <tr>
                    <td>word1<br>word2</td>
                </tr>
            </table>
        """
            )
        )[0]

        expected = pd.DataFrame(data=[["word1 word2"]], columns=["A"])

        tm.assert_frame_equal(result, expected)

    @pytest.mark.parametrize("arg", ["all", "body", "header", "footer"])
    def test_extract_links(self, arg, flavor_read_html):
        gh_13141_data = """
          <table>
            <tr>
              <th>HTTP</th>
              <th>FTP</th>
              <th><a href="https://en.wiktionary.org/wiki/linkless">Linkless</a></th>
            </tr>
            <tr>
              <td><a href="https://en.wikipedia.org/">Wikipedia</a></td>
              <td>SURROUNDING <a href="ftp://ftp.us.debian.org/">Debian</a> TEXT</td>
              <td>Linkless</td>
            </tr>
            <tfoot>
              <tr>
                <td><a href="https://en.wikipedia.org/wiki/Page_footer">Footer</a></td>
                <td>
                  Multiple <a href="1">links:</a> <a href="2">Only first captured.</a>
                </td>
              </tr>
            </tfoot>
          </table>
          """

        gh_13141_expected = {
            "head_ignore": ["HTTP", "FTP", "Linkless"],
            "head_extract": [
                ("HTTP", None),
                ("FTP", None),
                ("Linkless", "https://en.wiktionary.org/wiki/linkless"),
            ],
            "body_ignore": ["Wikipedia", "SURROUNDING Debian TEXT", "Linkless"],
            "body_extract": [
                ("Wikipedia", "https://en.wikipedia.org/"),
                ("SURROUNDING Debian TEXT", "ftp://ftp.us.debian.org/"),
                ("Linkless", None),
            ],
            "footer_ignore": [
                "Footer",
                "Multiple links: Only first captured.",
                None,
            ],
            "footer_extract": [
                ("Footer", "https://en.wikipedia.org/wiki/Page_footer"),
                ("Multiple links: Only first captured.", "1"),
                None,
            ],
        }

        data_exp = gh_13141_expected["body_ignore"]
        foot_exp = gh_13141_expected["footer_ignore"]
        head_exp = gh_13141_expected["head_ignore"]
        if arg == "all":
            data_exp = gh_13141_expected["body_extract"]
            foot_exp = gh_13141_expected["footer_extract"]
            head_exp = gh_13141_expected["head_extract"]
        elif arg == "body":
            data_exp = gh_13141_expected["body_extract"]
        elif arg == "footer":
            foot_exp = gh_13141_expected["footer_extract"]
        elif arg == "header":
            head_exp = gh_13141_expected["head_extract"]

        result = flavor_read_html(StringIO(gh_13141_data), extract_links=arg)[0]
        expected = pd.DataFrame(
            [data_exp, foot_exp], columns=pd.Index(head_exp, tupleize_cols=False)
        )
        expected = expected.fillna(np.nan)
        tm.assert_frame_equal(result, expected)

    def test_extract_links_bad(self, spam_data):
        msg = (
            "`extract_links` must be one of "
            '{None, "header", "footer", "body", "all"}, got "incorrect"'
        )
        with pytest.raises(ValueError, match=msg):
            pd.read_html(spam_data, extract_links="incorrect")

    def test_extract_links_all_no_header(self, flavor_read_html):
        # GH 48316
        data = """
        <table>
          <tr>
            <td>
              <a href='https://google.com'>Google.com</a>
            </td>
          </tr>
        </table>
        """
        result = flavor_read_html(StringIO(data), extract_links="all")[0]
        expected = pd.DataFrame([[("Google.com", "https://google.com")]])
        tm.assert_frame_equal(result, expected)

    def test_invalid_dtype_backend(self):
        msg = (
            "dtype_backend numpy is invalid, only 'numpy_nullable' and "
            "'pyarrow' are allowed."
        )
        with pytest.raises(ValueError, match=msg):
            pd.read_html("test", dtype_backend="numpy")

    def test_style_tag(self, flavor_read_html):
        # GH 48316
        data = """
        <table>
            <tr>
                <th>
                    <style>.style</style>
                    A
                    </th>
                <th>B</th>
            </tr>
            <tr>
                <td>A1</td>
                <td>B1</td>
            </tr>
            <tr>
                <td>A2</td>
                <td>B2</td>
            </tr>
        </table>
        """
        result = flavor_read_html(StringIO(data))[0]
        expected = pd.DataFrame(data=[["A1", "B1"], ["A2", "B2"]], columns=["A", "B"])
        tm.assert_frame_equal(result, expected)

    def test_read_html_comma_separated_digit_groups(self, flavor_read_html):
        # GH#52619 - ensure read_html doesn't suffer from catastrophic
        # backtracking when cells contain comma-separated digit groups
        # followed by non-numeric text.
        data = """<table>
            <tr><th>Codes</th></tr>
            <tr><td>41651,65125,17328,02872,49459,79208,ABCDE</td></tr>
        </table>"""
        result = flavor_read_html(StringIO(data))[0]
        expected = pd.DataFrame(
            {"Codes": ["41651,65125,17328,02872,49459,79208,ABCDE"]}
        )
        tm.assert_frame_equal(result, expected)
