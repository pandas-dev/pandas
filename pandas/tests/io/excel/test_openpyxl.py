import contextlib
from datetime import (
    date,
    datetime,
)
from pathlib import Path
import re
import uuid

import numpy as np
import pytest

import pandas as pd
import pandas._testing as tm

from pandas.io.excel import (
    ExcelWriter,
    _base as _excel_base,
    _OpenpyxlWriter,
)
from pandas.io.excel._openpyxl import OpenpyxlReader

openpyxl = pytest.importorskip("openpyxl")

# These tests read xlsx back with the default engine; the pending
# calamine-default change (GH#56542) is not what they exercise.
pytestmark = pytest.mark.filterwarnings(
    "ignore:The default engine for reading:pandas.errors.Pandas4Warning"
)


@pytest.fixture
def ext():
    return ".xlsx"


@pytest.fixture
def tmp_excel(ext, tmp_path):
    tmp = tmp_path / f"{uuid.uuid4()}{ext}"
    tmp.touch()
    return str(tmp)


@pytest.mark.parametrize("ext", [".xlsx", ".xlsm"])
@pytest.mark.parametrize("mode", ["w", "a"])
@pytest.mark.parametrize("date_format", [None, "DD/MM/YYYY"])
@pytest.mark.parametrize("datetime_format", [None, "DD/MM/YYYY HH:MM"])
def test_date_datetime_format(tmp_excel, mode, date_format, datetime_format):
    # GH#44284
    if mode == "a":
        pd.DataFrame({"existing": [1]}).to_excel(
            tmp_excel, engine="openpyxl", sheet_name="existing"
        )
    df = pd.DataFrame(
        {
            "date": [date(2021, 11, 2)],
            "datetime": [datetime(2021, 11, 2, 13, 14, 15)],
        }
    )

    with ExcelWriter(
        tmp_excel,
        engine="openpyxl",
        mode=mode,
        date_format=date_format,
        datetime_format=datetime_format,
    ) as writer:
        df.to_excel(writer, sheet_name="dates", index=False)

    with contextlib.closing(openpyxl.load_workbook(tmp_excel)) as workbook:
        sheet = workbook["dates"]
        assert sheet["A2"].number_format == (date_format or "YYYY-MM-DD")
        assert sheet["B2"].number_format == (datetime_format or "YYYY-MM-DD HH:MM:SS")
        if mode == "a":
            assert workbook["existing"]["B2"].value == 1


def test_to_excel_styleconverter():
    from openpyxl import styles

    hstyle = {
        "font": {"color": "00FF0000", "bold": True},
        "borders": {"top": "thin", "right": "thin", "bottom": "thin", "left": "thin"},
        "alignment": {"horizontal": "center", "vertical": "top"},
        "fill": {"patternType": "solid", "fgColor": {"rgb": "006666FF", "tint": 0.3}},
        "number_format": {"format_code": "0.00"},
        "protection": {"locked": True, "hidden": False},
    }

    font_color = styles.Color("00FF0000")
    font = styles.Font(bold=True, color=font_color)
    side = styles.Side(style=styles.borders.BORDER_THIN)
    border = styles.Border(top=side, right=side, bottom=side, left=side)
    alignment = styles.Alignment(horizontal="center", vertical="top")
    fill_color = styles.Color(rgb="006666FF", tint=0.3)
    fill = styles.PatternFill(patternType="solid", fgColor=fill_color)

    number_format = "0.00"

    protection = styles.Protection(locked=True, hidden=False)

    kw = _OpenpyxlWriter._convert_to_style_kwargs(hstyle)
    assert kw["font"] == font
    assert kw["border"] == border
    assert kw["alignment"] == alignment
    assert kw["fill"] == fill
    assert kw["number_format"] == number_format
    assert kw["protection"] == protection


def test_write_cells_merge_styled(tmp_excel):
    from pandas.io.formats.excel import ExcelCell

    sheet_name = "merge_styled"

    sty_b1 = {"font": {"color": "00FF0000"}}
    sty_a2 = {"font": {"color": "0000FF00"}}

    initial_cells = [
        ExcelCell(col=1, row=0, val=42, style=sty_b1),
        ExcelCell(col=0, row=1, val=99, style=sty_a2),
    ]

    sty_merged = {"font": {"color": "000000FF", "bold": True}}
    sty_kwargs = _OpenpyxlWriter._convert_to_style_kwargs(sty_merged)
    openpyxl_sty_merged = sty_kwargs["font"]
    merge_cells = [
        ExcelCell(
            col=0, row=0, val="pandas", mergestart=1, mergeend=1, style=sty_merged
        )
    ]

    with _OpenpyxlWriter(tmp_excel) as writer:
        writer._write_cells(initial_cells, sheet_name=sheet_name)
        writer._write_cells(merge_cells, sheet_name=sheet_name)

        wks = writer.sheets[sheet_name]
    xcell_b1 = wks["B1"]
    xcell_a2 = wks["A2"]
    assert xcell_b1.font == openpyxl_sty_merged
    assert xcell_a2.font == openpyxl_sty_merged


@pytest.mark.parametrize("iso_dates", [True, False])
def test_engine_kwargs_write(tmp_excel, iso_dates):
    # GH 42286 GH 43445
    engine_kwargs = {"iso_dates": iso_dates}
    with ExcelWriter(
        tmp_excel, engine="openpyxl", engine_kwargs=engine_kwargs
    ) as writer:
        assert writer.book.iso_dates == iso_dates
        # ExcelWriter won't allow us to close without writing something
        pd.DataFrame().to_excel(writer)


def test_engine_kwargs_append_invalid(tmp_excel):
    # GH 43445
    # test whether an invalid engine kwargs actually raises
    pd.DataFrame(["hello", "world"]).to_excel(tmp_excel)
    with pytest.raises(
        TypeError,
        match=re.escape(
            "load_workbook() got an unexpected keyword argument 'apple_banana'"
        ),
    ):
        with ExcelWriter(
            tmp_excel,
            engine="openpyxl",
            mode="a",
            engine_kwargs={"apple_banana": "fruit"},
        ) as writer:
            # ExcelWriter needs us to write something to close properly
            pd.DataFrame(["good"]).to_excel(writer, sheet_name="Sheet2")


@pytest.mark.parametrize("if_sheet_exists", [None, "replace"])
def test_append_nonexistent_file(tmp_path, if_sheet_exists):
    # GH 61634
    path = tmp_path / "test.xlsx"
    df = pd.DataFrame({"A": [1, 2, 3]})

    with ExcelWriter(
        path,
        engine="openpyxl",
        mode="a",
        if_sheet_exists=if_sheet_exists,
    ) as writer:
        df.to_excel(writer, index=False)

    result = pd.read_excel(path, engine="openpyxl")
    pd.testing.assert_frame_equal(result, df)


@pytest.mark.parametrize(
    "path", ["https://example.com/test.xlsx", "s3://bucket/test.xlsx"]
)
def test_append_missing_remote_file(path, monkeypatch):
    # GH 61634
    def mock_get_handle(path, mode, **kwargs):
        assert mode == "r+b"
        raise FileNotFoundError(path)

    monkeypatch.setattr("pandas.io.excel._base.get_handle", mock_get_handle)

    with pytest.raises(FileNotFoundError):
        ExcelWriter(path, engine="openpyxl", mode="a")


def test_append_nonexistent_file_with_engine_kwargs(tmp_path):
    # GH 61634
    path = tmp_path / "test.xlsx"

    with pytest.raises(FileNotFoundError):
        ExcelWriter(
            path,
            engine="openpyxl",
            mode="a",
            engine_kwargs={"data_only": True},
        )

    assert not path.exists()


@pytest.mark.parametrize("data_only, expected", [(True, 0), (False, "=1+1")])
def test_engine_kwargs_append_data_only(tmp_excel, data_only, expected):
    # GH 43445
    # tests whether the data_only engine_kwarg actually works well for
    # openpyxl's load_workbook
    pd.DataFrame(["=1+1"]).to_excel(tmp_excel)
    with ExcelWriter(
        tmp_excel, engine="openpyxl", mode="a", engine_kwargs={"data_only": data_only}
    ) as writer:
        assert writer.sheets["Sheet1"]["B2"].value == expected
        # ExcelWriter needs us to writer something to close properly?
        pd.DataFrame().to_excel(writer, sheet_name="Sheet2")

    # ensure that data_only also works for reading
    #  and that formulas/values roundtrip
    assert (
        pd.read_excel(
            tmp_excel,
            sheet_name="Sheet1",
            engine="openpyxl",
            engine_kwargs={"data_only": data_only},
        ).iloc[0, 1]
        == expected
    )


@pytest.mark.parametrize("kwarg_name", ["read_only", "data_only"])
@pytest.mark.parametrize("kwarg_value", [True, False])
def test_engine_kwargs_append_reader(datapath, ext, kwarg_name, kwarg_value):
    # GH 55027
    # test that `read_only` and `data_only` can be passed to
    #  `openpyxl.reader.excel.load_workbook` via `engine_kwargs`
    filename = datapath("io", "data", "excel", "test1" + ext)
    with contextlib.closing(
        OpenpyxlReader(filename, engine_kwargs={kwarg_name: kwarg_value})
    ) as reader:
        assert getattr(reader.book, kwarg_name) == kwarg_value


@pytest.mark.parametrize(
    "mode,expected", [("w", ["baz"]), ("a", ["foo", "bar", "baz"])]
)
def test_write_append_mode(tmp_excel, mode, expected):
    df = pd.DataFrame([1], columns=["baz"])

    wb = openpyxl.Workbook()
    wb.worksheets[0].title = "foo"
    wb.worksheets[0]["A1"].value = "foo"
    wb.create_sheet("bar")
    wb.worksheets[1]["A1"].value = "bar"
    wb.save(tmp_excel)

    with ExcelWriter(tmp_excel, engine="openpyxl", mode=mode) as writer:
        df.to_excel(writer, sheet_name="baz", index=False)

    with contextlib.closing(openpyxl.load_workbook(tmp_excel)) as wb2:
        result = [sheet.title for sheet in wb2.worksheets]
        assert result == expected

        for index, cell_value in enumerate(expected):
            assert wb2.worksheets[index]["A1"].value == cell_value


@pytest.mark.parametrize(
    "if_sheet_exists,num_sheets,expected",
    [
        ("new", 2, ["apple", "banana"]),
        ("replace", 1, ["pear"]),
        ("overlay", 1, ["pear", "banana"]),
    ],
)
def test_if_sheet_exists_append_modes(tmp_excel, if_sheet_exists, num_sheets, expected):
    # GH 40230
    df1 = pd.DataFrame({"fruit": ["apple", "banana"]})
    df2 = pd.DataFrame({"fruit": ["pear"]})

    df1.to_excel(tmp_excel, engine="openpyxl", sheet_name="foo", index=False)
    with ExcelWriter(
        tmp_excel, engine="openpyxl", mode="a", if_sheet_exists=if_sheet_exists
    ) as writer:
        df2.to_excel(writer, sheet_name="foo", index=False)

    with contextlib.closing(openpyxl.load_workbook(tmp_excel)) as wb:
        assert len(wb.sheetnames) == num_sheets
        assert wb.sheetnames[0] == "foo"
        result = pd.read_excel(wb, "foo", engine="openpyxl")
        assert list(result["fruit"]) == expected
        if len(wb.sheetnames) == 2:
            result = pd.read_excel(wb, wb.sheetnames[1], engine="openpyxl")
            tm.assert_frame_equal(result, df2)


@pytest.mark.parametrize(
    "startrow, startcol, greeting, goodbye",
    [
        (0, 0, ["poop", "world"], ["goodbye", "people"]),
        (0, 1, ["hello", "world"], ["poop", "people"]),
        (1, 0, ["hello", "poop"], ["goodbye", "people"]),
        (1, 1, ["hello", "world"], ["goodbye", "poop"]),
    ],
)
def test_append_overlay_startrow_startcol(
    tmp_excel, startrow, startcol, greeting, goodbye
):
    df1 = pd.DataFrame(
        {"greeting": ["hello", "world"], "goodbye": ["goodbye", "people"]}
    )
    df2 = pd.DataFrame(["poop"])

    df1.to_excel(tmp_excel, engine="openpyxl", sheet_name="poo", index=False)
    with ExcelWriter(
        tmp_excel, engine="openpyxl", mode="a", if_sheet_exists="overlay"
    ) as writer:
        # use startrow+1 because we don't have a header
        df2.to_excel(
            writer,
            index=False,
            header=False,
            startrow=startrow + 1,
            startcol=startcol,
            sheet_name="poo",
        )

    result = pd.read_excel(tmp_excel, sheet_name="poo", engine="openpyxl")
    expected = pd.DataFrame({"greeting": greeting, "goodbye": goodbye})
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "if_sheet_exists,msg",
    [
        (
            "invalid",
            "'invalid' is not valid for if_sheet_exists. Valid options "
            "are 'error', 'new', 'replace' and 'overlay'.",
        ),
        (
            "error",
            "Sheet 'foo' already exists and if_sheet_exists is set to 'error'.",
        ),
        (
            None,
            "Sheet 'foo' already exists and if_sheet_exists is set to 'error'.",
        ),
    ],
)
def test_if_sheet_exists_raises(tmp_excel, if_sheet_exists, msg):
    # GH 40230
    df = pd.DataFrame({"fruit": ["pear"]})
    df.to_excel(tmp_excel, sheet_name="foo", engine="openpyxl")
    with pytest.raises(ValueError, match=re.escape(msg)):
        with ExcelWriter(
            tmp_excel, engine="openpyxl", mode="a", if_sheet_exists=if_sheet_exists
        ) as writer:
            df.to_excel(writer, sheet_name="foo")


def test_to_excel_with_openpyxl_engine(tmp_excel):
    # GH 29854
    df1 = pd.DataFrame({"A": np.linspace(1, 10, 10)})
    df2 = pd.DataFrame({"B": np.linspace(1, 20, 10)})
    df = pd.concat([df1, df2], axis=1)
    styled = df.style.map(
        lambda val: f"color: {'red' if val < 0 else 'black'}"
    ).highlight_max()

    styled.to_excel(tmp_excel, engine="openpyxl")


@pytest.mark.parametrize("read_only", [True, False])
def test_read_workbook(datapath, ext, read_only):
    # GH 39528
    filename = datapath("io", "data", "excel", "test1" + ext)
    with contextlib.closing(
        openpyxl.load_workbook(filename, read_only=read_only)
    ) as wb:
        result = pd.read_excel(wb, engine="openpyxl")
    expected = pd.read_excel(filename)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "header, expected_data",
    [
        (
            0,
            {
                "Title": [np.nan, "A", 1, 2, 3],
                "Unnamed: 1": [np.nan, "B", 4, 5, 6],
                "Unnamed: 2": [np.nan, "C", 7, 8, 9],
            },
        ),
        (2, {"A": [1, 2, 3], "B": [4, 5, 6], "C": [7, 8, 9]}),
    ],
)
@pytest.mark.parametrize(
    "filename", ["dimension_missing", "dimension_small", "dimension_large"]
)
# When read_only is None, use read_excel instead of a workbook
@pytest.mark.parametrize("read_only", [True, False, None])
def test_read_with_bad_dimension(
    datapath, ext, header, expected_data, filename, read_only
):
    # GH 38956, 39001 - no/incorrect dimension information
    path = datapath("io", "data", "excel", f"{filename}{ext}")
    if read_only is None:
        result = pd.read_excel(path, header=header)
    else:
        with contextlib.closing(
            openpyxl.load_workbook(path, read_only=read_only)
        ) as wb:
            result = pd.read_excel(wb, engine="openpyxl", header=header)
    expected = pd.DataFrame(expected_data)
    tm.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "filename", ["dimension_missing", "dimension_small", "dimension_large"]
)
def test_read_with_bad_dimension_skiprows_callable_all(
    datapath, ext, filename, monkeypatch
):
    # GH 64027
    path = datapath("io", "data", "excel", f"{filename}{ext}")
    with monkeypatch.context() as m:
        m.setattr(_excel_base, "EXCEL_ROWS_MAX", 10)
        result = pd.read_excel(path, skiprows=lambda _: True, nrows=1)
    expected = pd.DataFrame()
    tm.assert_frame_equal(result, expected)


def test_append_mode_file(tmp_excel):
    # GH 39576
    df = pd.DataFrame()

    df.to_excel(tmp_excel, engine="openpyxl")

    with ExcelWriter(
        tmp_excel, mode="a", engine="openpyxl", if_sheet_exists="new"
    ) as writer:
        df.to_excel(writer)

    # make sure that zip files are not concatenated by making sure that
    # "docProps/app.xml" only occurs twice in the file
    data = Path(tmp_excel).read_bytes()
    first = data.find(b"docProps/app.xml")
    second = data.find(b"docProps/app.xml", first + 1)
    third = data.find(b"docProps/app.xml", second + 1)
    assert second != -1 and third == -1


# When read_only is None, use read_excel instead of a workbook
@pytest.mark.parametrize("read_only", [True, False, None])
def test_read_with_empty_trailing_rows(datapath, ext, read_only):
    # GH 39181
    path = datapath("io", "data", "excel", f"empty_trailing_rows{ext}")
    if read_only is None:
        result = pd.read_excel(path)
    else:
        with contextlib.closing(
            openpyxl.load_workbook(path, read_only=read_only)
        ) as wb:
            result = pd.read_excel(wb, engine="openpyxl")
    expected = pd.DataFrame(
        {
            "Title": [np.nan, "A", 1, 2, 3],
            "Unnamed: 1": [np.nan, "B", 4, 5, 6],
            "Unnamed: 2": [np.nan, "C", 7, 8, 9],
        }
    )
    tm.assert_frame_equal(result, expected)


# When read_only is None, use read_excel instead of a workbook
@pytest.mark.parametrize("read_only", [True, False, None])
def test_read_empty_with_blank_row(datapath, ext, read_only):
    # GH 39547 - empty excel file with a row that has no data
    path = datapath("io", "data", "excel", f"empty_with_blank_row{ext}")
    if read_only is None:
        result = pd.read_excel(path)
    else:
        with contextlib.closing(
            openpyxl.load_workbook(path, read_only=read_only)
        ) as wb:
            result = pd.read_excel(wb, engine="openpyxl")
    expected = pd.DataFrame()
    tm.assert_frame_equal(result, expected)


def test_book_and_sheets_consistent(tmp_excel):
    # GH#45687 - Ensure sheets is updated if user modifies book
    with ExcelWriter(tmp_excel, engine="openpyxl") as writer:
        assert writer.sheets == {}
        sheet = writer.book.create_sheet("test_name", 0)
        assert writer.sheets == {"test_name": sheet}


def test_ints_spelled_with_decimals(datapath, ext):
    # GH 46988 - openpyxl returns this sheet with floats
    path = datapath("io", "data", "excel", f"ints_spelled_with_decimals{ext}")
    result = pd.read_excel(path)
    expected = pd.DataFrame(range(2, 12), columns=[1])
    tm.assert_frame_equal(result, expected)


def test_read_multiindex_header_no_index_names(datapath, ext):
    # GH#47487
    path = datapath("io", "data", "excel", f"multiindex_no_index_names{ext}")
    result = pd.read_excel(path, index_col=[0, 1, 2], header=[0, 1, 2])
    expected = pd.DataFrame(
        [[np.nan, "x", "x", "x"], ["x", np.nan, np.nan, np.nan]],
        columns=pd.MultiIndex.from_tuples(
            [("X", "Y", "A1"), ("X", "Y", "A2"), ("XX", "YY", "B1"), ("XX", "YY", "B2")]
        ),
        index=pd.MultiIndex.from_tuples([("A", "AA", "AAA"), ("A", "BB", "BBB")]),
    )
    tm.assert_frame_equal(result, expected)


def test_read_excel_book_dimensions_preserved(tmp_excel):
    # GH#63010 - reading should not permanently reset the dimensions of the
    # worksheet handle available through ExcelFile.book
    df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
    df.to_excel(tmp_excel, index=False)

    with pd.ExcelFile(tmp_excel, engine="openpyxl") as excel_file:
        sheet = excel_file.book["Sheet1"]
        assert (sheet.max_row, sheet.max_column) == (3, 2)

        result = pd.read_excel(excel_file, sheet_name="Sheet1")

        assert (sheet.max_row, sheet.max_column) == (3, 2)

    tm.assert_frame_equal(result, df)


class TestWriteOnly:
    """Tests for write_only mode (GH#41681)."""

    def test_write_only_not_default(self, tmp_excel):
        with ExcelWriter(tmp_excel, engine="openpyxl") as writer:
            assert writer.book.write_only is False
            pd.DataFrame().to_excel(writer)

    def test_write_only_opt_in(self, tmp_excel):
        with ExcelWriter(
            tmp_excel, engine="openpyxl", engine_kwargs={"write_only": True}
        ) as writer:
            assert writer.book.write_only is True
            pd.DataFrame().to_excel(writer)

    def test_write_only_not_set_in_append_mode(self, tmp_excel):
        pd.DataFrame().to_excel(tmp_excel, engine="openpyxl")
        with ExcelWriter(tmp_excel, engine="openpyxl", mode="a") as writer:
            assert writer.book.write_only is False
            pd.DataFrame().to_excel(writer, sheet_name="Sheet2")

    def test_write_only_roundtrip(self, tmp_excel):
        # Verify basic data integrity through write-only path
        df = pd.DataFrame({"col1": [1, 2, 3], "col2": ["a", "b", "c"]})
        df.to_excel(
            tmp_excel,
            engine="openpyxl",
            engine_kwargs={"write_only": True},
            index=False,
        )
        result = pd.read_excel(tmp_excel, engine="openpyxl")
        tm.assert_frame_equal(result, df)

    def test_write_only_multiple_sheets(self, tmp_excel):
        df1 = pd.DataFrame({"a": [1, 2]})
        df2 = pd.DataFrame({"b": [3, 4]})
        with ExcelWriter(
            tmp_excel, engine="openpyxl", engine_kwargs={"write_only": True}
        ) as writer:
            df1.to_excel(writer, sheet_name="one", index=False)
            df2.to_excel(writer, sheet_name="two", index=False)
        result1 = pd.read_excel(tmp_excel, sheet_name="one", engine="openpyxl")
        result2 = pd.read_excel(tmp_excel, sheet_name="two", engine="openpyxl")
        tm.assert_frame_equal(result1, df1)
        tm.assert_frame_equal(result2, df2)

    def test_write_only_freeze_panes(self, tmp_excel):
        df = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
        df.to_excel(
            tmp_excel,
            engine="openpyxl",
            engine_kwargs={"write_only": True},
            freeze_panes=(1, 1),
        )
        wb = openpyxl.load_workbook(tmp_excel)
        ws = wb.active
        assert ws.freeze_panes == "B2"

    def test_write_only_merge_cells(self, tmp_excel):
        # MultiIndex columns produce merged header cells
        df = pd.DataFrame(
            [[1, 2]],
            columns=pd.MultiIndex.from_tuples([("a", "x"), ("a", "y")]),
        )
        df.to_excel(
            tmp_excel,
            engine="openpyxl",
            engine_kwargs={"write_only": True},
        )
        wb = openpyxl.load_workbook(tmp_excel)
        ws = wb.active
        assert len(ws.merged_cells.ranges) > 0

    def test_write_only_styling(self, tmp_excel):
        from pandas.io.formats.excel import ExcelCell

        styled_cells = [
            ExcelCell(
                row=0,
                col=0,
                val="styled",
                style={"font": {"bold": True, "color": "00FF0000"}},
            ),
        ]
        with _OpenpyxlWriter(tmp_excel, engine_kwargs={"write_only": True}) as writer:
            writer._write_cells(styled_cells, sheet_name="Sheet1")

        wb = openpyxl.load_workbook(tmp_excel)
        ws = wb["Sheet1"]
        cell = ws["A1"]
        assert cell.value == "styled"
        assert cell.font.bold is True
        assert cell.font.color.rgb == "00FF0000"

    def test_write_only_startrow_startcol(self, tmp_excel):
        df = pd.DataFrame({"a": [1]})
        df.to_excel(
            tmp_excel,
            engine="openpyxl",
            engine_kwargs={"write_only": True},
            startrow=3,
            startcol=2,
            index=False,
        )
        wb = openpyxl.load_workbook(tmp_excel)
        ws = wb.active
        # Header at row 4 (startrow=3, 1-indexed), col C (startcol=2, 1-indexed)
        assert ws.cell(row=4, column=3).value == "a"
        assert ws.cell(row=5, column=3).value == 1
        # Cells before start should be empty
        assert ws.cell(row=1, column=1).value is None
