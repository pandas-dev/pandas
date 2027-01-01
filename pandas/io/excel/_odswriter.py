from __future__ import annotations

import datetime
from itertools import product
import json
import operator
from typing import (
    TYPE_CHECKING,
    Any,
    overload,
)

from pandas.io.excel._base import ExcelWriter
from pandas.io.excel._util import (
    combine_kwargs,
    validate_freeze_panes,
)

if TYPE_CHECKING:
    from odf.element import Element
    from odf.opendocument import OpenDocumentSpreadsheet

    from pandas._typing import (
        ExcelWriterIfSheetExists,
        FilePath,
        StorageOptions,
        WriteExcelBuffer,
    )

    from pandas.io.formats.excel import ExcelCell


class ODSWriter(ExcelWriter["OpenDocumentSpreadsheet"]):
    _engine = "odf"
    _supported_extensions = (".ods",)

    def __init__(  # pyright: ignore[reportInconsistentConstructor]
        self,
        path: FilePath | WriteExcelBuffer | ExcelWriter[Any],
        engine: str | None = None,
        date_format: str | None = None,
        datetime_format: str | None = None,
        mode: str = "w",
        storage_options: StorageOptions | None = None,
        if_sheet_exists: ExcelWriterIfSheetExists | None = None,
        engine_kwargs: dict[str, Any] | None = None,
        **kwargs: Any,
    ) -> None:
        from odf.opendocument import OpenDocumentSpreadsheet

        if mode == "a":
            raise ValueError("Append mode is not supported with odf!")

        engine_kwargs = combine_kwargs(engine_kwargs, kwargs)
        self._book = OpenDocumentSpreadsheet(**engine_kwargs)

        super().__init__(
            path,
            mode=mode,
            storage_options=storage_options,
            if_sheet_exists=if_sheet_exists,
            engine_kwargs=engine_kwargs,
        )

        self._style_dict: dict[str, str] = {}

    @property
    def book(self) -> OpenDocumentSpreadsheet:
        """
        Book instance of class odf.opendocument.OpenDocumentSpreadsheet.

        This attribute can be used to access engine-specific features.
        """
        return self._book

    @property
    def sheets(self) -> dict[str, Any]:
        """Mapping of sheet names to sheet objects."""
        from odf.table import Table

        result = {
            sheet.getAttribute("name"): sheet
            for sheet in self.book.getElementsByType(Table)
        }
        return result

    def _save(self) -> None:
        """
        Save workbook to disk.
        """
        for sheet in self.sheets.values():
            self.book.spreadsheet.addElement(sheet)
        self.book.save(self._handles.handle)

    def _write_cells(
        self,
        cells: list[ExcelCell],
        sheet_name: str | None = None,
        startrow: int = 0,
        startcol: int = 0,
        freeze_panes: tuple[int, int] | None = None,
        autofilter_range: str | None = None,
    ) -> None:
        """
        Write the frame cells using odf
        """

        if autofilter_range:
            raise ValueError("Autofilter is not supported with odf!")

        from odf.table import (
            Table,
            TableCell,
            TableRow,
        )
        from odf.text import (
            LineBreak,
            P,
        )

        sheet_name = self._get_sheet_name(sheet_name)
        assert sheet_name is not None

        if sheet_name in self.sheets:
            wks = self.sheets[sheet_name]
        else:
            wks = Table(name=sheet_name)
            self.book.spreadsheet.addElement(wks)

        rows = wks.getElementsByType(TableRow)
        existing_rows = len(rows)
        startrow = max(operator.index(startrow), 0)
        startcol = max(operator.index(startcol), 0)
        cells = sorted(cells, key=lambda cell: (cell.row, cell.col))
        if rows:
            self._check_merge_overlap(rows, cells, startrow, startcol)

        if validate_freeze_panes(freeze_panes):
            self._create_freeze_panes(sheet_name, freeze_panes)

        for cell in cells:
            row_idx = startrow + cell.row
            col_idx = startcol + cell.col
            while len(rows) <= row_idx:
                rows.append(TableRow())

            row = rows[row_idx]
            while len(row.childNodes) < col_idx:
                row.addElement(TableCell())

            pvalue, tc = self._make_table_cell(cell)
            if col_idx == len(row.childNodes):
                row.addElement(tc)
            else:
                existing = row.childNodes[col_idx]
                self._clear_cell_value(existing)
                existing.attributes.update(tc.attributes)
                tc = existing

            # The formatter emits only the top-left cell of a merged range.
            if cell.mergestart is not None and cell.mergeend is not None:
                for r in rows[row_idx : startrow + cell.mergestart + 1]:
                    for covered in r.childNodes[col_idx : startcol + cell.mergeend + 1]:
                        if covered is not tc:
                            self._clear_cell_value(covered, covered=True)

            if isinstance(pvalue, str) and "\n" in pvalue:
                # GH#55728: a newline inside the paragraph text is collapsed to
                # a space by ODF consumers, so each line break is written as a
                # <text:line-break/> element instead.
                lines = pvalue.split("\n")
                p = P(text=lines[0])
                for line in lines[1:]:
                    p.addElement(LineBreak())
                    p.addText(line)
            else:
                p = P(text=pvalue)
            tc.addElement(p)

        for row in rows[existing_rows:]:
            wks.addElement(row)

    @staticmethod
    def _check_merge_overlap(
        rows: list[Element], cells: list[ExcelCell], startrow: int, startcol: int
    ) -> None:
        from odf.namespaces import TABLENS

        incoming = {}
        for cell in cells:
            if cell.mergestart is not None and cell.mergeend is not None:
                for pos in product(
                    range(startrow + cell.row, startrow + cell.mergestart + 1),
                    range(startcol + cell.col, startcol + cell.mergeend + 1),
                ):
                    incoming[pos] = cell

        if not incoming:
            return

        # An existing merge must be left intact or covered by one new merge.
        for i, row in enumerate(rows):
            for j, existing in enumerate(row.childNodes):
                attrs = existing.attributes
                if (TABLENS, "number-rows-spanned") not in attrs:
                    continue
                height = int(attrs[TABLENS, "number-rows-spanned"])
                width = int(attrs[TABLENS, "number-columns-spanned"])
                anchor = incoming.get((i, j))
                for pos in product(range(i, i + height), range(j, j + width)):
                    if incoming.get(pos) is not anchor:
                        raise ValueError("Cannot partially overlap merged cells in ODS")

    @staticmethod
    def _clear_cell_value(cell: Element, *, covered: bool = False) -> None:
        from odf.namespaces import OFFICENS

        # Keep styles and any merge anchored at the cell being updated.
        for namespace, name in list(cell.attributes):
            if namespace == OFFICENS or (
                covered and name in {"number-rows-spanned", "number-columns-spanned"}
            ):
                cell.removeAttrNS(namespace, name)
        for child in list(cell.childNodes):
            cell.removeChild(child)

    def _make_table_cell_attributes(self, cell: ExcelCell) -> dict[str, int | str]:
        """Convert cell attributes to OpenDocument attributes

        Parameters
        ----------
        cell : ExcelCell
            Spreadsheet cell data

        Returns
        -------
        attributes : Dict[str, Union[int, str]]
            Dictionary with attributes and attribute values
        """
        attributes: dict[str, int | str] = {}
        style_name = self._process_style(cell.style)
        if style_name is not None:
            attributes["stylename"] = style_name
        if cell.mergestart is not None and cell.mergeend is not None:
            attributes["numberrowsspanned"] = cell.mergestart - cell.row + 1
            attributes["numbercolumnsspanned"] = cell.mergeend - cell.col + 1
        return attributes

    def _make_table_cell(self, cell: ExcelCell) -> tuple[object, Any]:
        """Convert cell data to an OpenDocument spreadsheet cell

        Parameters
        ----------
        cell : ExcelCell
            Spreadsheet cell data

        Returns
        -------
        pvalue, cell : Tuple[str, TableCell]
            Display value, Cell value
        """
        from odf.table import TableCell

        attributes = self._make_table_cell_attributes(cell)
        val, fmt = self._value_with_fmt(cell.val)
        pvalue = value = val
        if isinstance(val, bool):
            value = str(val).lower()
            pvalue = str(val).upper()
            return (
                pvalue,
                TableCell(
                    valuetype="boolean",
                    booleanvalue=value,
                    attributes=attributes,
                ),
            )
        elif isinstance(val, datetime.datetime):
            # Fast formatting
            value = val.isoformat()
            # Slow but locale-dependent
            pvalue = val.strftime("%c")
            return (
                pvalue,
                TableCell(valuetype="date", datevalue=value, attributes=attributes),
            )
        elif isinstance(val, datetime.date):
            # Fast formatting
            value = f"{val.year}-{val.month:02d}-{val.day:02d}"
            # Slow but locale-dependent
            pvalue = val.strftime("%x")
            return (
                pvalue,
                TableCell(valuetype="date", datevalue=value, attributes=attributes),
            )
        elif isinstance(val, str):
            return (
                pvalue,
                TableCell(
                    valuetype="string",
                    stringvalue=value,
                    attributes=attributes,
                ),
            )
        else:
            return (
                pvalue,
                TableCell(
                    valuetype="float",
                    value=value,
                    attributes=attributes,
                ),
            )

    @overload
    def _process_style(self, style: dict[str, Any]) -> str: ...

    @overload
    def _process_style(self, style: None) -> None: ...

    def _process_style(self, style: dict[str, Any] | None) -> str | None:
        """Convert a style dictionary to an OpenDocument style sheet

        Parameters
        ----------
        style : Dict
            Style dictionary

        Returns
        -------
        style_key : str
            Unique style key for later reference in sheet
        """
        from odf.style import (
            ParagraphProperties,
            Style,
            TableCellProperties,
            TextProperties,
        )

        if style is None:
            return None
        style_key = json.dumps(style)
        if style_key in self._style_dict:
            return self._style_dict[style_key]
        name = f"pd{len(self._style_dict) + 1}"
        self._style_dict[style_key] = name
        odf_style = Style(name=name, family="table-cell")
        if "font" in style:
            font = style["font"]
            if font.get("bold", False):
                odf_style.addElement(TextProperties(fontweight="bold"))
        if "borders" in style:
            borders = style["borders"]
            for side, thickness in borders.items():
                thickness_translation = {"thin": "0.75pt solid #000000"}
                odf_style.addElement(
                    TableCellProperties(
                        attributes={f"border{side}": thickness_translation[thickness]}
                    )
                )
        if "alignment" in style:
            alignment = style["alignment"]
            horizontal = alignment.get("horizontal")
            if horizontal:
                odf_style.addElement(ParagraphProperties(textalign=horizontal))
            vertical = alignment.get("vertical")
            if vertical:
                odf_style.addElement(TableCellProperties(verticalalign=vertical))
        self.book.styles.addElement(odf_style)
        return name

    def _create_freeze_panes(
        self, sheet_name: str, freeze_panes: tuple[int, int]
    ) -> None:
        """
        Create freeze panes in the sheet.

        Parameters
        ----------
        sheet_name : str
            Name of the spreadsheet
        freeze_panes : tuple of (int, int)
            Freeze pane location x and y
        """
        from odf.config import (
            ConfigItem,
            ConfigItemMapEntry,
            ConfigItemMapIndexed,
            ConfigItemMapNamed,
            ConfigItemSet,
        )

        config_item_set = ConfigItemSet(name="ooo:view-settings")
        self.book.settings.addElement(config_item_set)

        config_item_map_indexed = ConfigItemMapIndexed(name="Views")
        config_item_set.addElement(config_item_map_indexed)

        config_item_map_entry = ConfigItemMapEntry()
        config_item_map_indexed.addElement(config_item_map_entry)

        config_item_map_named = ConfigItemMapNamed(name="Tables")
        config_item_map_entry.addElement(config_item_map_named)

        config_item_map_entry = ConfigItemMapEntry(name=sheet_name)
        config_item_map_named.addElement(config_item_map_entry)

        config_item_map_entry.addElement(
            ConfigItem(name="HorizontalSplitMode", type="short", text="2")
        )
        config_item_map_entry.addElement(
            ConfigItem(name="VerticalSplitMode", type="short", text="2")
        )
        config_item_map_entry.addElement(
            ConfigItem(
                name="HorizontalSplitPosition", type="int", text=str(freeze_panes[0])
            )
        )
        config_item_map_entry.addElement(
            ConfigItem(
                name="VerticalSplitPosition", type="int", text=str(freeze_panes[1])
            )
        )
        config_item_map_entry.addElement(
            ConfigItem(name="PositionRight", type="int", text=str(freeze_panes[0]))
        )
        config_item_map_entry.addElement(
            ConfigItem(name="PositionBottom", type="int", text=str(freeze_panes[1]))
        )
