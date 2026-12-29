"""
sqlite3 backend for ``read_sql`` / ``to_sql`` (used without SQLAlchemy).
"""

from __future__ import annotations

from datetime import (
    date,
    datetime,
    time,
)
import re
from types import FunctionType
from typing import (
    TYPE_CHECKING,
)

from pandas.io.sql.base import get_unicode_name
from pandas.io.sql.dbapi2 import (
    DBAPI2Database,
    DBAPI2Table,
)

if TYPE_CHECKING:
    from collections.abc import (
        Mapping,
    )


# sqlite-specific sql strings and handler class
# dictionary used for readability purposes
_SQL_TYPES = {
    "string": "TEXT",
    "floating": "REAL",
    "integer": "INTEGER",
    "datetime": "TIMESTAMP",
    "date": "DATE",
    "time": "TIME",
    "boolean": "INTEGER",
}


def _get_valid_sqlite_name(name: object) -> str:
    # See https://stackoverflow.com/questions/6514274/how-do-you-escape-strings\
    # -for-sqlite-table-column-names-in-python
    # Ensure the string can be encoded as UTF-8.
    # Ensure the string does not include any NUL characters.
    # Replace all " with "".
    # Wrap the entire thing in double quotes.

    uname = get_unicode_name(name)
    if not len(uname):
        raise ValueError("Empty table or column name specified")

    nul_index = uname.find("\x00")
    if nul_index >= 0:
        raise ValueError("SQLite identifier cannot contain NULs")
    return '"' + uname.replace('"', '""') + '"'


class SQLiteTable(DBAPI2Table):
    """
    DBAPI2Table for sqlite3: registers the sqlite3 date/time adapters.
    """

    def __init__(self, *args, **kwargs) -> None:
        super().__init__(*args, **kwargs)

        self._register_date_adapters()

    def _register_date_adapters(self) -> None:
        # GH 8341
        # register an adapter callable for datetime.time object
        import sqlite3

        # this will transform time(12,34,56,789) into '12:34:56.000789'
        # (this is what sqlalchemy does)
        def _adapt_time(t) -> str:
            # This is faster than strftime
            return f"{t.hour:02d}:{t.minute:02d}:{t.second:02d}.{t.microsecond:06d}"

        def needs_registration(handler: object, default_name: str) -> bool:
            # GH 64337: only replace sqlite3's deprecated defaults on their
            # original keys. Applications may reuse them for other types.
            return handler is None or (
                type(handler) is FunctionType
                and handler.__globals__ is vars(sqlite3.dbapi2)
                and handler.__name__ == default_name
            )

        if (time, sqlite3.PrepareProtocol) not in sqlite3.adapters:
            sqlite3.register_adapter(time, _adapt_time)

        def register_date_type(typ: type[date], name: str) -> None:
            adapter = sqlite3.adapters.get((typ, sqlite3.PrepareProtocol))
            converter = sqlite3.converters.get(name)
            if needs_registration(adapter, f"adapt_{typ.__name__}"):
                sqlite3.register_adapter(typ, str)
            elif converter is None:
                # A custom adapter may store raw values, e.g. integer ordinals.
                return

            if not needs_registration(converter, f"convert_{name.lower()}"):
                return

            def convert(value: bytes) -> date:
                text = value.decode().strip()
                try:
                    return typ.fromisoformat(text)
                except ValueError:
                    # sqlite3 accepts space-padded and unpadded date fields.
                    if typ is date:
                        year, month, day = map(int, text.split("-"))
                        return date(year, month, day)

                    # Normalize the clock without losing fractions or offsets.
                    match = re.fullmatch(r"(.+?)[ T](\d+):(\d+)(?::(\d+))?(.*)", text)
                    if match is None:
                        raise
                    stamp, hour, minute, second, suffix = match.groups("0")
                    year, month, day = map(int, stamp.split("-"))
                    normalized = f"{int(hour):02d}:{int(minute):02d}:{int(second):02d}"
                    if suffix != ".":
                        # SQLite accepts lowercase z and spaces before the zone.
                        normalized += re.sub(r"^([.,]\d+)?\s+", r"\1", suffix.upper())
                    return datetime.combine(
                        date(year, month, day), time.fromisoformat(normalized)
                    )

            sqlite3.register_converter(name, convert)

        register_date_type(date, "DATE")
        register_date_type(datetime, "TIMESTAMP")


class SQLiteDatabase(DBAPI2Database):
    """
    DBAPI2Database for sqlite3 connections (fallback without SQLAlchemy).
    This should only be used internally.

    Parameters
    ----------
    con : sqlite connection object

    """

    _table_class = SQLiteTable

    def _driver_error(self) -> type[Exception]:
        from sqlite3 import Error

        return Error

    def _escape_identifier(self, name: object) -> str:
        return _get_valid_sqlite_name(name)

    def _placeholders(self, count: int) -> list[str]:
        return ["?"] * count

    def _sql_type_map(self) -> Mapping[str, str]:
        return _SQL_TYPES

    def has_table(self, name: str, schema: str | None = None) -> bool:
        wld = "?"
        query = f"""
        SELECT
            name
        FROM
            sqlite_master
        WHERE
            type IN ('table', 'view')
            AND name={wld};
        """

        return len(self.execute(query, [name]).fetchall()) > 0
