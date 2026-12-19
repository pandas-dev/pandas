.. _10min_tut_02_read_write:

{{ header }}

.. ipython:: python

    import pandas as pd

.. raw:: html

    <div class="card gs-data">
        <div class="card-header gs-data-header">
            <div class="gs-data-title">
                Data used for this tutorial:
            </div>
        </div>
        <ul class="list-group list-group-flush">
            <li class="list-group-item gs-data-list">

.. include:: includes/titanic.rst

.. raw:: html

            </li>
        </ul>
    </div>

How do I read and write tabular data?
=====================================

.. image:: ../../_static/schemas/02_io_readwrite.svg
   :alt: Diagram showing pandas reading and writing tabular data
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to analyze the Titanic passenger data, available as a CSV file.

.. ipython:: python

    titanic = pd.read_csv("data/titanic.csv")

pandas' :func:`read_csv` function reads a CSV file into a ``DataFrame``.
pandas can also read Excel, SQL, JSON, Parquet, and many other formats. Reader functions
start with ``read_``.

.. raw:: html

        </li>
    </ul>

After reading data, inspect it. By default, displaying a ``DataFrame`` shows
the first and last five rows:

.. ipython:: python

    titanic

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to see the first 8 rows of a pandas DataFrame.

.. ipython:: python

    titanic.head(8)

Use :meth:`~DataFrame.head` to display the first rows of a ``DataFrame``.
Pass the number of rows you want (8 in this example).

.. raw:: html

        </li>
    </ul>

.. note::

    To see the last rows instead, use :meth:`~DataFrame.tail`. For example,
    ``titanic.tail(10)`` returns the last 10 rows.

To see the data type pandas assigned to each column, check the ``dtypes``
attribute:

.. ipython:: python

    titanic.dtypes

The ``dtypes`` attribute lists each column's data type. This ``DataFrame``
contains integers (``int64``), floats (``float64``), and strings (``str``).

.. note::
    ``dtypes`` is an attribute, so it has no parentheses. Attributes describe
    a ``DataFrame`` or ``Series``; methods do something with it and use
    parentheses. See the :ref:`first tutorial <10min_tut_01_tableoriented>`.

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to read values without losing leading zeros.

Some values look like numbers but should be treated as text: phone numbers,
postal codes, product identifiers, etc. Arithmetic on these kinds of values
isn't meaningful, and leading zeros should be retained as part of each value.
Specify the column's type when reading the data, before numeric inference can
remove those zeros. For this small example, ``StringIO`` lets us read CSV text
as if it were a file:

.. ipython:: python

    from io import StringIO

    csv_data = StringIO(
        "product,product_id\n"
        "Notebook,02108\n"
        "Pencil,10001\n"
    )
    products = pd.read_csv(csv_data)
    products
    csv_data.seek(0)  # reset
    products = pd.read_csv(csv_data, dtype={"product_id": "string"})
    products

The ``dtype`` argument reads ``product_id`` as a string column, preserving
``02108``. Once leading zeros have been lost (through numeric conversion),
converting the result to strings cannot recover them, so make sure to do this
at read time.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <ul class="task-bullet">
        <li>

My colleague requested the Titanic data as a spreadsheet.

.. note::
    To use :func:`~pandas.to_excel` and :func:`~pandas.read_excel`, install
    an Excel library as described in the
    :ref:`install.excel_dependencies` installation section.

.. ipython:: python

    titanic.to_excel("titanic.xlsx", sheet_name="passengers", index=False)

``read_*`` functions load data into pandas, and ``to_*`` methods save it.
The :meth:`~DataFrame.to_excel` method saves the data as an Excel file. Here,
the sheet is named *passengers* instead of the default *Sheet1*, and
``index=False`` leaves the row labels out of the spreadsheet.

.. raw:: html

        </li>
    </ul>

The matching function, :func:`~pandas.read_excel`, loads the data back
into a ``DataFrame``:

.. ipython:: python

    titanic = pd.read_excel("titanic.xlsx", sheet_name="passengers", engine="openpyxl")

.. ipython:: python

    titanic.head()

.. ipython:: python
   :suppress:

   import os

   os.remove("titanic.xlsx")

.. raw:: html

    <ul class="task-bullet">
        <li>

I’m interested in a technical summary of a ``DataFrame``

.. ipython:: python

    titanic.info()


The :meth:`~DataFrame.info` method gives a technical summary of a
``DataFrame``. The output shows that:

-  It is a :class:`DataFrame`.
-  There are 891 entries, or rows.
-  Each row has a label (the ``index``) from 0 to 890.
-  The table has 12 columns. Most columns have a value in all 891 rows
   (``non-null``). Some columns have missing values, so they have fewer
   than 891 ``non-null`` values.
-  The columns ``Name``, ``Sex``, ``Ticket``, ``Cabin``, and ``Embarked``
   contain text (``str``). The other columns contain numbers: whole
   numbers (``int64``) or decimals (``float64``).
-  The ``dtypes`` line counts how many columns have each data type.
-  The last line shows about how much memory the ``DataFrame`` uses.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <div class="shadow gs-callout gs-callout-remember">
        <h4>REMEMBER</h4>

-  ``read_*`` functions load data into pandas from many file formats and
   data sources.
-  ``to_*`` methods save data from pandas.
-  The ``head``, ``tail``, and ``info`` methods and the ``dtypes``
   attribute are useful for a first look at the data.

.. raw:: html

    </div>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For all the ways to read and write data, see :ref:`reader and writer functions <io>`.

.. raw:: html

    </div>
