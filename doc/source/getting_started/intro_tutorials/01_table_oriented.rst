.. _10min_tut_01_tableoriented:

{{ header }}

What kind of data does pandas handle?
=====================================

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to start using pandas

.. ipython:: python

    import pandas as pd

Import pandas to use it. The standard alias is ``pd``, which is used
throughout the pandas documentation.

.. raw:: html

        </li>
    </ul>

pandas data table representation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: ../../_static/schemas/01_table_dataframe.svg
   :alt: Diagram of a DataFrame with labeled rows and columns
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to store Titanic passenger data. For each passenger, I know their name, age, and sex.

.. ipython:: python

    df = pd.DataFrame(
        {
            "Name": [
                "Braund, Mr. Owen Harris",
                "Allen, Mr. William Henry",
                "Bonnell, Miss Elizabeth",
            ],
            "Age": [22, 35, 58],
            "Sex": ["male", "male", "female"],
        }
    )
    df

Create a ``DataFrame`` to store tabular data. When you pass a dictionary of
lists, pandas uses the keys as column names and the list values as column data.

.. raw:: html

        </li>
    </ul>

A :class:`DataFrame` is a two-dimensional table. Its columns can hold different
types, such as text, integers, floating-point numbers, or categories. It is
similar to a spreadsheet, a SQL table, or R's ``data.frame``.

-  The columns are named ``Name``, ``Age``, and ``Sex``.
-  ``Name`` and ``Sex`` contain text; ``Age`` contains numbers.
-  The index labels each row. By default, this is a sequence of integers
   starting at 0.

In a spreadsheet, the same table would look like this:

.. image:: ../../_static/schemas/01_table_spreadsheet.png
   :alt: Comparison of a spreadsheet table with the equivalent pandas DataFrame
   :align: center

Each column in a ``DataFrame`` is a ``Series``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: ../../_static/schemas/01_table_series.svg
   :alt: Diagram of a Series shown as a single column of labeled values
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I’m only interested in the passengers’ ages.

.. ipython:: python

    df["Age"]

Selecting one column from a :class:`DataFrame` returns a :class:`Series`.
Use the column name in square brackets ``[]`` to select it.

.. raw:: html

        </li>
    </ul>

.. note::
    Selecting a column works like getting a value from a Python
    :ref:`dictionary <python:tut-dictionaries>` by its key.

You can create a ``Series`` from scratch as well:

.. ipython:: python

    ages = pd.Series([22, 35, 58], name="Age")
    ages

A ``Series`` represents one column, so it has no column labels. It does have
row labels.

Do something with a DataFrame or Series
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to know the maximum age of the passengers.

Select the ``Age`` column of the ``DataFrame`` and call ``max()``:

.. ipython:: python

    df["Age"].max()

Or to the ``Series``:

.. ipython:: python

    ages.max()

.. raw:: html

        </li>
    </ul>

Both ``DataFrame`` and ``Series`` provide methods for common tasks. Call a
method with parentheses ``()``, as in ``max()``.

.. raw:: html

    <ul class="task-bullet">
        <li>

I want basic statistics for the numeric columns of my table.

.. ipython:: python

    df.describe()

The :func:`~DataFrame.describe` method summarizes the numeric columns of a
``DataFrame``. By default, it skips text columns such as ``Name`` and ``Sex``.

.. raw:: html

        </li>
    </ul>

Many pandas operations, such as :func:`~DataFrame.describe`, return a
``DataFrame`` or a ``Series``.

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more options, see :ref:`aggregations with describe <basics.describe>`.

.. raw:: html

    </div>

.. note::
    This is just a starting point. Like a spreadsheet, pandas stores data
    as a table of rows and columns, and it supports the same kinds of
    calculations. The next tutorials show how.

.. raw:: html

    <div class="shadow gs-callout gs-callout-remember">
        <h4>REMEMBER</h4>

-  Import the package with ``import pandas as pd``
-  A table of data is stored as a pandas ``DataFrame``
-  Each column in a ``DataFrame`` is a ``Series``
-  Call methods on a ``DataFrame`` or ``Series`` to work with the data

.. raw:: html

    </div>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

A more extended explanation of ``DataFrame`` and ``Series`` is provided in the :ref:`introduction to data structures <dsintro>` page.

.. raw:: html

    </div>
