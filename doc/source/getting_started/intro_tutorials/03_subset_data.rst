.. _10min_tut_03_subset:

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

.. ipython:: python

    titanic = pd.read_csv("data/titanic.csv")
    titanic.head()

.. raw:: html

            </li>
        </ul>
    </div>

How do I select a subset of a ``DataFrame``?
============================================

How do I select specific columns from a ``DataFrame``?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: ../../_static/schemas/03_subset_columns.svg
   :alt: Diagram showing selection of specific table columns
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I’m interested in the age of the Titanic passengers.

.. ipython:: python

    ages = titanic["Age"]
    ages.head()

Select one column by putting its name in square brackets ``[]``.

For more explanation, see `Brackets in Python and pandas <https://python-public-policy.afeld.me/en/columbia/brackets.html>`__.

.. raw:: html

        </li>
    </ul>

Each column in a :class:`DataFrame` is a :class:`Series`. As a single column is
selected, the returned object is a pandas :class:`Series`. We can verify this
by checking the type of the output:

.. ipython:: python

    type(titanic["Age"])

And have a look at the ``shape`` of the output:

.. ipython:: python

    titanic["Age"].shape

:attr:`DataFrame.shape` is an attribute that gives the number of rows and
columns as *(nrows, ncolumns)*. A ``Series`` has one dimension, so its
``shape`` contains only the number of rows. As with other attributes, do not
add parentheses; see the :ref:`reading and writing tutorial <10min_tut_02_read_write>`.

.. raw:: html

    <ul class="task-bullet">
        <li>

I’m interested in the age and sex of the Titanic passengers.

.. ipython:: python

    age_sex = titanic[["Age", "Sex"]]
    age_sex.head()

To select multiple columns, put a list of their names inside the selection
brackets ``[]``.

.. raw:: html

        </li>
    </ul>

.. note::
    The inner square brackets define a
    :ref:`Python list <python:tut-morelists>` of column names. The outer
    square brackets select data from the ``DataFrame``, as in the previous
    example.

The returned data type is a pandas DataFrame:

.. ipython:: python

    type(titanic[["Age", "Sex"]])

.. ipython:: python

    titanic[["Age", "Sex"]].shape

The selection returned a ``DataFrame`` with 891 rows and 2 columns. A
``DataFrame`` has two dimensions: rows and columns.

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For the basics of indexing, see :ref:`indexing and selecting data <indexing.basics>`.

.. raw:: html

    </div>

How do I filter specific rows from a ``DataFrame``?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: ../../_static/schemas/03_subset_rows.svg
   :alt: Diagram showing selection of specific table rows
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I’m interested in the passengers older than 35 years.

.. ipython:: python

    above_35 = titanic[titanic["Age"] > 35]
    above_35.head()

To select rows that meet a condition, put the condition inside the
selection brackets ``[]``.

.. raw:: html

        </li>
    </ul>

The condition ``titanic["Age"] > 35`` checks which rows have an ``Age``
greater than 35:

.. ipython:: python

    titanic["Age"] > 35

The result is a ``Series`` of ``True`` and ``False`` values, one for each
row of the original ``DataFrame``. Other comparisons, such as ``==``,
``!=``, ``<``, and ``<=``, work the same way. Put this ``Series`` inside the
selection brackets ``[]`` to keep only the rows where the value is ``True``.

The original Titanic ``DataFrame`` has 891 rows. To see how many rows meet
the condition, check the ``shape`` of ``above_35``:

.. ipython:: python

    above_35.shape

.. raw:: html

    <ul class="task-bullet">
        <li>

I’m interested in the Titanic passengers from cabin class 2 and 3.

.. ipython:: python

    class_23 = titanic[titanic["Pclass"].isin([2, 3])]
    class_23.head()

The :func:`~Series.isin` method returns ``True`` for each row whose value is
in the given list. Here, ``titanic["Pclass"].isin([2, 3])`` checks which rows
have a ``Pclass`` of 2 or 3. As with other conditions, put it inside the
selection brackets ``[]`` to filter the rows.

.. raw:: html

        </li>
    </ul>

This is the same as combining two conditions with the ``|`` (or) operator:

.. ipython:: python

    class_23 = titanic[(titanic["Pclass"] == 2) | (titanic["Pclass"] == 3)]
    class_23.head()

.. note::
    When combining conditions, put each one in parentheses ``()``. Use
    ``|`` for "or" and ``&`` for "and"; the Python keywords ``or`` and
    ``and`` don't work here.

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

See :ref:`boolean indexing <indexing.boolean>` and the :ref:`isin function <indexing.basics.indexing_isin>`.

.. raw:: html

    </div>

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to work with passenger data for which the age is known.

.. ipython:: python

    age_no_na = titanic[titanic["Age"].notna()]
    age_no_na.head()

The :meth:`~Series.notna` method returns ``True`` for each row whose value
is not missing. Put it inside the selection brackets ``[]`` to filter the
table.

.. raw:: html

        </li>
    </ul>

The first 5 rows look the same as before. To confirm that rows were removed,
check whether the shape changed:

.. ipython:: python

    age_no_na.shape

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more functions for missing values, see :ref:`handling missing data <missing_data>`.

.. raw:: html

    </div>

.. _10min_tut_03_subset.rows_and_columns:

How do I select specific rows and columns from a ``DataFrame``?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: ../../_static/schemas/03_subset_columns_rows.svg
   :alt: Diagram showing selection of specific rows and columns from a table
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I’m interested in the names of the passengers older than 35 years.

.. ipython:: python

    adult_names = titanic.loc[titanic["Age"] > 35, "Name"]
    adult_names.head()

To select rows and columns at the same time, brackets ``[]`` alone are not
enough. Put ``loc`` or ``iloc`` in front of the brackets. Inside the
brackets, the part before the comma selects rows, and the part after the
comma selects columns.

.. raw:: html

        </li>
    </ul>

Use ``loc`` to select by column names, row labels, or a condition. Before
and after the comma, you can use a single label, a list of labels, a slice
of labels, a condition, or a colon. A colon selects all rows or all columns.

.. raw:: html

    <ul class="task-bullet">
        <li>

I’m interested in rows 10 till 25 and columns 3 to 5.

.. ipython:: python

    titanic.iloc[9:25, 2:5]

Use ``iloc`` to select rows and columns by their position in the table.

.. raw:: html

        </li>
    </ul>

You can also assign new values to a selection made with ``loc`` or
``iloc``. For example, to set the first 3 values of the fourth column to
``anonymous``:

.. ipython:: python

    titanic.iloc[0:3, 3] = "anonymous"
    titanic.iloc[:5, 3]

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about ``loc`` and ``iloc``, see :ref:`different choices for indexing <indexing.choice>`.

.. raw:: html

    </div>

.. raw:: html

    <div class="shadow gs-callout gs-callout-remember">
        <h4>REMEMBER</h4>

-  When selecting subsets of data, square brackets ``[]`` are used.
-  Inside these square brackets, you can use a single column/row label, a list
   of column/row labels, a slice of labels, a conditional expression or
   a colon.
-  Use ``loc`` for label-based selection (using row/column names).
-  Use ``iloc`` for position-based selection (using table positions).
-  You can assign new values to a selection based on ``loc``/``iloc``.

.. raw:: html

    </div>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For a full overview, see :ref:`indexing and selecting data <indexing>`.

.. raw:: html

    </div>
