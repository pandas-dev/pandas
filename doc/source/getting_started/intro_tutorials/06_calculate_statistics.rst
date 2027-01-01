.. _10min_tut_06_stats:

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

How to calculate summary statistics
-----------------------------------

Aggregating statistics
~~~~~~~~~~~~~~~~~~~~~~

.. image:: ../../_static/schemas/06_aggregate.svg
   :alt: Diagram showing an aggregate statistic calculated across a table column
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

What is the average age of the Titanic passengers?

.. ipython:: python

    titanic["Age"].mean()

.. raw:: html

        </li>
    </ul>

Different statistics are available and can be applied to columns with
numerical data. Operations in general exclude missing data and operate
across rows by default.

.. image:: ../../_static/schemas/06_reduction.svg
   :alt: Diagram showing statistics reduced across rows for each selected column
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

What is the median age and ticket fare price of the Titanic passengers?

.. ipython:: python

    titanic[["Age", "Fare"]].median()

When you select multiple columns, pandas returns a ``DataFrame`` and calculates
the statistic separately for each numeric column. See the
:ref:`subset data tutorial <10min_tut_03_subset>` for more about selecting
columns.

.. raw:: html

        </li>
    </ul>

You can calculate statistics for several columns at once. For example, use
``describe`` from the :ref:`first tutorial <10min_tut_01_tableoriented>`:

.. ipython:: python

    titanic[["Age", "Fare"]].describe()

To choose which statistics to calculate for each column, use
:func:`DataFrame.agg`:

.. ipython:: python

    titanic.agg(
        {
            "Age": ["min", "max", "median", "skew"],
            "Fare": ["min", "max", "median", "mean"],
        }
    )

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more, see :ref:`descriptive statistics <basics.stats>`.

.. raw:: html

   </div>


Aggregating statistics grouped by category
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: ../../_static/schemas/06_groupby.svg
   :alt: Diagram showing data split into groups, summarized, and combined
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

What is the average age for male versus female Titanic passengers?

.. ipython:: python

    titanic[["Sex", "Age"]].groupby("Sex").mean()

First, select the ``Sex`` and ``Age`` columns. Then use
:meth:`~DataFrame.groupby` to group the rows by ``Sex`` and calculate the
average age in each group.

.. raw:: html

        </li>
    </ul>

Calculating a statistic, such as the mean age, *for each category in a
column*, such as male and female in ``Sex``, is common. The ``groupby``
method does this. It follows the *split-apply-combine* pattern:

-  **Split** the data into groups
-  **Apply** a function to each group independently
-  **Combine** the results into a data structure

The apply and combine steps are typically done together in pandas.

The previous example selected two columns first. Without that selection,
pass ``numeric_only=True`` to calculate the mean of every numeric column:

.. ipython:: python

    titanic.groupby("Sex").mean(numeric_only=True)

The average ``Pclass`` isn't meaningful. To get only the average age
for each sex, select the column from the grouped data with square
brackets ``[]``:

.. ipython:: python

    titanic.groupby("Sex")["Age"].mean()

.. image:: ../../_static/schemas/06_groupby_select_detail.svg
   :alt: Diagram showing a column selected from a groupby result
   :align: center

.. note::
    The ``Pclass`` column contains numbers, but they represent 3
    categories: ‘1’, ‘2’, and ‘3’. Statistics on these numbers aren't
    meaningful. pandas has a ``Categorical`` data type for this kind of
    data; see :ref:`categorical`.

.. raw:: html

    <ul class="task-bullet">
        <li>

What is the mean ticket fare price for each of the sex and cabin class combinations?

.. ipython:: python

    titanic.groupby(["Sex", "Pclass"])["Fare"].mean()

To group by several columns at once, pass a list of column names to
:meth:`~DataFrame.groupby`.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For a full description of split-apply-combine, see :ref:`groupby operations <groupby>`.

.. raw:: html

   </div>

Count number of records by category
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: ../../_static/schemas/06_valuecounts.svg
   :alt: Diagram showing counts of records for categories in a column
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

What is the number of passengers in each of the cabin classes?

.. ipython:: python

    titanic["Pclass"].value_counts()

The :meth:`~Series.value_counts` method counts the rows in each category
of a column.

.. raw:: html

        </li>
    </ul>

It is a shortcut for grouping and then counting the rows in each group:

.. ipython:: python

    titanic.groupby("Pclass")["Pclass"].count()

.. note::
    You can use either ``size`` or ``count`` with ``groupby``. ``size``
    counts all rows, including missing values. ``count`` skips missing
    values. In ``value_counts``, use the ``dropna`` argument to include or
    exclude missing values.

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about ``value_counts``, see :ref:`discretization <basics.discretization>`.

.. raw:: html

   </div>

.. raw:: html

    <div class="shadow gs-callout gs-callout-remember">
        <h4>REMEMBER</h4>

-  Aggregation statistics can be calculated on entire columns or rows.
-  ``groupby`` provides the power of the *split-apply-combine* pattern.
-  ``value_counts`` is a convenient shortcut to count the number of
   entries in each category of a variable.

.. raw:: html

   </div>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For a full description of split-apply-combine, see :ref:`groupby operations <groupby>`.

.. raw:: html

   </div>
