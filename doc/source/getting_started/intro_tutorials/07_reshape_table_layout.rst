.. _10min_tut_07_reshape:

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
        <li class="list-group-item gs-data-list">
            <div data-bs-toggle="collapse" href="#collapsedata2" role="button" aria-expanded="false" aria-controls="collapsedata2">
                <span class="badge bg-secondary">Air quality data</span>
            </div>
            <div class="collapse" id="collapsedata2">
                <div class="card-body">
                    <p class="card-text">

This tutorial uses air quality data from `OpenAQ <https://openaq.org>`__,
downloaded with the `py-openaq <http://dhhagan.github.io/py-openaq/index.html>`__
package. The ``air_quality_long.csv`` file contains :math:`NO_2` and
:math:`PM_{25}` measurements from stations in Paris, Antwerp, and London.

The data set has these columns:

-  city: city where the sensor is used, either Paris, Antwerp or London
-  country: country where the sensor is used, either FR, BE or GB
-  location: the id of the sensor, either *FR04014*, *BETR801* or
   *London Westminster*
-  parameter: what the sensor measures, either :math:`NO_2` or
   :math:`PM_{25}` (particulate matter smaller than 2.5 micrometers)
-  value: the measured value
-  unit: the unit of the measured value, in this case ‘µg/m³’

The ``date.utc`` column, the time of each measurement, is the index of the
``DataFrame``.

.. note::
    The data uses *long format*: each observation has its own row, and each
    variable has its own column. This is also known as the `tidy data
    format <https://www.jstatsoft.org/article/view/v059i10>`__.

.. raw:: html

                    </p>
                <a href="https://github.com/pandas-dev/pandas/tree/main/doc/data/air_quality_long.csv" class="btn btn-dark btn-sm">To raw data</a>
            </div>
        </div>

.. ipython:: python

    air_quality = pd.read_csv(
        "data/air_quality_long.csv", index_col="date.utc", parse_dates=True
    )
    air_quality.head()

.. raw:: html

            </li>
        </ul>
    </div>

How to reshape the layout of tables
-----------------------------------

Sort table rows
~~~~~~~~~~~~~~~

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to sort the Titanic data by passenger age.

.. ipython:: python

    titanic.sort_values(by="Age").head()

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to sort the Titanic data by cabin class and age, in descending order.

.. ipython:: python

    titanic.sort_values(by=['Pclass', 'Age'], ascending=False).head()

:meth:`DataFrame.sort_values` sorts the rows by the given columns. The index
labels stay with their rows.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about sorting tables, see :ref:`sorting data <basics.sorting>`.

.. raw:: html

   </div>

Long to wide table format
~~~~~~~~~~~~~~~~~~~~~~~~~

This example uses a small part of the air quality data: the first two
:math:`NO_2` measurements from each location. This subset is called
``no2_subset``.

.. ipython:: python

    # filter for no2 data only
    no2 = air_quality[air_quality["parameter"] == "no2"]

.. ipython:: python

    # use 2 measurements (head) for each location (groupby)
    no2_subset = no2.sort_index().groupby(["location"]).head(2)
    no2_subset

.. image:: ../../_static/schemas/07_pivot.svg
   :alt: Diagram showing values pivoted from rows into columns
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I want the values for the three stations as separate columns next to each other.

.. ipython:: python

    no2_subset.pivot(columns="location", values="value")

The :meth:`~pandas.pivot` function only rearranges the data. Each
combination of index and column can have at most one value.

.. raw:: html

        </li>
    </ul>

pandas plots each column as a separate line (see the :ref:`plotting tutorial <10min_tut_04_plotting>`).
So, converting from *long* to *wide* format lets you plot each station's
time series together:

.. ipython:: python

    no2.head()

.. ipython:: python

    @savefig 7_reshape_columns.svg
    no2.pivot(columns="location", values="value").plot()

.. note::
    If you don't pass the ``index`` parameter, pandas uses the existing
    index (row labels).

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about :meth:`~DataFrame.pivot`, see :ref:`pivoting DataFrame objects <reshaping.reshaping>`.

.. raw:: html

   </div>

Pivot table
~~~~~~~~~~~

.. image:: ../../_static/schemas/07_pivot_table.svg
   :alt: Diagram showing a pivot table with grouped rows and columns
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I want the mean concentrations for :math:`NO_2` and :math:`PM_{2.5}` in each of the stations in table form.

.. ipython:: python

    air_quality.pivot_table(
        values="value", index="location", columns="parameter", aggfunc="mean"
    )

:meth:`~DataFrame.pivot` only rearranges the data. When several values
need to be combined (here, the values from different times), use
:meth:`~DataFrame.pivot_table` with an aggregation function, such as
``mean``.

.. raw:: html

        </li>
    </ul>

Pivot tables are common in spreadsheet software. To add row and column
totals, set the ``margins`` parameter to ``True``:

.. ipython:: python

    air_quality.pivot_table(
        values="value",
        index="location",
        columns="parameter",
        aggfunc="mean",
        margins=True,
    )

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about :meth:`~DataFrame.pivot_table`, see :ref:`pivot tables <reshaping.pivot>`.

.. raw:: html

   </div>

.. note::
    :meth:`~DataFrame.pivot_table` is closely related to
    :meth:`~DataFrame.groupby`. You can get the same result by grouping by
    ``parameter`` and ``location``:

    ::

        air_quality.groupby(["parameter", "location"])[["value"]].mean()

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

.. raw:: html

   </div>

Wide to long format
~~~~~~~~~~~~~~~~~~~

Start from the wide table created in the previous section. Use
:meth:`~DataFrame.reset_index` to turn the dates back into a column and
add a default index.

.. ipython:: python

    no2_pivoted = no2.pivot(columns="location", values="value").reset_index()
    no2_pivoted.head()

.. image:: ../../_static/schemas/07_melt.svg
   :alt: Diagram showing a wide table reshaped into long format
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to collect all air quality :math:`NO_2` measurements in a single column (long format).

.. ipython:: python

    no_2 = no2_pivoted.melt(id_vars="date.utc")
    no_2.head()

The :func:`pandas.melt` method converts a table from wide to long format.
The column names become values in a new column.

.. raw:: html

        </li>
    </ul>

This is the shortest way to use :func:`pandas.melt`. It *melts* every
column not listed in ``id_vars`` into two columns: one with the original
column names and one with their values. By default, the values column is
named ``value``.

You can also pass more parameters to :func:`pandas.melt`:

.. ipython:: python

    no_2 = no2_pivoted.melt(
        id_vars="date.utc",
        value_vars=["BETR801", "FR04014", "London Westminster"],
        value_name="NO_2",
        var_name="id_location",
    )
    no_2.head()

These parameters do the following:

-  ``value_vars`` chooses which columns to *melt* together.
-  ``value_name`` names the values column, instead of the default
   ``value``.
-  ``var_name`` names the column that holds the original column names.
   Otherwise, pandas uses the index name or ``variable``.

``value_name`` and ``var_name`` only name the two new columns.
``id_vars`` and ``value_vars`` choose which columns to melt.

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about :func:`pandas.melt`, see :ref:`reshaping by melt <reshaping.melt>`.

.. raw:: html

   </div>

.. raw:: html

    <div class="shadow gs-callout gs-callout-remember">
        <h4>REMEMBER</h4>

-  ``sort_values`` sorts by one or more columns.
-  ``pivot`` only rearranges data; ``pivot_table`` also aggregates it.
-  The reverse of ``pivot`` (long to wide format) is ``melt`` (wide to
   long format).

.. raw:: html

   </div>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For a full overview, see :ref:`reshaping and pivoting <reshaping>`.

.. raw:: html

   </div>
