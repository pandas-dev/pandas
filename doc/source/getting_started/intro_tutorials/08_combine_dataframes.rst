.. _10min_tut_08_combine:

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
                <div data-bs-toggle="collapse" href="#collapsedata" role="button" aria-expanded="false" aria-controls="collapsedata">
                    <span class="badge bg-secondary">Air quality Nitrate data</span>
                </div>
                <div class="collapse" id="collapsedata">
                    <div class="card-body">
                        <p class="card-text">

This tutorial uses air quality data from `OpenAQ <https://openaq.org>`__,
downloaded with the `py-openaq <http://dhhagan.github.io/py-openaq/index.html>`__
package.

The ``air_quality_no2_long.csv`` file contains :math:`NO_2` measurements from
stations *FR04014* (Paris), *BETR801* (Antwerp), and *London Westminster*
(London).

.. raw:: html

                        </p>
                    <a href="https://github.com/pandas-dev/pandas/tree/main/doc/data/air_quality_no2_long.csv" class="btn btn-dark btn-sm">To raw data</a>
                </div>
            </div>

.. ipython:: python

    air_quality_no2 = pd.read_csv("data/air_quality_no2_long.csv",
                                  parse_dates=True)
    air_quality_no2 = air_quality_no2[["date.utc", "location",
                                       "parameter", "value"]]
    air_quality_no2.head()

.. raw:: html

        </li>
        <li class="list-group-item gs-data-list">
            <div data-bs-toggle="collapse" href="#collapsedata2" role="button" aria-expanded="false" aria-controls="collapsedata2">
                <span class="badge bg-secondary">Air quality Particulate matter data</span>
            </div>
            <div class="collapse" id="collapsedata2">
                <div class="card-body">
                    <p class="card-text">

This tutorial also uses air quality data about particulate matter smaller
than 2.5 micrometers (:math:`PM_{25}`) from `OpenAQ <https://openaq.org>`__,
downloaded with the `py-openaq <http://dhhagan.github.io/py-openaq/index.html>`__
package.

The ``air_quality_pm25_long.csv`` file contains :math:`PM_{25}`
measurements from stations *FR04014* (Paris), *BETR801* (Antwerp), and
*London Westminster* (London).

.. raw:: html

                    </p>
                <a href="https://github.com/pandas-dev/pandas/tree/main/doc/data/air_quality_pm25_long.csv" class="btn btn-dark btn-sm">To raw data</a>
            </div>
        </div>

.. ipython:: python

    air_quality_pm25 = pd.read_csv("data/air_quality_pm25_long.csv",
                                   parse_dates=True)
    air_quality_pm25 = air_quality_pm25[["date.utc", "location",
                                         "parameter", "value"]]
    air_quality_pm25.head()

.. raw:: html

        </li>
    </ul>
    </div>


How to combine data from multiple tables
----------------------------------------

Concatenating objects
~~~~~~~~~~~~~~~~~~~~~

.. image:: ../../_static/schemas/08_concat_row.svg
   :alt: Diagram showing two tables concatenated by rows
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to combine the :math:`NO_2` and :math:`PM_{25}` measurements, two tables with the same structure, into one table.

.. ipython:: python

    air_quality = pd.concat([air_quality_pm25, air_quality_no2], axis=0)
    air_quality.head()

Use :func:`~pandas.concat` to combine tables by rows or columns.

.. raw:: html

        </li>
    </ul>

By default, ``concat`` works along axis 0, so it stacks the rows of the
input tables. Compare the shapes of the original and combined tables to
check:

.. ipython:: python

    print('Shape of the ``air_quality_pm25`` table: ', air_quality_pm25.shape)
    print('Shape of the ``air_quality_no2`` table: ', air_quality_no2.shape)
    print('Shape of the resulting ``air_quality`` table: ', air_quality.shape)

The combined table has 3178 = 1110 + 2068 rows.

.. note::
    Many pandas methods use the **axis** argument to choose whether to work
    across rows or columns. In a ``DataFrame``, axis 0 runs down the rows and
    axis 1 runs across the columns. By default, concatenation and summary
    statistics work along axis 0, but you can choose axis 1 instead.

Sorting by date shows rows from both tables mixed together. The
``parameter`` column shows where each row came from: ``no2`` from
``air_quality_no2`` or ``pm25`` from ``air_quality_pm25``:

.. ipython:: python

    air_quality = air_quality.sort_values("date.utc")
    air_quality.head()

Here, the ``parameter`` column identifies the original table, but data
won't always have a column like that. Instead, you can pass the ``keys``
argument to ``concat``, which adds another level to the row index:

.. ipython:: python

    air_quality_ = pd.concat([air_quality_pm25, air_quality_no2], keys=["PM25", "NO2"])
    air_quality_.head()

.. note::
    An index with more than one level is called a *hierarchical index*
    or *MultiIndex*. It is an advanced feature for working with data that
    has more than two dimensions, and these tutorials don't cover it. For
    now, know that ``reset_index`` turns any level of an index into a
    column, for example ``air_quality.reset_index(level=0)``.

    .. raw:: html

        <div class="d-flex flex-row  gs-torefguide">
            <span class="badge badge-info">To user guide</span>

    To learn more, see :ref:`advanced indexing <advanced>`.

    .. raw:: html

        </div>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more ways to concatenate tables by rows or columns, including how
``concat`` combines the other axis (union or intersection), see
:ref:`object concatenation <merging.concat>`.

.. raw:: html

    </div>

Join tables using a common identifier
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: ../../_static/schemas/08_merge_left.svg
   :alt: Diagram showing a left merge of two tables
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

Add the station coordinates from the stations table to the matching rows of the measurements table.

.. warning::
    The station coordinates are in ``air_quality_stations.csv``,
    downloaded with the
    `py-openaq <http://dhhagan.github.io/py-openaq/index.html>`__ package.

.. ipython:: python

    stations_coord = pd.read_csv("data/air_quality_stations.csv")
    stations_coord.head()

.. note::
    The stations table lists more stations than the three in this
    example (FR04014, BETR801, and London Westminster). We only want to
    add coordinates for these three, each to its matching rows in
    ``air_quality``.

.. ipython:: python

    air_quality.head()

.. ipython:: python

    air_quality = pd.merge(air_quality, stations_coord, how="left", on="location")
    air_quality.head()

The :meth:`~pandas.merge` function adds the matching coordinates from
``stations_coord`` to each row of ``air_quality``. Both tables have a
``location`` column, which is used as the key to match rows. With a
``left`` join, only locations in the ``air_quality`` (left) table end up
in the result: FR04014, BETR801, and London Westminster. ``merge``
supports other join types, like those in databases.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <ul class="task-bullet">
        <li>

Add each parameter's full name and description from the parameters table to the measurements table.

.. warning::
    The parameter descriptions are in ``air_quality_parameters.csv``,
    downloaded with the
    `py-openaq <http://dhhagan.github.io/py-openaq/index.html>`__ package.

.. ipython:: python

    air_quality_parameters = pd.read_csv("data/air_quality_parameters.csv")
    air_quality_parameters.head()

.. ipython:: python

    air_quality = pd.merge(air_quality, air_quality_parameters,
                           how='left', left_on='parameter', right_on='id')
    air_quality.head()

Unlike the previous example, the tables don't share a column name.
Instead, the ``parameter`` column in ``air_quality`` and the ``id``
column in ``air_quality_parameters`` hold the same values. Use
``left_on`` and ``right_on``, instead of ``on``, to match them.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

pandas also supports inner, outer, and right joins.
For more about joining tables, see
:ref:`database style merging of tables <merging.join>` or the
:ref:`comparison with SQL<compare_with_sql.join>` page.

.. raw:: html

   </div>

.. raw:: html

    <div class="shadow gs-callout gs-callout-remember">
        <h4>REMEMBER</h4>

-  Use ``concat`` to combine tables by rows or columns.
-  Use ``merge`` to join tables, as in a database.

.. raw:: html

   </div>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For a full description, see :ref:`facilities to combine data tables <merging>`.

.. raw:: html

   </div>
