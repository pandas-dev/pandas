.. _10min_tut_09_timeseries:

{{ header }}

.. ipython:: python

    import pandas as pd
    import matplotlib.pyplot as plt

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
                    <span class="badge bg-secondary">Air quality data</span>
                </div>
                <div class="collapse" id="collapsedata">
                    <div class="card-body">
                        <p class="card-text">

This tutorial uses air quality data from `OpenAQ <https://openaq.org>`__,
downloaded with the `py-openaq <http://dhhagan.github.io/py-openaq/index.html>`__
package. The ``air_quality_no2_long.csv`` file contains :math:`NO_2`
measurements from stations *FR04014* (Paris), *BETR801* (Antwerp), and
*London Westminster* (London).

.. raw:: html

                        </p>
                    <a href="https://github.com/pandas-dev/pandas/tree/main/doc/data/air_quality_no2_long.csv" class="btn btn-dark btn-sm">To raw data</a>
                </div>
            </div>

.. ipython:: python

    air_quality = pd.read_csv("data/air_quality_no2_long.csv")
    air_quality = air_quality.rename(columns={"date.utc": "datetime"})
    air_quality.head()

.. ipython:: python

    air_quality.city.unique()

.. raw:: html

        </li>
    </ul>
    </div>

How to handle time series data with ease
----------------------------------------

.. _10min_tut_09_timeseries.properties:

Using pandas datetime properties
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to work with the dates in the ``datetime`` column as datetime objects,
not plain text.

.. ipython:: python

    air_quality["datetime"] = pd.to_datetime(air_quality["datetime"])
    air_quality["datetime"]

The ``datetime`` values start as strings, so you can't use them for date
operations such as extracting the year or day of the week. The
``to_datetime`` function converts them to datetime objects
(``datetime64[us, UTC]``). pandas calls these objects
:class:`pandas.Timestamp`; they are similar to Python's ``datetime.datetime``.

.. raw:: html

        </li>
    </ul>

.. note::
    Many data sets store dates in a column. You can convert that column to
    timestamps while reading the file. With :func:`pandas.read_csv`, pass a
    list of column names to the ``parse_dates`` parameter:

    ::

        pd.read_csv("../data/air_quality_no2_long.csv", parse_dates=["date.utc"])

Why are :class:`pandas.Timestamp` objects useful? Here are some examples.

   What are the start and end dates of the time series?

.. ipython:: python

    air_quality["datetime"].min(), air_quality["datetime"].max()

You can compare and do arithmetic with :class:`pandas.Timestamp` objects.
For example, subtract them to get the length of the time series:

.. ipython:: python

    air_quality["datetime"].max() - air_quality["datetime"].min()

The result is a :class:`pandas.Timedelta` object, which represents a
duration. It is similar to ``datetime.timedelta`` in Python's standard
library.

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For the time concepts pandas supports, see :ref:`time related concepts <timeseries.overview>`.

.. raw:: html

    </div>

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to add a column with the month of each measurement.

.. ipython:: python

    air_quality["month"] = air_quality["datetime"].dt.month
    air_quality.head()

``Timestamp`` objects have many time-related properties, such as
``month``, ``year``, and ``quarter``. Use the ``dt`` accessor to get
them.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For a list of date properties, see the
:ref:`time and date components table <timeseries.components>`. For more about the ``dt`` accessor,
see :ref:`dt accessor <basics.dt_accessors>`.

.. raw:: html

    </div>

.. raw:: html

    <ul class="task-bullet">
        <li>

What is the average :math:`NO_2` concentration for each day of the week for each of the measurement locations?

.. ipython:: python

    air_quality.groupby(
        [air_quality["datetime"].dt.day_of_week, "location"])["value"].mean()

This uses the split-apply-combine pattern of ``groupby`` from the
:ref:`tutorial on calculating statistics <10min_tut_06_stats>`. Here, we
calculate the mean :math:`NO_2` **for each weekday** and **for each
location**. To group by weekday, use the ``day_of_week`` property
(Monday=0, Sunday=6) through the ``dt`` accessor. Grouping by both
weekday and location calculates the mean for each combination.

.. danger::
    These examples use a very short time series, so the results don't
    represent long-term patterns.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <ul class="task-bullet">
        <li>

Plot the typical daily :math:`NO_2` pattern across all stations. In other words, what is the average value for each hour of the day?

.. ipython:: python

    fig, axs = plt.subplots(figsize=(12, 4))
    air_quality.groupby(air_quality["datetime"].dt.hour)["value"].mean().plot(
        kind='bar', rot=0, ax=axs
    )
    plt.xlabel("Hour of the day");  # custom x label using Matplotlib
    @savefig 09_bar_chart.svg
    plt.ylabel("$NO_2 (µg/m^3)$");

As in the previous example, use split-apply-combine to calculate the mean
:math:`NO_2` **for each hour of the day**. This time, group by the
``hour`` property through the ``dt`` accessor.

.. raw:: html

        </li>
    </ul>

Datetime as index
~~~~~~~~~~~~~~~~~

The :ref:`tutorial on reshaping <10min_tut_07_reshape>` used
:meth:`~pandas.pivot` to put each location in its own column:

.. ipython:: python

    no_2 = air_quality.pivot(index="datetime", columns="location", values="value")
    no_2.head()

.. note::
    Pivoting made the dates the index of the table. To make any column
    the index, use ``set_index``.

A datetime index (``DatetimeIndex``) has useful features. For example,
you can get date properties from the index directly, without the ``dt``
accessor:

.. ipython:: python

    no_2.index.year, no_2.index.day_of_week

It also makes it easy to select time periods, and plots use a time
scale on the x-axis.

.. raw:: html

    <ul class="task-bullet">
        <li>

Plot the :math:`NO_2` values at each station from May 20th through the end of May 21st.

.. ipython:: python
    :okwarning:

    @savefig 09_time_section.svg
    no_2["2019-05-20":"2019-05-21"].plot();

To select a time period from a ``DatetimeIndex``, use **strings that pandas can read as dates**.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about ``DatetimeIndex`` and selecting with strings, see :ref:`time series indexing <timeseries.datetimeindex>`.

.. raw:: html

    </div>

Resample a time series to another frequency
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. raw:: html

    <ul class="task-bullet">
        <li>

Convert the hourly values to the monthly maximum at each station.

.. ipython:: python

    monthly_max = no_2.resample("MS").max()
    monthly_max

With a datetime index, you can :meth:`~Series.resample` a time series to
another frequency, such as from every second to every 5 minutes.

.. raw:: html

        </li>
    </ul>

The :meth:`~Series.resample` method is similar to a groupby operation:

-  It groups by time, using a string such as ``MS`` or ``5h`` for the
   new frequency.
-  It needs an aggregation function, such as ``mean`` or ``max``.

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

An overview of the aliases used to define time series frequencies is given in the :ref:`offset aliases overview table <timeseries.offset_aliases>`.

.. raw:: html

    </div>

If the time series has a frequency, the ``freq`` attribute shows it:

.. ipython:: python

    monthly_max.index.freq

.. raw:: html

    <ul class="task-bullet">
        <li>

Plot the daily mean :math:`NO_2` value at each station.

.. ipython:: python
    :okwarning:

    @savefig 09_resample_mean.svg
    no_2.resample("D").mean().plot(style="-o", figsize=(10, 5));

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about resampling, see :ref:`resampling <timeseries.resampling>`.

.. raw:: html

    </div>

.. raw:: html

    <div class="shadow gs-callout gs-callout-remember">
        <h4>REMEMBER</h4>

-  Convert date strings to datetime objects with ``to_datetime`` or
   when reading a file.
-  pandas datetime objects support arithmetic, comparisons, and date
   properties through the ``dt`` accessor.
-  A ``DatetimeIndex`` has these date properties and makes it easy to
   select time periods.
-  ``resample`` changes the frequency of a time series.

.. raw:: html

   </div>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For a full overview, see :ref:`time series and date functionality <timeseries>`.

.. raw:: html

   </div>
