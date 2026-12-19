.. _10min_tut_05_columns:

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

.. include:: includes/air_quality_no2.rst

.. ipython:: python

    air_quality = pd.read_csv("data/air_quality_no2.csv", index_col=0, parse_dates=True)
    air_quality.head()

.. raw:: html

        </li>
    </ul>
    </div>

How to create new columns derived from existing columns
-------------------------------------------------------

.. image:: ../../_static/schemas/05_newcolumn_1.svg
   :alt: Diagram showing a column with values added to a table
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to express the :math:`NO_2` concentration of the station in London in mg/m\ :math:`^3`.

(*Assuming a temperature of 25 degrees Celsius and pressure of 1013
hPa, the conversion factor is 1.882.*)

.. ipython:: python

    air_quality["london_mg_per_cubic"] = air_quality["station_london"] * 1.882
    air_quality.head()

To create a new column, put the new column name in square brackets ``[]``
on the left side of the assignment.

.. raw:: html

        </li>
    </ul>

.. note::
    The calculation is **element-wise**: every value in the column is
    multiplied by 1.882 at once. You don't need a loop over the rows.

.. image:: ../../_static/schemas/05_newcolumn_2.svg
   :alt: Diagram showing a derived column added to a table
   :align: center

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to check the ratio of the values in Paris versus Antwerp and save the result in a new column.

.. ipython:: python

    air_quality["ratio_paris_antwerp"] = (
        air_quality["station_paris"] / air_quality["station_antwerp"]
    )
    air_quality.head()

This calculation is also element-wise: ``/`` divides the values in each
row.

.. raw:: html

        </li>
    </ul>

Other mathematical operators (``+``, ``-``, ``*``, ``/``, …) and comparison
operators (``<``, ``>``, ``==``, …) also work element-wise. The
:ref:`subset data tutorial <10min_tut_03_subset>` used comparisons to filter
rows.

For more complex calculations, use :meth:`~DataFrame.apply` to run a Python
function on the data.

.. raw:: html

    <ul class="task-bullet">
        <li>

I want to rename the data columns to the corresponding station identifiers used by `OpenAQ <https://openaq.org/>`__.

.. ipython:: python

    air_quality_renamed = air_quality.rename(
        columns={
            "station_antwerp": "BETR801",
            "station_paris": "FR04014",
            "station_london": "London Westminster",
        }
    )

.. ipython:: python

    air_quality_renamed.head()

The :meth:`~DataFrame.rename` method renames row or column labels. Pass a
dictionary that maps each current name to its new name.

.. raw:: html

        </li>
    </ul>

You can also pass a function instead of a fixed mapping. For example, this
converts the column names to lowercase:

.. ipython:: python

    air_quality_renamed = air_quality_renamed.rename(columns=str.lower)
    air_quality_renamed.head()

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about renaming row and column labels, see :ref:`renaming labels <basics.rename>`.

.. raw:: html

   </div>

.. raw:: html

    <div class="shadow gs-callout gs-callout-remember">
        <h4>REMEMBER</h4>

-  Create a new column by assigning to the new column name in ``[]``.
-  Operations are element-wise, so you don't need to loop over rows.
-  Use ``rename`` with a dictionary or function to rename row labels or
   column names.

.. raw:: html

   </div>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

See also :ref:`column addition and deletion <basics.dataframe.sel_add_del>`.

.. raw:: html

   </div>
