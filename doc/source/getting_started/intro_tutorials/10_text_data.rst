.. _10min_tut_10_text:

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

How to manipulate textual data
------------------------------

.. raw:: html

    <ul class="task-bullet">
        <li>

Make all name characters lowercase.

.. ipython:: python

    titanic["Name"].str.lower()

Select the ``Name`` column (see the :ref:`tutorial on selection of data
<10min_tut_03_subset>`), then use the ``str`` accessor and ``lower`` method.
pandas applies the method to each value in the column.

.. raw:: html

        </li>
    </ul>

Just as datetime data has the ``dt`` accessor (see the
:ref:`time series tutorial <10min_tut_09_timeseries>`), string data has the
``str`` accessor. It provides string methods such as ``lower`` and
``split``, which pandas applies to each value in the column, like the
:ref:`element-wise calculations <10min_tut_05_columns>` in an earlier tutorial.

.. raw:: html

    <ul class="task-bullet">
        <li>

Create a new column ``Surname`` that contains the surname of the passengers by extracting the part before the comma.

.. ipython:: python

    titanic["Name"].str.split(",")

The :meth:`Series.str.split` method splits each value into a list of two
parts: the text before the comma and the text after it.

.. ipython:: python

    titanic["Surname"] = titanic["Name"].str.split(",").str.get(0)
    titanic["Surname"]

The surname is the first part of each list (element 0). Use the ``str``
accessor again with :meth:`Series.str.get` to extract it. You can chain string
methods to apply several operations in one expression.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about extracting parts of strings, see :ref:`splitting and replacing strings <text.split>`.

.. raw:: html

   </div>

.. raw:: html

    <ul class="task-bullet">
        <li>

Find the countesses on board the Titanic.

.. ipython:: python

    titanic["Name"].str.contains("Countess")

.. ipython:: python

    titanic[titanic["Name"].str.contains("Countess")]

(*Interested in her story? See* `Wikipedia <https://en.wikipedia.org/wiki/No%C3%ABl_Leslie,_Countess_of_Rothes>`__\ *!*)

The :meth:`Series.str.contains` method returns ``True`` for each name that
contains ``Countess`` and ``False`` for the others. Use these results as a
boolean filter, as in the :ref:`subsetting of data tutorial
<10min_tut_03_subset>`. Only one passenger's name contains ``Countess``, so
the result has one row.

.. raw:: html

        </li>
    </ul>

.. note::
    :meth:`Series.str.contains` and :meth:`Series.str.extract` also accept
    :external+python:py:mod:`regular expressions <re>` for more complex
    matching. This tutorial doesn't cover them.

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For more about matching strings, see :ref:`string matching and extracting <text.extract>`.

.. raw:: html

   </div>

.. raw:: html

    <ul class="task-bullet">
        <li>

Which passenger of the Titanic has the longest name?

.. ipython:: python

    titanic["Name"].str.len()

First, get the length of each name in the ``Name`` column with
:meth:`Series.str.len`.

.. ipython:: python

    titanic["Name"].str.len().idxmax()

Next, find the index label of the row with the longest name using
:meth:`~Series.idxmax`. The lengths are integers, not strings, so this
doesn't use ``str``.

.. ipython:: python

    titanic.loc[titanic["Name"].str.len().idxmax(), "Name"]

With the row label (``307``) and the column name (``Name``), select the
value using ``loc``, as in the :ref:`tutorial on subsetting <10min_tut_03_subset>`.

.. raw:: html

        </li>
    </ul>

.. raw:: html

    <ul class="task-bullet">
        <li>

In the "Sex" column, replace values of "male" by "M" and values of "female" by "F".

.. ipython:: python

    titanic["Sex_short"] = titanic["Sex"].replace({"male": "M", "female": "F"})
    titanic["Sex_short"]

:meth:`~Series.replace` isn't a string method, but it is a convenient way
to swap values. Pass a dictionary that maps each old value to its new
value: ``{from: to}``.

.. raw:: html

        </li>
    </ul>

.. warning::
    The :meth:`~Series.str.replace` method replaces characters within
    strings. Using it to swap several values would look like this:

    ::

        titanic["Sex_short"] = titanic["Sex"].str.replace("female", "F")
        titanic["Sex_short"] = titanic["Sex_short"].str.replace("male", "M")

    This is tedious and error-prone. Think about (or try) what happens if
    you run these two lines in the opposite order.

.. raw:: html

    <div class="shadow gs-callout gs-callout-remember">
        <h4>REMEMBER</h4>

-  String methods are available using the ``str`` accessor.
-  String methods work element-wise and can be used for conditional
   indexing.
-  Use the ``replace`` method to swap values using a dictionary.

.. raw:: html

   </div>

.. raw:: html

    <div class="d-flex flex-row gs-torefguide">
        <span class="badge badge-info">To user guide</span>

For a full overview, see :ref:`working with text data <text>`.

.. raw:: html

   </div>
