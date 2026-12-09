.. _overview:

{{ header }}

****************
Package overview
****************

pandas is an open-source `Python <https://www.python.org>`__ library for working
with structured data, such as tables and time series. It provides flexible data
structures and tools for cleaning, analyzing, and changing data.

pandas is well suited for many different kinds of data:

- Tabular data with heterogeneously-typed columns, as in an SQL table or
  Excel spreadsheet
- Time series, whether or not they use regular time intervals
- Other data arranged in rows and columns, with labels or without
- Observational and statistical datasets

The two main pandas data structures are :class:`Series` (one-dimensional) and
:class:`DataFrame` (two-dimensional). They are used in many fields, including
finance, statistics, social science, and engineering. A pandas :class:`DataFrame`
is similar to R's ``data.frame``. pandas is built on `NumPy <https://numpy.org>`__
and works with many other scientific Python libraries.

Here are just a few of the things that pandas does well:

- Easy handling of **missing data** in numeric and other columns
- Flexible tables: you can **add and remove columns**
- Automatic and explicit **data alignment**: pandas can match data by its
  labels during calculations
- Flexible **grouping** to summarize data or apply calculations to each group
- **Convert irregular data** from Python and NumPy structures into DataFrames
- **Select data** by label or position
- Intuitive **merging** and **joining** data sets
- Flexible **reshaping** and pivoting of data sets
- **Label rows and columns at multiple levels**
- Read and write **CSV, Excel, database, and HDF5** data
- **Time series** tools for date ranges, resampling, rolling calculations, and
  shifting values

Data work often involves several steps: cleaning data, analyzing it, and
preparing results for charts or reports. pandas provides tools for each step.

Other notes:

- pandas is **fast**. Many performance-critical parts use
  `Cython <https://cython.org>`__. A tool designed for one specific task may be
  faster, but pandas supports a wider range of tasks.

- pandas is a dependency of `statsmodels
  <https://www.statsmodels.org/>`__, making it an important part of the
  statistical computing ecosystem in Python.

- pandas has been used extensively in production in financial applications.

Data structures
---------------

.. csv-table::
    :header: "Dimensions", "Name", "Description"
    :widths: 15, 20, 50

    1, "Series", "One-dimensional array with labels"
    2, "DataFrame", "Table with labeled rows and columns; columns can hold different types"

Why more than one data structure?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Think of a :class:`Series` as a labeled column and a :class:`DataFrame` as a
table of labeled columns. You can add and remove columns, much like you add and
remove entries in a dictionary.

Labels make clear what each part of a table represents. pandas calls row labels
the **index** and column labels **columns**, rather than referring to axis 0 and
axis 1. This makes code that works with tables easier to read:

::

    for col in df.columns:
        series = df[col]
        # do something with series

Mutability and copying of data
------------------------------

You can change values in pandas objects, but you cannot always change their
size. For example, you cannot change the length of a :class:`Series`, but you
can add columns to a :class:`DataFrame`. Most methods return a new object and
leave the input unchanged.

Getting support
---------------

Report issues or share ideas in the `GitHub issue tracker
<https://github.com/pandas-dev/pandas/issues>`__. For general questions, ask
the community on `Stack Overflow
<https://stackoverflow.com/questions/tagged/pandas>`__.

Community and project
---------------------

Contributors around the world build and maintain pandas. Thank you to
`everyone who contributes <https://github.com/pandas-dev/pandas/graphs/contributors>`__.

If you're interested in contributing, please visit the :ref:`contributing guide <contributing>`.

Information about the pandas project itself can be found on the `about page <https://pandas.pydata.org/about/>`__:

- `Project governance <https://pandas.pydata.org/about/governance.html>`__
- `Team <https://pandas.pydata.org/about/team.html>`__
- `Sponsors and institutional partners <https://pandas.pydata.org/about/sponsors.html>`__
- `Ways to support pandas <https://pandas.pydata.org/contribute.html>`__, including `donations <https://opencollective.com/pandas>`__

License
-------

.. literalinclude:: ../../../LICENSE
   :language: none
