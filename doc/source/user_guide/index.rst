{{ header }}

.. _user_guide:

==========
User Guide
==========

The User Guide explains pandas features by topic, with examples throughout.

Users brand-new to pandas should start with :ref:`10min`.

For an overview of pandas data structures and basic operations, see
:ref:`dsintro` and :ref:`basics`.

For details about a specific method, see the :ref:`API reference <api>`.

How to read these guides
------------------------
In these guides you will see input code inside code blocks such as:

::

    import pandas as pd
    pd.DataFrame({'A': [1, 2, 3]})


or:

.. ipython:: python

    import pandas as pd
    pd.DataFrame({'A': [1, 2, 3]})

The first block shows standard Python code. In the second, ``In [1]:`` marks
code in a `Jupyter notebook <https://jupyter.org>`__. Jupyter displays the
result of the last line and shows plots inline.

For example:

.. ipython:: python

    a = 1
    a
is equivalent to:

::

    a = 1
    print(a)



Guides
-------

.. If you update this toctree, also update the manual toctree in the
   main index.rst.template

.. toctree::
    :maxdepth: 2

    10min
    dsintro
    basics
    io
    pyarrow
    indexing
    advanced
    merging
    reshaping
    text
    missing_data
    duplicates
    categorical
    integer_na
    boolean
    visualization
    style
    user_defined_functions
    groupby
    window
    timeseries
    timedeltas
    options
    enhancingperf
    scale
    sparse
    gotchas
    migration
    cookbook
    glossary
