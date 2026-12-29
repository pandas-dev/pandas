Most pandas operations return copies of the ``Series``/``DataFrame``. To make the changes "stick",
you'll need to either assign to a new variable:

   .. code-block:: python

      sorted_df = df.sort_values("col1")


or overwrite the original one:

   .. code-block:: python

      df = df.sort_values("col1")

.. note::

   You will see an ``inplace=True`` or ``copy=False`` keyword argument available for
   some methods:

   .. code-block:: python

      df.replace(5, inplace=True)

   The `proposal to remove the inplace and copy parameters from most methods
   <https://github.com/pandas-dev/pandas/pull/51466>`_ is under discussion;
   these keywords are unnecessary with Copy-on-Write.
