.. _contributing_documentation:

{{ header }}

=================================
Contributing to the documentation
=================================

Contributing to the documentation benefits everyone who uses pandas.
We encourage you to help us improve the documentation, and
you don't have to be an expert on pandas to do so! In fact,
there are sections of the docs that are worse off after being written by
experts. If something in the docs doesn't make sense to you, updating the
relevant section after you figure it out is a great way to ensure it will help
the next person. Please visit the `issues page <https://github.com/pandas-dev/pandas/issues?page=1&q=is%3Aopen+sort%3Aupdated-desc+label%3ADocs>`__
for a full list of issues that are currently open regarding the
pandas documentation.



.. contents:: Documentation:
   :local:


About the pandas documentation
--------------------------------

The documentation is written in **reStructuredText**, which is almost like writing
in plain English, and built using `Sphinx <https://www.sphinx-doc.org/en/master/>`__. The
Sphinx Documentation has an excellent `introduction to reST
<https://www.sphinx-doc.org/en/master/usage/restructuredtext/basics.html>`__. Review the Sphinx docs to perform more
complex changes to the documentation as well.

Some other important things to know about the docs:

* The pandas documentation consists of two parts: the docstrings in the code
  itself and the docs in this folder ``doc/``.

  The docstrings provide a clear explanation of the usage of the individual
  functions, while the documentation in this folder consists of tutorial-like
  overviews per topic together with some other information (what's new,
  installation, etc).

* The docstrings follow a pandas convention, based on the **Numpy Docstring
  Standard**. Follow the :ref:`pandas docstring guide <docstring>` for detailed
  instructions on how to write a correct docstring.

  .. toctree::
     :maxdepth: 1

     contributing_docstring.rst

* The tutorials make heavy use of the `IPython directive
  <https://matplotlib.org/sampledoc/ipython_directive.html>`_ sphinx extension.
  This directive lets you put code in the documentation which will be run
  during the doc build. For example::

      .. ipython:: python

          x = 2
          x**3

  will be rendered as::

      In [1]: x = 2

      In [2]: x**3
      Out[2]: 8

  Almost all code examples in the docs are run (and the output saved) during the
  doc build. This approach means that code examples will always be up to date,
  but it does make the doc building a bit more complex.

* Our API documentation files in ``doc/source/reference`` house the auto-generated
  documentation from the docstrings. For classes, there are a few subtleties
  around controlling which methods and attributes have pages auto-generated.

  We have two autosummary templates for classes.

  1. ``_templates/autosummary/class.rst``. Use this when you want to
     automatically generate a page for every public method and attribute on the
     class. The ``Attributes`` and ``Methods`` sections will be automatically
     added to the class' rendered documentation by numpydoc. See ``DataFrame``
     for an example.

  2. ``_templates/autosummary/class_without_autosummary``. Use this when you
     want to pick a subset of methods / attributes to auto-generate pages for.
     When using this template, you should include an ``Attributes`` and
     ``Methods`` section in the class docstring. See ``CategoricalIndex`` for an
     example.

  Every method should be included in a ``toctree`` in one of the documentation files in
  ``doc/source/reference``, else Sphinx
  will emit a warning.

Docstring validation — both standard numpydoc checks and pandas-specific conventions
— is enforced automatically during the Sphinx
documentation build via ``numpydoc_validation_checks`` in ``doc/source/conf.py``.


Updating a pandas docstring
-----------------------------

You can check a docstring's standard numpydoc and pandas-specific validation warnings (GL04, PD01, SA05, EX04) by building its generated API page::

    pixi run --environment docs sphinx-build -M html doc/source doc/build doc/source/reference/api/pandas.DataFrame.mean.rst

See :ref:`contributing.howto-build-docs` for the limitations of selected-page builds.

Check the :ref:`pandas docstring guide <docstring>` for a detailed guide
on how to format the docstring.

The examples in the docstring ('doctests') must be valid Python code,
that in a deterministic way returns the presented output, and that can be
copied and run by users. To run them locally, use ``pytest`` and
select them by name with ``-k``::

    PANDAS_FUTURE_PYTHON_SCALARS=1 pytest --doctest-modules --doctest-cython --ignore=pandas/tests pandas -k "Series.sum"

Check the :ref:`examples <docstring.examples>` section in the docstring guide
for some tips and tricks to get the doctests passing.

When doing a PR with a docstring update, it is good to post the
output of the validation script in a comment on github.

.. _contributing.howto-build-docs:

How to build the pandas documentation
---------------------------------------

Requirements
~~~~~~~~~~~~

First, you need to have a development environment to be able to build pandas
(see the docs on :ref:`creating a development environment <contributing_environment>`).

Building the documentation
~~~~~~~~~~~~~~~~~~~~~~~~~~

Build the documentation using the Pixi docs environment::

    pixi run docs-html

Then you can find the HTML output in the folder ``doc/build/html/``.

CI runs ``pixi run docs-site-root`` to assemble the separate website root files after the full documentation build.

A first full build can take quite a while because it runs all the code examples and builds all the generated docstring pages. Subsequent builds reuse Sphinx's environment and generally rebuild only modified pages.

If you want to do a full clean build, do::

    pixi run docs-clean
    pixi run docs-html

.. tip::
  If ``pixi run docs-html`` exits with an error status,
  try running ``pixi run docs-html 1``
  to identify the cause of the error.

You can ask Sphinx to build selected source files, even without a previous full build::

    pixi run --environment docs sphinx-build -M html doc/source doc/build doc/source/development/contributing_documentation.rst

On a fresh build, Sphinx reads all source files and generates API source files, even when filenames are specified, so the first build can still take a while. It may warn that the search index is incomplete; using ``-W`` treats this warning as an error. Website rendering fetches blog feeds during builds.

The build will automatically use the number of cores available on your machine
to speed up the documentation build. You can override this::

    pixi run docs-html 4

The optional second argument treats warnings as errors, for example ``pixi run docs-html auto true``. Use ``pixi run docs-latex`` to build a PDF, ``pixi run docs-linkcheck`` to check external links, and ``pixi run docs-zip`` to archive an existing HTML build.

Open the following file in a web browser to see the full documentation you
just built ``doc/build/html/index.html``.

And you'll have the satisfaction of seeing your new and improved documentation!

.. _contributing.dev_docs:

Building main branch documentation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When pull requests are merged into the pandas ``main`` branch, the main parts of
the documentation are also built by GitHub Actions. These docs are then hosted as the
`pandas development documentation
<https://pandas.pydata.org/docs/dev/>`__, see also
the :any:`Continuous Integration <contributing.ci>` section.

.. _contributing.website:

Website pages
~~~~~~~~~~~~~

The pages of the pandas website (about us, community, blog, PDEPs...) are the
Markdown files in ``doc/source/``. Page data such as maintainers and sponsors
is configured in ``pandas_website_data`` in ``doc/source/conf.py``.

Previewing changes
------------------

Once, the pull request is submitted, GitHub Actions will automatically build the
documentation. To view the built site:

#. Wait for the ``CI / Web and docs`` check to complete.
#. Click ``Details`` next to it.
#. From the ``Artifacts`` drop-down, click ``docs`` or ``website`` to download
   the site as a ZIP file.
