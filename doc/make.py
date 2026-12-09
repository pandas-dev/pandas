#!/usr/bin/env python3
"""
Python script for building documentation.

To build the docs you must have all optional dependencies for pandas
installed. See the installation instructions for a list of these.

Usage
-----
    $ python make.py clean
    $ python make.py html
    $ python make.py latex

The commands wrap Sphinx and handle the extra files pandas publishes alongside
the generated documentation.
"""

import argparse
import csv
import importlib
import json
import os
import shutil
import subprocess
import sys
import webbrowser

import docutils
import docutils.parsers.rst

DOC_PATH = os.path.dirname(os.path.abspath(__file__))
SOURCE_PATH = os.path.join(DOC_PATH, "source")
BUILD_PATH = os.path.join(DOC_PATH, "build")
REDIRECTS_FILE = os.path.join(DOC_PATH, "redirects.csv")
# Files published at the root of https://pandas.pydata.org/, outside the docs
ROOT_PATH = os.path.join(DOC_PATH, "root")

# The command list is shared by argument parsing and command validation.
DOC_BUILD_COMMANDS = ("clean", "html", "latex", "latex_forced", "linkcheck", "zip_html")


class DocBuilder:
    """
    Build pandas documentation and perform its post-build steps.

    The public methods correspond to the commands accepted by this script.
    """

    def __init__(
        self,
        num_jobs="auto",
        include_api=True,
        whatsnew=False,
        single_doc=None,
        verbosity=0,
        warnings_are_errors=False,
        no_browser=False,
        python_path: str | None = None,
    ) -> None:
        """Store build options and configure Sphinx for a partial build.

        Parameters
        ----------
        num_jobs : str or int
            Number of parallel Sphinx workers, or ``"auto"`` to let Sphinx choose.
        include_api : bool
            Whether the API reference should be included.
        whatsnew : bool
            Whether to build only the release notes and their API references.
        single_doc : str or None
            A documentation source path or pandas object to build by itself.
        verbosity : int
            Number of ``-v`` flags to pass to Sphinx.
        warnings_are_errors : bool
            Whether Sphinx warnings should fail the build.
        no_browser : bool
            Whether to suppress opening the built page in a browser.
        python_path : str or None
            Repository path made importable while Sphinx runs.
        """
        self.num_jobs = num_jobs
        self.include_api = include_api
        self.whatsnew = whatsnew
        self.verbosity = verbosity
        self.warnings_are_errors = warnings_are_errors
        self.no_browser = no_browser
        self.python_path = (
            os.path.dirname(DOC_PATH) if python_path is None else python_path
        )

        # conf.py uses this pattern to exclude pages outside a partial build.
        if single_doc:
            single_doc = self._process_single_doc(single_doc)
            os.environ["SPHINX_PATTERN"] = single_doc
        elif not include_api:
            os.environ["SPHINX_PATTERN"] = "-api"
        elif whatsnew:
            os.environ["SPHINX_PATTERN"] = "whatsnew"

        self.single_doc_html = None
        if single_doc and single_doc.endswith(".rst"):
            self.single_doc_html = os.path.splitext(single_doc)[0] + ".html"
        elif single_doc:
            self.single_doc_html = f"reference/api/pandas.{single_doc}.html"

    def _process_single_doc(self, single_doc):
        """
        Resolve --single as a source file or an importable pandas object.

        Source paths must point to an existing RST or notebook file. Object
        names are imported from the local checkout and converted to the
        corresponding generated API page path.
        """
        base_name, extension = os.path.splitext(single_doc)
        if extension in (".rst", ".ipynb"):
            if os.path.exists(os.path.join(SOURCE_PATH, single_doc)):
                return single_doc
            else:
                raise FileNotFoundError(f"File {single_doc} not found")

        elif single_doc.startswith("pandas."):
            # Temporarily prefer the requested checkout over an installed pandas.
            sys.path.insert(0, self.python_path)
            try:
                obj = importlib.import_module("pandas")
                for name in single_doc.split(".")[1:]:
                    obj = getattr(obj, name)
            except AttributeError as err:
                raise ImportError(f"Could not import {single_doc}") from err
            else:
                return single_doc[len("pandas.") :]
            finally:
                # Do not leave the caller's import path changed.
                sys.path.pop(0)
        else:
            raise ValueError(
                f"--single={single_doc} not understood. "
                "Value should be a valid path to a .rst or .ipynb file, "
                "or a valid pandas object "
                "(e.g. categorical.rst or pandas.DataFrame.head)"
            )

    @staticmethod
    def _run_os(*args, cwd: str | os.PathLike[str] | None = None) -> None:
        """
        Run a command directly, optionally from a specific working directory.

        Parameters
        ----------
        *args : str
            Executable and its arguments. The command is not run through a shell.
        cwd : str or os.PathLike or None
            Working directory for the command.

        Examples
        --------
        >>> DocBuilder()._run_os("python", "--version")
        """
        subprocess.check_call(args, stdout=sys.stdout, stderr=sys.stderr, cwd=cwd)

    def _sphinx_build(self, kind: str):
        """
        Run Sphinx with the options and environment selected for this build.

        The build uses a shared doctree directory so Sphinx can reuse its
        cached environment between output formats.

        Parameters
        ----------
        kind : {'html', 'latex', 'linkcheck'}
            Sphinx builder to run.

        Returns
        -------
        int
            Sphinx's process return code.

        Examples
        --------
        >>> DocBuilder(num_jobs=4)._sphinx_build("html")
        """
        if kind not in ("html", "latex", "linkcheck"):
            raise ValueError(f"kind must be html, latex or linkcheck, not {kind}")

        cmd = ["sphinx-build", "-b", kind]
        if self.num_jobs:
            cmd += ["-j", self.num_jobs]
        if self.warnings_are_errors:
            cmd += ["-W", "--keep-going"]
        if self.verbosity:
            cmd.append(f"-{'v' * self.verbosity}")
        cmd += [
            "-d",
            os.path.join(BUILD_PATH, "doctrees"),
            SOURCE_PATH,
            os.path.join(BUILD_PATH, kind),
        ]
        # Keep build-specific settings in the child process rather than
        # changing the environment of the caller.
        # sphinx-build calls locale.setlocale(locale.LC_ALL, '') on startup,
        # which adopts the system locale. We force the C locale here to ensure
        # doc examples relying on C locale formatting (e.g. date/number formatting)
        # build consistently regardless of the local machine.
        env = {
            **os.environ,
            "LC_ALL": "C",
            "MPLBACKEND": "module://matplotlib.backends.backend_agg",
            "PYTHONPATH": self.python_path,
        }
        return subprocess.call(cmd, env=env)

    def _open_browser(self, single_doc_html) -> None:
        """
        Open a generated HTML page in a new browser tab.

        Parameters
        ----------
        single_doc_html : str
            Page path relative to the HTML build directory.
        """
        url = os.path.join("file://", DOC_PATH, "build", "html", single_doc_html)
        webbrowser.open(url, new=2)

    def _get_page_title(self, page):
        """
        Parse an RST source page and return its first section title.

        The title is used as the link text in a generated redirect page.
        """
        fname = os.path.join(SOURCE_PATH, f"{page}.rst")
        doc = docutils.utils.new_document(
            "<doc>",
            docutils.frontend.get_default_settings(docutils.parsers.rst.Parser),
        )
        with open(fname, encoding="utf-8") as f:
            data = f.read()

        parser = docutils.parsers.rst.Parser()
        # do not generate any warning when parsing the rst
        with open(os.devnull, "a", encoding="utf-8") as f:
            doc.reporter.stream = f
            parser.parse(data, doc)

        section = next(
            node for node in doc.children if isinstance(node, docutils.nodes.section)
        )
        title = next(
            node for node in section.children if isinstance(node, docutils.nodes.title)
        )

        return title.astext()

    def _add_redirects(self) -> None:
        """
        Generate HTML redirect pages from the CSV mapping.

        API redirects are omitted when the API reference is excluded from the
        current build.
        """
        html_path = os.path.join(BUILD_PATH, "html")
        # some redirects are to files in the generated folder, so ensure this exists
        os.makedirs(os.path.join(html_path, "generated"), exist_ok=True)

        with open(REDIRECTS_FILE, encoding="utf-8") as mapping_fd:
            reader = csv.reader(mapping_fd)
            for row in reader:
                if not row or row[0].strip().startswith("#"):
                    continue

                path = os.path.join(html_path, *row[0].split("/")) + ".html"

                if not self.include_api and (
                    os.path.join(html_path, "reference") in path
                    or os.path.join(html_path, "generated") in path
                ):
                    continue

                self._write_redirect(path, row[1])

    def _write_redirect(self, path: str, target: str) -> None:
        """Write one HTML redirect from ``path`` to ``target``."""
        try:
            title = self._get_page_title(target)
        except Exception:
            # Some targets are notebooks or contain syntax Docutils cannot parse.
            title = "this page"

        with open(path, "w", encoding="utf-8") as moved_page_fd:
            moved_page_fd.write(
                f"""\
<html>
    <head>
        <meta http-equiv="refresh" content="0;URL={target}.html"/>
    </head>
    <body>
        <p>
            The page has been moved to <a href="{target}.html">{title}</a>
        </p>
    </body>
<html>"""
            )

    @staticmethod
    def _build_site_root() -> None:
        """Assemble files published at the root of https://pandas.pydata.org/.

        These files are deployed separately from the versioned documentation.
        """
        DocBuilder._validate_versions_file()

        root_build_path = os.path.join(BUILD_PATH, "root")
        redirects_build_path = os.path.join(BUILD_PATH, "redirects")
        # Recreate these directories so removed source pages cannot linger.
        shutil.rmtree(root_build_path, ignore_errors=True)
        shutil.rmtree(redirects_build_path, ignore_errors=True)
        shutil.copytree(ROOT_PATH, root_build_path)
        DocBuilder._copy_site_root_assets(root_build_path)
        DocBuilder._write_site_root_redirects(redirects_build_path)

    @staticmethod
    def _validate_versions_file() -> None:
        """Fail early if the site-root version switcher data is invalid."""
        # an invalid versions.json breaks the version switcher of all the
        # published versions of the documentation (GH#61573)
        versions_fname = os.path.join(ROOT_PATH, "versions.json")
        with open(versions_fname, encoding="utf-8") as f:
            try:
                json.load(f)
            except json.JSONDecodeError as err:
                raise RuntimeError(
                    f"Invalid {versions_fname}: {err}. Ensure it is valid JSON."
                ) from err

    @staticmethod
    def _copy_site_root_assets(root_build_path: str) -> None:
        """Copy assets needed by site-root pages into their build directory."""
        # data fetched from GitHub for the website pages, used by later builds if
        # the GitHub API can't be used (see sphinxext/pandas_website.py)
        for fname in ("maintainers.json", "releases.json", "pdeps.json"):
            shutil.copy(os.path.join(BUILD_PATH, "html", fname), root_build_path)
        # static files (e.g. the pandas logo) are also linked from other sites
        shutil.copytree(
            os.path.join(SOURCE_PATH, "_static", "img"),
            os.path.join(root_build_path, "static", "img"),
        )

    @staticmethod
    def _write_site_root_redirects(redirects_build_path: str) -> None:
        """Write redirects for Markdown pages previously served at the site root.

        The redirects point into the versioned docs and preserve the original
        query string and fragment in browsers that support JavaScript.
        """
        for page, target in DocBuilder._get_site_pages().items():
            path = os.path.join(redirects_build_path, *page.split("/")) + ".html"
            os.makedirs(os.path.dirname(path), exist_ok=True)
            url = f"/docs/{target}"
            with open(path, "w", encoding="utf-8") as f:
                f.write(
                    f"""\
<!DOCTYPE html>
<html>
    <head>
        <!-- keep the query and the fragment, e.g. links to a section -->
        <script>
            location.replace("{url}" + location.search + location.hash);
        </script>
        <noscript><meta http-equiv="refresh" content="0;URL={url}"/></noscript>
        <link rel="canonical" href="https://pandas.pydata.org{url}"/>
    </head>
    <body>
        <p>The page has been moved to <a href="{url}">{url}</a>.</p>
    </body>
</html>
"""
                )

    @staticmethod
    def _get_site_pages() -> dict[str, str]:
        """Map site-root Markdown pages to their versioned HTML destinations.

        An ``index.md`` maps to its containing URL; other Markdown files map to
        the same path with an ``.html`` suffix.
        """
        pages = {"index": ""}
        for dirname, _, fnames in os.walk(SOURCE_PATH):
            for fname in fnames:
                if fname.endswith(".md"):
                    rel_fname = os.path.relpath(
                        os.path.join(dirname, fname), SOURCE_PATH
                    ).replace(os.sep, "/")
                    page = rel_fname.removesuffix(".md")
                    target = (
                        page.removesuffix("index")
                        if page.endswith("/index")
                        else f"{page}.html"
                    )
                    pages[page] = target
        return pages

    def html(self):
        """
        Build HTML docs and, for full builds, assemble the published site files.

        Redirects and site-root files are generated only after a successful
        Sphinx build. Partial single-page builds skip both post-build steps.
        """
        ret_code = self._sphinx_build("html")
        zip_fname = os.path.join(BUILD_PATH, "html", "pandas.zip")
        if os.path.exists(zip_fname):
            # Do not leave an archive from an earlier build in the current output.
            os.remove(zip_fname)  # noqa: TID251

        if ret_code == 0:
            if self.single_doc_html is not None:
                if not self.no_browser:
                    self._open_browser(self.single_doc_html)
            else:
                self._add_redirects()
                if not self.whatsnew:
                    self._build_site_root()
                if self.whatsnew and not self.no_browser:
                    self._open_browser(os.path.join("whatsnew", "index.html"))

        return ret_code

    def latex(self, force=False):
        """
        Build the PDF documentation from Sphinx's LaTeX output.

        With ``force=True``, run ``pdflatex`` three times to help resolve
        references, then stop so the generated PDF can be inspected manually.
        """
        if sys.platform == "win32":
            sys.stderr.write("latex build has not been tested on windows\n")
        else:
            ret_code = self._sphinx_build("latex")
            if ret_code != 0:
                return ret_code
            latex_path = os.path.join(BUILD_PATH, "latex")
            if force:
                for i in range(3):
                    self._run_os(
                        "pdflatex",
                        "-interaction=nonstopmode",
                        "pandas.tex",
                        cwd=latex_path,
                    )
                raise SystemExit(
                    'You should check the file "build/latex/pandas.pdf" for problems.'
                )
            self._run_os("make", cwd=latex_path)
            return ret_code

    def latex_forced(self):
        """
        Build PDF documentation with repeated LaTeX passes for reference checks.
        """
        return self.latex(force=True)

    @staticmethod
    def clean() -> None:
        """
        Remove generated build output and autosummary API source files.

        The API pages are generated during documentation builds and should not
        remain as stale inputs after cleaning.
        """
        shutil.rmtree(BUILD_PATH, ignore_errors=True)
        shutil.rmtree(os.path.join(SOURCE_PATH, "reference", "api"), ignore_errors=True)

    def zip_html(self) -> None:
        """
        Archive the contents of the HTML build directory as ``pandas.zip``.
        """
        zip_fname = os.path.join(BUILD_PATH, "html", "pandas.zip")
        if os.path.exists(zip_fname):
            os.remove(zip_fname)  # noqa: TID251
        dirname = os.path.join(BUILD_PATH, "html")
        # Zip paths relative to the HTML build directory for portable contents.
        fnames = os.listdir(dirname)
        self._run_os("zip", zip_fname, "-r", "-q", *fnames, cwd=dirname)

    def linkcheck(self):
        """
        Run Sphinx's external-link checker against the documentation sources.
        """
        return self._sphinx_build("linkcheck")


def _create_argument_parser() -> argparse.ArgumentParser:
    """Create the CLI parser from the commands supported by ``DocBuilder``."""
    joined = ",".join(DOC_BUILD_COMMANDS)
    argparser = argparse.ArgumentParser(
        description="pandas documentation builder", epilog=f"Commands: {joined}"
    )

    joined = ", ".join(DOC_BUILD_COMMANDS)
    argparser.add_argument(
        "command", nargs="?", default="html", help=f"command to run: {joined}"
    )
    argparser.add_argument(
        "--num-jobs", default="auto", help="number of jobs used by sphinx-build"
    )
    argparser.add_argument(
        "--no-api", default=False, help="omit api and autosummary", action="store_true"
    )
    argparser.add_argument(
        "--whatsnew",
        default=False,
        help="only build whatsnew (and api for links)",
        action="store_true",
    )
    argparser.add_argument(
        "--single",
        metavar="FILENAME",
        type=str,
        default=None,
        help=(
            "filename (relative to the 'source' folder) of section or method name to "
            "compile, e.g. 'development/contributing.rst', "
            "'pandas.DataFrame.join'"
        ),
    )
    argparser.add_argument(
        "--python-path", type=str, default=os.path.dirname(DOC_PATH), help="path"
    )
    argparser.add_argument(
        "-v",
        action="count",
        dest="verbosity",
        default=0,
        help=(
            "increase verbosity (can be repeated), passed to the sphinx build command"
        ),
    )
    argparser.add_argument(
        "--warnings-are-errors",
        "-W",
        action="store_true",
        help="fail if warnings are raised",
    )
    argparser.add_argument(
        "--no-browser",
        help="Don't open browser",
        default=False,
        action="store_true",
    )
    return argparser


def main(argv: list[str] | None = None) -> int | None:
    """Parse CLI arguments and dispatch to the requested ``DocBuilder`` command.

    Parameters
    ----------
    argv : list of str or None
        Arguments to parse, or ``None`` to use the process command line.

    Returns
    -------
    int or None
        The command's return code, when it has one.
    """
    args = _create_argument_parser().parse_args(argv)

    if args.command not in DOC_BUILD_COMMANDS:
        joined = ", ".join(DOC_BUILD_COMMANDS)
        raise ValueError(f"Unknown command {args.command}. Available options: {joined}")

    builder = DocBuilder(
        args.num_jobs,
        not args.no_api,
        args.whatsnew,
        args.single,
        args.verbosity,
        args.warnings_are_errors,
        args.no_browser,
        args.python_path,
    )
    return getattr(builder, args.command)()


if __name__ == "__main__":
    sys.exit(main())
