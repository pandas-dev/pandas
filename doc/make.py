"""Assemble pandas-specific files after a successful Sphinx HTML build."""

import json
import os
import shutil
import sys

DOC_PATH = os.path.dirname(os.path.abspath(__file__))
SOURCE_PATH = os.path.join(DOC_PATH, "source")
BUILD_PATH = os.path.join(DOC_PATH, "build")
# Files published at the root of https://pandas.pydata.org/, outside the docs
ROOT_PATH = os.path.join(DOC_PATH, "root")


def _validate_versions_json() -> None:
    """Validate the versions file before publishing the site root."""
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


def _copy_site_root_files() -> None:
    """Copy files published separately from the versioned documentation."""
    root_build_path = os.path.join(BUILD_PATH, "root")
    redirects_build_path = os.path.join(BUILD_PATH, "redirects")
    shutil.rmtree(root_build_path, ignore_errors=True)
    shutil.rmtree(redirects_build_path, ignore_errors=True)
    shutil.copytree(ROOT_PATH, root_build_path)
    # data fetched from GitHub for the website pages, used by later builds if
    # the GitHub API can't be used (see sphinxext/pandas_website.py)
    for fname in ("maintainers.json", "releases.json", "pdeps.json"):
        shutil.copy(os.path.join(BUILD_PATH, "html", fname), root_build_path)
    # static files (e.g. the pandas logo) are also linked from other sites
    shutil.copytree(
        os.path.join(SOURCE_PATH, "_static", "img"),
        os.path.join(root_build_path, "static", "img"),
    )


def _write_site_root_redirects() -> None:
    """Create redirects from site-root URLs to versioned documentation."""
    redirects_build_path = os.path.join(BUILD_PATH, "redirects")
    pages = {"index": "", "getting_started": "getting_started/"}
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

    for page, target in pages.items():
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


def build_site_root() -> None:
    """Assemble files published separately from the versioned documentation."""
    _validate_versions_json()
    _copy_site_root_files()
    _write_site_root_redirects()


def main(args: list[str]) -> None:
    """Assembles the site root, refusing the commands this script used to run."""
    if args:
        raise SystemExit(
            f"make.py no longer takes commands (got {' '.join(args)}). "
            "Use `pixi run docs-html`, `docs-single-page-html`, `docs-clean`, "
            "`docs-linkcheck` or `docs-zip`."
        )
    build_site_root()


if __name__ == "__main__":
    main(sys.argv[1:])
