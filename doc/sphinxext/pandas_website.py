"""
Sphinx extension for the pages of the pandas website.

The website (https://pandas.pydata.org/) is part of the documentation. Its
pages are the Markdown files in ``doc/source`` (parsed with MyST), which are
rendered with Jinja2 before being parsed, like the rest of the pages (see
``rstjinja`` in ``doc/source/conf.py``). This extension adds to the context
used to render them the data in the ``pandas_website_data`` config value, enriched
by the context preprocessors.

Fetching the blog feeds requires network access, so the context is skipped when the
``pandas_website_context`` config value is false (e.g. when building a single
page); the pages using it are excluded from those builds.

The data from GitHub (maintainers, latest release and PDEPs) is read from
``doc/github_data.json``, which the "Update website data" workflow refreshes weekly
with ``scripts/update_website_data.py``, so builds don't call the GitHub API.
"""

from __future__ import annotations

import collections
import copy
import datetime
import json
import operator
import pathlib
import re
import shutil
from typing import (
    TYPE_CHECKING,
    Any,
)
import unicodedata

from docutils import nodes
import feedparser
from markdown_it import MarkdownIt
import yaml

if TYPE_CHECKING:
    from sphinx.application import Sphinx


class Preprocessors:
    """
    Built-in context preprocessors.

    Context preprocessors are functions that receive the context used to
    render the templates, and enrich them with additional information.

    The original context is the ``pandas_website_data`` config value, and
    anything else needed can be added with context preprocessors.
    """

    @staticmethod
    def _read_data(context: dict, key: str) -> Any:
        path = pathlib.Path(context["source_path"]).parent / "github_data.json"
        with path.open(encoding="utf-8") as f:
            return json.load(f)[key]

    @staticmethod
    def blog_add_posts(context):
        """
        Given the blog feed defined in the website data, this context
        preprocessor fetches the posts in the feeds, and returns the relevant
        information for them (sorted from newest to oldest).
        """
        tag_expr = re.compile("<.*?>")
        posts = []
        # posts from the file system
        if context["blog"]["posts_path"]:
            posts_path = context["source_path"] / context["blog"]["posts_path"]
            for fname in posts_path.iterdir():
                if fname.name.startswith("index."):
                    continue
                link = f"{context['blog']['posts_path']}/{fname.stem}.html"
                with fname.open(encoding="utf-8") as f:
                    _, front_matter, body = f.read().split("---\n", 2)
                meta = yaml.safe_load(front_matter)
                html = MarkdownIt("commonmark").render(body)
                title = meta["title"]
                summary = re.sub(tag_expr, "", html)
                try:
                    body_position = summary.index(title) + len(title)
                except ValueError as err:
                    raise ValueError(
                        f'Blog post "{fname}" should have a markdown header '
                        f'corresponding to its "title" front matter "{title}"'
                    ) from err
                summary = " ".join(summary[body_position:].split(" ")[:30])
                posts.append(
                    {
                        "title": title,
                        "author": context["blog"]["author"],
                        "published": datetime.datetime.combine(
                            meta["date"], datetime.time()
                        ),
                        "feed": context["blog"]["feed_name"],
                        "link": link,
                        "description": summary,
                        "summary": summary,
                    }
                )
        # posts from rss feeds
        for feed_url in context["blog"]["feed"]:
            feed_data = feedparser.parse(feed_url)
            for entry in feed_data.entries:
                # feedparser normalizes dates to UTC; keep them naive like local posts.
                published = datetime.datetime(*entry.published_parsed[:6])
                summary = re.sub(tag_expr, "", entry.summary)
                posts.append(
                    {
                        "title": entry.title,
                        "author": entry.get("author"),
                        "published": published,
                        "feed": feed_data["feed"]["title"],
                        "link": entry.link,
                        "description": entry.description,
                        "summary": summary,
                    }
                )
        posts.sort(key=operator.itemgetter("published"), reverse=True)
        context["blog"]["posts"] = posts[: context["blog"]["num_posts"]]
        return context

    @staticmethod
    def maintainers_add_info(context):
        """
        Add the maintainers, and their GitHub user information.
        """
        maintainers = Preprocessors._read_data(context, "maintainers")
        repeated = set(maintainers["active"]) & set(maintainers["inactive"])
        if repeated:
            raise ValueError(f"Maintainers {repeated} are both active and inactive")
        missing = [
            user
            for group in ("active", "inactive", "pandasstubs")
            for user in maintainers[group]
            if user not in maintainers["github_info"]
        ]
        if missing:
            raise ValueError(
                f"No profile in github_data.json for: {', '.join(missing)}. "
                "Run scripts/update_website_data.py to add it."
            )
        context["maintainers"] = maintainers
        return context

    @staticmethod
    def home_add_latest_release(context):
        release = Preprocessors._read_data(context, "latest_release")
        context["latest_release"] = {
            "name": release["tag_name"].lstrip("v"),
            "published": datetime.datetime.strptime(
                release["published_at"], "%Y-%m-%dT%H:%M:%SZ"
            ),
            "url": release["browser_download_url"],
        }
        return context

    @staticmethod
    def roadmap_pdeps(context):
        """
        PDEP's (pandas enhancement proposals) are not part of the bar
        navigation. They are included as lists in the "Roadmap" page
        and linked from there. This preprocessor obtains the list of
        PDEPs in different statuses from the directory tree and website data.
        """
        KNOWN_STATUS = {
            "Draft",
            "Under discussion",
            "Accepted",
            "Implemented",
            "Rejected",
            "Withdrawn",
        }
        context["pdeps"] = collections.defaultdict(list)

        # accepted, rejected and implemented
        pdeps_path = (
            pathlib.Path(context["source_path"]) / context["roadmap"]["pdeps_path"]
        )
        for pdep in sorted(pdeps_path.iterdir()):
            if pdep.suffix != ".md":
                continue
            with pdep.open() as f:
                title = f.readline()[2:]  # removing markdown title "# "
                status = None
                for line in f:
                    if line.startswith("- Status: "):
                        status = line.strip().split(": ", 1)[1]
                        break
                if status not in KNOWN_STATUS:
                    raise RuntimeError(
                        f'PDEP "{pdep}" status "{status}" is unknown. '
                        f"Should be one of: {KNOWN_STATUS}"
                    )
            html_file = pdep.with_suffix(".html").name
            context["pdeps"][status].append(
                {
                    "title": title,
                    "url": f"pdeps/{html_file}",
                }
            )

        pdeps = Preprocessors._read_data(context, "pdeps")
        compiled_pattern = re.compile(r"^PDEP-(\d+)")

        def sort_pdep(pdep: dict) -> int:
            title = pdep["title"]
            match = compiled_pattern.match(title)
            if not match:
                msg = f"""Could not find PDEP number in '{title}'. Please make sure to
                write the title as: 'PDEP-num: {title}'."""
                raise ValueError(msg)

            return int(match[1])

        context["pdeps"]["Under discussion"].extend(
            {"title": pdep["title"], "url": pdep["html_url"]}
            for pdep in sorted(pdeps, key=sort_pdep)
        )
        return context


def get_context(data: dict, **kwargs) -> dict:
    """
    Copy the website data as the base context, and enrich it with the
    information added by the context preprocessors.
    """
    # copied so the preprocessors don't modify the config value
    context = copy.deepcopy(data)
    context.update(kwargs)

    for preprocessor in (
        Preprocessors.blog_add_posts,
        Preprocessors.maintainers_add_info,
        Preprocessors.home_add_latest_release,
        Preprocessors.roadmap_pdeps,
    ):
        context = preprocessor(context)
        msg = f"{preprocessor.__name__} is missing the return statement"
        assert context is not None, msg

    return context


def is_website_page(app: Sphinx, docname: str) -> bool:
    """
    Whether ``docname`` is a page of the website (i.e. a Markdown file).
    """
    return app.env.doc2path(docname).suffix == ".md"


def load_context(app: Sphinx) -> None:
    """
    Build the context used to render the website pages, and make it available
    to all pages and templates (as ``html_context``).
    """
    if not app.config.pandas_website_context:
        return
    context = get_context(
        app.config.pandas_website_data,
        source_path=pathlib.Path(app.srcdir),
    )
    app.config.html_context.update(context)


def _legacy_heading_id(title: str, used_ids: set[str]) -> str:
    """
    Return the id that the website generator previously used for a heading
    (Python-Markdown's ``toc`` extension), given the ids already used.
    """
    value = unicodedata.normalize("NFKD", title).encode("ascii", "ignore").decode()
    value = re.sub(r"[^\w\s-]", "", value).strip().lower()
    heading_id = re.sub(r"[-\s]+", "-", value)
    while heading_id in used_ids or not heading_id:
        match = re.match(r"^(.*)_([0-9]+)$", heading_id)
        if match:
            heading_id = f"{match.group(1)}_{int(match.group(2)) + 1}"
        else:
            heading_id = f"{heading_id}_1"
    used_ids.add(heading_id)
    return heading_id


def add_legacy_heading_ids(app: Sphinx, doctree: nodes.document) -> None:
    """
    Add to the headings of the website pages the ids they had before the
    website was part of the documentation, so links to their sections work.
    """
    if not is_website_page(app, app.env.docname):
        return
    used_ids: set[str] = set()
    for section in doctree.findall(nodes.section):
        heading_id = _legacy_heading_id(section[0].astext(), used_ids)
        if heading_id not in doctree.ids:
            section["ids"].append(heading_id)
            doctree.ids[heading_id] = section


def note_data_dependency(app: Sphinx, doctree: nodes.document) -> None:
    """Rebuild the website pages when the GitHub data file changes."""
    if is_website_page(app, app.env.docname):
        app.env.note_dependency(pathlib.Path(app.srcdir).parent / "github_data.json")


def copy_static(app: Sphinx, exception: Exception | None) -> None:
    """
    Preserve the website's ``static/img/`` URLs in the documentation output.
    """
    if exception is None and app.builder.format == "html":
        shutil.copytree(
            pathlib.Path(app.srcdir) / "_static" / "img",
            pathlib.Path(app.outdir) / "static" / "img",
            dirs_exist_ok=True,
        )


def setup(app: Sphinx) -> dict[str, Any]:
    app.add_config_value("pandas_website_context", True, "env", types=[bool])
    app.add_config_value("pandas_website_data", {}, "env", types=[dict])
    app.connect("builder-inited", load_context)
    app.connect("doctree-read", add_legacy_heading_ids)
    app.connect("doctree-read", note_data_dependency)
    app.connect("build-finished", copy_static)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
