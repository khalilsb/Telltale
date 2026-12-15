"""Sphinx settings. Build with: python -m sphinx -W --keep-going docs build/site"""
import os
from pathlib import Path
import re
import shutil
import tomllib

DOCS = Path(__file__).resolve().parent
ROOT = DOCS.parent
SOURCE = "https://github.com/khalilsb/Telltale/blob/main/"
LINK = re.compile(r"(?<!!)\[([^\]]+)\]\(([^)#\s]+)(#[^)]*)?\)")

project = "Telltale"
release = version = tomllib.loads((ROOT/"pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
extensions = ["myst_parser", "sphinx_copybutton", "sphinxcontrib.mermaid"]
exclude_patterns = ["figures/archive"]

myst_enable_extensions = ["amsmath", "dollarmath"]
myst_fence_as_directive = ["mermaid"]
myst_heading_anchors = 3
mermaid_height = "auto"

html_theme = "furo"
html_title = f"Telltale {release}"
html_show_copyright = False


def link_outside(app, name, content):
    """Send links to repository files to GitHub, and links to HTML figures to the copies on the site."""
    here = Path(app.env.doc2path(name)).parent

    def replace(match):
        text, target, anchor = match[1], match[2], match[3] or ""
        if ":" in target:
            return match[0]
        path = Path(os.path.normpath(here/target))
        if path.is_relative_to(DOCS):
            return f'<a href="{target}">{text}</a>' if path.suffix == ".html" and path.is_file() else match[0]
        if not path.exists():
            raise ValueError(f"{name}: {target} does not exist")
        return f"[{text}]({SOURCE}{path.relative_to(ROOT).as_posix()}{anchor})"

    content[0] = LINK.sub(replace, content[0])


def copy_explorers(app, error):
    if error is None and app.builder.format == "html":
        for page in (DOCS/"figures").rglob("*-explorer.html"):
            target = Path(app.outdir)/page.relative_to(DOCS)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(page, target)


def setup(app):
    app.connect("source-read", link_outside)
    app.connect("build-finished", copy_explorers)
