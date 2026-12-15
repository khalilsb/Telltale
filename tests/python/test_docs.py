import json
import re

import jsonschema

from aeroflow import docs

LINK = re.compile(r"\[[^\]]*\]\(([^)\s]+)\)")
PAGES = sorted([docs.ROOT/"README.md", *(docs.ROOT/"docs").rglob("*.md"),
                *(p for p in (docs.ROOT/"verification").rglob("*.md") if "archive" not in p.parts)])


def slug(heading):
    """The anchor GitHub and the site give a heading."""
    return re.sub(r"[^\w\- ]", "", heading.strip().lower()).replace(" ", "-")


def anchors(path):
    text = re.sub(r"```.*?```", "", path.read_text(encoding="utf-8"), flags=re.S)
    return {slug(line.lstrip("#")) for line in text.splitlines() if re.match(r"#+ ", line)}


def test_case_reference_matches_the_schema():
    schema = json.loads(docs.SCHEMA.read_text(encoding="utf-8"))
    assert docs.PAGE.read_text(encoding="utf-8") == docs.render(schema), "run `aero docs`"


def test_example_case_is_valid():
    schema = json.loads(docs.SCHEMA.read_text(encoding="utf-8"))
    case = json.loads((docs.ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
    jsonschema.Draft202012Validator(schema).validate(case)


def test_local_links_and_images_resolve():
    broken = []
    for page in PAGES:
        for target in LINK.findall(page.read_text(encoding="utf-8")):
            if re.match(r"[a-z]+:", target):
                continue
            name, _, anchor = target.partition("#")
            path = (page.parent/name).resolve() if name else page
            if not path.exists() or (anchor and path.suffix == ".md" and anchor not in anchors(path)):
                broken.append(f"{page.relative_to(docs.ROOT).as_posix()}: {target}")
    assert not broken, "\n".join(broken)


def test_every_page_is_on_the_site():
    index = (docs.ROOT/"docs/index.md").read_text(encoding="utf-8")
    listed = {line.strip() for block in re.findall(r"```\{toctree\}(.*?)```", index, re.S)
              for line in block.splitlines()}
    home = docs.ROOT/"docs"
    pages = {p.relative_to(home).with_suffix("").as_posix() for p in home.rglob("*.md")
             if "figures" not in p.relative_to(home).parts}
    assert pages-{"index"} <= listed
