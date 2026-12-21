"""Regenerate published figures and tables from the registry."""
from concurrent.futures import ThreadPoolExecutor
import csv
from dataclasses import dataclass, field
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import tomllib

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = ROOT/"verification"/"figures.toml"


@dataclass
class Figure:
    name: str
    topic: str
    script: str
    args: list
    copy: str = ""
    saved: list = field(default_factory=list)
    makes: list = field(default_factory=list)
    collect: dict = field(default_factory=dict)
    tables: dict = field(default_factory=dict)

    @property
    def files(self):
        return [*self.makes, *self.collect.values()]


def load():
    with REGISTRY.open("rb") as stream:
        data = tomllib.load(stream)
    return data["topic"], [Figure(**entry) for entry in data["figure"]]


def build(figure, destination, build_dir, release):
    """Run one entry. Saved campaigns are read in place or copied, never written."""
    missing = [d for d in figure.saved if not (build_dir/d).is_dir()]
    if missing:
        return "skipped", "no saved campaign "+", ".join(missing)
    with TemporaryDirectory() as tmp:
        places = dict(solve=release/"aero-solve.exe", verify=release/"aero-verify.exe", wing=release/"aero-wing.exe",
                      aircraft=release/"aero-aircraft.exe",
                      build=build_dir,
                      out=Path(tmp)/"out", copy=Path(tmp)/"copy", figures=destination)
        if figure.copy:
            shutil.copytree(build_dir/figure.copy, places["copy"])
        words = [a.format(**{k: v.as_posix() for k, v in places.items()}) for a in figure.args]
        proc = subprocess.run([sys.executable, ROOT/"verification"/figure.script, *words],
                              cwd=ROOT, capture_output=True, text=True)
        if proc.returncode:
            return "failed", (proc.stderr.strip() or proc.stdout.strip()).splitlines()[-1]
        source = places["copy" if figure.copy else "out"]
        for produced, published in figure.collect.items():
            shutil.copyfile(source/produced, destination/published)
    absent = [name for name in figure.files if not (destination/name).is_file()]
    return ("failed", "did not write "+", ".join(absent)) if absent else ("ok", "")


def table_difference(new, old):
    """Largest relative change between two CSV tables with the same layout."""
    if not old.exists():
        return math.inf  # a table published for the first time
    rows = []
    for path in (new, old):
        with path.open(newline="", encoding="utf-8") as stream:
            rows.append(list(csv.reader(stream)))
    if [len(r) for r in rows[0]] != [len(r) for r in rows[1]]:
        return math.inf
    worst = 0.
    for a, b in zip(sum(rows[0], []), sum(rows[1], [])):
        if a == b:
            continue
        try:
            a, b = float(a), float(b)
        except ValueError:
            return math.inf
        worst = max(worst, abs(a-b)/max(abs(a), abs(b)))
    return worst


def regenerate(names, destination, build_dir, release, publish=False, jobs=4):
    _, entries = load()
    unknown = set(names)-{f.name for f in entries}
    if unknown:
        raise SystemExit("unknown figure: "+", ".join(sorted(unknown)))
    entries = [f for f in entries if not names or f.name in names]
    (destination/"tables").mkdir(parents=True, exist_ok=True)
    (destination/"aligned").mkdir(exist_ok=True)
    failed = 0
    with ThreadPoolExecutor(jobs) as pool:
        # Draw everything before publishing, so that no figure is stamped as uncommitted.
        results = list(pool.map(lambda f: build(f, destination, build_dir, release), entries))
        for figure, (status, note) in zip(entries, results):
            if status == "ok":
                changes = {k: table_difference(destination/"tables"/k, ROOT/v) for k, v in figure.tables.items()}
                note = ", ".join(f"{k} max relative change {v:.2g}" for k, v in changes.items())
                if publish:
                    for name in figure.files:
                        shutil.copyfile(destination/name, ROOT/"docs/figures"/name)
                    for name, home in figure.tables.items():
                        shutil.copyfile(destination/"tables"/name, ROOT/home)
            failed += status == "failed"
            print(f"{status:8} {figure.name:22} {note}", flush=True)
    return failed
