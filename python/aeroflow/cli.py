"""Command line: `aero figures`, `aero verify`, `aero report` and `aero docs`."""
import argparse
import json
from pathlib import Path

from . import docs, figures, report, verify
from .plotting import ROOT, revision


def main():
    parser = argparse.ArgumentParser(prog="aero", description=__doc__)
    parser.add_argument("--build", type=Path, default=ROOT/"build", help="directory with saved campaigns")
    parser.add_argument("--release", type=Path, default=ROOT/"build/msvc/Release", help="native executables")
    commands = parser.add_subparsers(dest="command", required=True)
    fig = commands.add_parser("figures", help="regenerate registered figures and tables")
    fig.add_argument("names", nargs="*", help="registry names (default: all)")
    fig.add_argument("--out", type=Path, help="default: build/figures/REVISION")
    fig.add_argument("--publish", action="store_true", help="also replace docs/figures and the tables")
    fig.add_argument("--jobs", type=int, default=4)
    ver = commands.add_parser("verify", help="run CTest and pytest and record every accuracy check")
    ver.add_argument("--native", type=Path, default=ROOT/"build/msvc", help="configured CMake build")
    ver.add_argument("--out", type=Path, help="default: build/verification/REVISION")
    rep = commands.add_parser("report", help="write docs/verification.md from a summary")
    rep.add_argument("summary", nargs="?", type=Path, help="default: the summary of this revision")
    commands.add_parser("docs", help="write docs/guide/case-file.md from the case schema")
    args = parser.parse_args()
    if args.command == "docs":
        docs.write()
        return
    results = args.build/"verification"/revision()
    if args.command == "figures":
        out = (args.out or args.build/"figures"/revision()).resolve()
        failed = figures.regenerate(args.names, out, args.build.resolve(), args.release.resolve(),
                                    args.publish, args.jobs)
        print(f"Figures in {out}")
        raise SystemExit(bool(failed))
    if args.command == "verify":
        out = (args.out or results).resolve()
        failed = verify.verify(args.native.resolve(), out)
        print(f"Summary in {out/'summary.json'}")
        raise SystemExit(bool(failed))
    path = args.summary or results/"summary.json"
    if not path.is_file():
        raise SystemExit(f"{path} not found. Run `aero verify` first.")
    report.write(json.loads(path.read_text(encoding="utf-8")), ROOT/"docs/verification.md", ROOT/"docs/figures")


if __name__ == "__main__":
    main()
