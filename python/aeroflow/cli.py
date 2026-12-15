"""Command line: `aero figures`."""
import argparse
from pathlib import Path

from . import figures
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
    args = parser.parse_args()
    if args.command == "figures":
        out = (args.out or args.build/"figures"/revision()).resolve()
        failed = figures.regenerate(args.names, out, args.build.resolve(), args.release.resolve(),
                                    args.publish, args.jobs)
        print(f"Figures in {out}")
        raise SystemExit(bool(failed))


if __name__ == "__main__":
    main()
