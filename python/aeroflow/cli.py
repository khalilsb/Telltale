"""Command line: `aero airfoil`, `aero mesh`, `aero flow`, `aero figures`, `aero verify`, `aero compare`, `aero report` and `aero docs`."""
import argparse
import json
from pathlib import Path

from . import coordinates, docs, figures, flow, report, surface_mesh, verify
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
    ver.add_argument("--jobs", type=int, help="run this many CTest tests at once, and pytest beside them "
                     "(default: one at a time)")
    ver.add_argument("--part", help="k/n: run only the k-th of n parts of the tests, each of about the same time; "
                     "pytest runs with the first (default: everything)")
    cmp = commands.add_parser("compare", help="list the recorded numbers in which two summaries differ")
    cmp.add_argument("first", type=Path)
    cmp.add_argument("second", type=Path)
    rep = commands.add_parser("report", help="write docs/verification.md from a summary")
    rep.add_argument("summary", nargs="?", type=Path, help="default: the summary of this revision")
    commands.add_parser("docs", help="write docs/guide/case-file.md from the case schema")
    foil = commands.add_parser("airfoil", help="write a case for a NACA four-digit section or a coordinate file")
    foil.add_argument("source", help="a name such as naca0012, or a coordinate file")
    foil.add_argument("--out", type=Path, required=True, help="case file to write")
    foil.add_argument("--alpha", type=float, default=0., help="incidence in degrees (default: 0)")
    foil.add_argument("--cells", type=int, default=320, help="grid cells per side (default: 320)")
    foil.add_argument("--box", type=float, default=2.5, help="box width in chords (default: 2.5)")
    foil.add_argument("--panels", type=int, default=1024, help="wall panels, an even number (default: 1024)")
    foil.add_argument("--tail-panel", type=float,
                      help="shortest panel near the trailing edge, over the side's length; coupled runs need about 0.004")
    foil.add_argument("--close", action="store_true", help="close an open trailing edge")
    mesh = commands.add_parser("mesh", help="look for faults in the surface mesh of a wing (STL)")
    mesh.add_argument("source", type=Path, help="STL file, binary or text")
    mesh.add_argument("--out", type=Path, help="write the wing for prototypes/amrex-wing to this file")
    air = commands.add_parser("flow", help="solve the flow around the surface mesh of a wing (STL) and write a page that shows it in 3D")
    air.add_argument("source", type=Path, nargs="?", help="STL file; without it the page is written again from the results in --out")
    air.add_argument("--out", type=Path, required=True, help="folder for the results and the page, view.html")
    air.add_argument("--cells", type=int, default=64, choices=(16, 32, 64, 128), help="grid cells per root chord at the wing (default 64)")
    air.add_argument("--alpha", type=float, default=4., help="incidence in degrees (default 4)")
    air.add_argument("--processes", type=int, default=8, help="processes of the solver (default 8)")
    air.add_argument("--solver", type=Path, default=flow.SOLVER, help="the program built from prototypes/amrex-wing")
    args = parser.parse_args()
    if args.command == "flow":
        try:
            lines = flow.run(args.source, args.out, cells=args.cells, alpha=args.alpha, processes=args.processes, solver=args.solver)
        except (flow.FlowError, surface_mesh.MeshError, OSError) as error:
            raise SystemExit(f"aero flow: {error}") from None
        print("\n".join(lines))
        return
    if args.command == "mesh":
        try:
            lines, good = surface_mesh.describe(args.source, args.out)
        except (surface_mesh.MeshError, OSError) as error:
            raise SystemExit(f"aero mesh: {error}") from None
        print("\n".join(lines))
        raise SystemExit(not good)
    if args.command == "airfoil":
        try:
            lines = coordinates.write(args.source, args.out, close=args.close, alpha=args.alpha,
                                      cells=args.cells, box=args.box, panels=args.panels, tail=args.tail_panel)
        except coordinates.CoordinateError as error:
            raise SystemExit(f"aero airfoil: {error}") from None
        print("\n".join([*lines, f"Case in {args.out}"]))
        return
    if args.command == "compare":
        only = verify.compare(args.first, args.second)
        for path, rows in zip((args.first, args.second), only):
            for r in rows:
                print(f"only in {path}: {r['script']}: {r['name']}: {r.get('value', r.get('errors'))}")
        print(f"{len(only[0])} and {len(only[1])} recorded numbers differ")
        raise SystemExit(bool(only[0] or only[1]))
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
        failed = verify.verify(args.native.resolve(), out, args.jobs, args.part)
        print(f"Summary in {out/'summary.json'}")
        raise SystemExit(bool(failed))
    path = args.summary or results/"summary.json"
    if not path.is_file():
        raise SystemExit(f"{path} not found. Run `aero verify` first.")
    summary = json.loads(path.read_text(encoding="utf-8"))
    if "part" in summary:
        raise SystemExit(f"{path} holds only part {summary['part']} of the tests. The report needs all of them.")
    report.write(summary, ROOT/"docs/verification.md", ROOT/"docs/figures")


if __name__ == "__main__":
    main()
