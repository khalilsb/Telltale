"""How long `aero verify` takes one test at a time, and with `--jobs` (#61).

    python timing.py SERIAL.json PARALLEL.json --csv table.csv [--plot fig.png]
    python timing.py --plot-saved table.csv fig.png

Reads two summaries of the same build, written by `aero verify` and
`aero verify --jobs N`. The table holds each CTest test's seconds in both runs,
then the wall times: CTest alone, and both suites.
"""
import argparse
import csv
import json
from pathlib import Path

import _aeroflow  # noqa: F401
from aeroflow import plotting

COLUMNS = ("test", "serial", "parallel")
WALL = {"native": "wall time, CTest", "total": "wall time, both suites"}


def rows_of(serial, parallel):
    """Per-test seconds, slowest first in the serial run, then the wall times."""
    runs = [json.loads(Path(p).read_text(encoding="utf-8")) for p in (serial, parallel)]
    if runs[0].get("jobs") or not runs[1].get("jobs"):
        raise SystemExit("expected a serial summary, then one from aero verify --jobs")
    seconds = [{t["name"]: t["seconds"] for t in r["tests"] if t["suite"] == "native"} for r in runs]
    if seconds[0].keys() != seconds[1].keys():
        raise SystemExit("the two summaries ran different tests")
    rows = [dict(test=name, serial=seconds[0][name], parallel=seconds[1][name])
            for name in sorted(seconds[0], key=lambda n: -seconds[0][n])]
    rows += [dict(test=label, serial=runs[0]["wall_seconds"][key], parallel=runs[1]["wall_seconds"][key])
             for key, label in WALL.items()]
    return rows, runs[1]["jobs"]


def write(rows, jobs, path):
    with path.open("w", newline="", encoding="utf-8") as stream:
        stream.write(f"# aero verify, one test at a time and with --jobs {jobs}; seconds\n")
        out = csv.DictWriter(stream, COLUMNS, lineterminator="\n")
        out.writeheader()
        out.writerows({**r, "serial": f"{r['serial']:.1f}", "parallel": f"{r['parallel']:.1f}"} for r in rows)


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        jobs = int(stream.readline().split("--jobs ")[1].split(";")[0])
        rows = list(csv.DictReader(stream))
    return [{**r, "serial": float(r["serial"]), "parallel": float(r["parallel"])} for r in rows], jobs


def plot(rows, jobs, path, shown=20):
    plt = plotting.pyplot()
    tests = [r for r in rows if r["test"] not in WALL.values()]
    wall = {r["test"]: r for r in rows if r["test"] in WALL.values()}
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.2), layout="constrained", width_ratios=(2.2, 1))
    fig.suptitle(f"aero verify on the development laptop: one CTest test at a time, and --jobs {jobs}")
    ax = axes[0]
    top = tests[:shown][::-1]
    y = range(len(top))
    ax.barh([k+.2 for k in y], [r["serial"] for r in top], height=.38, color=plotting.BLUE, label="One at a time")
    ax.barh([k-.2 for k in y], [r["parallel"] for r in top], height=.38, color=plotting.ORANGE,
            label=f"--jobs {jobs}, sharing the machine")
    ax.set_yticks(list(y), [r["test"] for r in top], fontsize=8.5)
    ax.set(xlabel="Seconds", title=f"The {shown} slowest tests: time for each")
    ax.legend(frameon=False, loc="lower right")
    ax.grid(True, axis="x", alpha=.5)
    ax = axes[1]
    labels = list(WALL.values())
    x = range(len(labels))
    minutes = {k: [wall[label][k]/60 for label in labels] for k in ("serial", "parallel")}
    for offset, key, color, name in ((-.2, "serial", plotting.BLUE, "One at a time"),
                                     (.2, "parallel", plotting.ORANGE, f"--jobs {jobs}")):
        bars = ax.bar([k+offset for k in x], minutes[key], width=.38, color=color, label=name)
        ax.bar_label(bars, fmt="%.0f min", fontsize=9, padding=2)
    ax.set_xticks(list(x), ["CTest", "Both suites"])
    ax.set(ylabel="Minutes", title="Wall time")
    ax.legend(frameon=False)
    ax.grid(True, axis="y", alpha=.5)
    ax.margins(y=.12)
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("summaries", type=Path, nargs="*", metavar="SUMMARY", help="serial, then parallel")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--plot-saved", nargs=2, type=Path, metavar=("TABLE", "FIGURE"))
    args = parser.parse_args()
    if args.plot_saved:
        plot(*read(args.plot_saved[0]), args.plot_saved[1])
    if args.summaries:
        if len(args.summaries) != 2:
            parser.error("give two summaries: serial, then parallel")
        rows, jobs = rows_of(*args.summaries)
        if args.csv:
            write(rows, jobs, args.csv)
        if args.plot:
            plot(rows, jobs, args.plot)
