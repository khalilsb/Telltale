"""One style for every figure, with the plot's origin recorded in the file.

Assign SERIES in order. ALERT marks failures only. `save` writes the command
and source revision into the PNG metadata (read it with `origin`) and prints
the script and revision in small type below the figure.
"""
from functools import lru_cache
from pathlib import Path
import subprocess
import sys

BLUE, ORANGE, TEAL, PURPLE, GOLD = SERIES = ("#185689", "#ba5521", "#008474", "#824e95", "#996700")
INK, MUTED, GRID, ALERT = "#202e39", "#5b6b78", "#dce2e6", "#b3261e"
ROOT = Path(__file__).resolve().parents[2]
DPI = 160


def style():
    from cycler import cycler
    return {"axes.prop_cycle": cycler(color=SERIES), "axes.spines.top": False, "axes.spines.right": False,
            "axes.axisbelow": True, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "axes.titlesize": 11,
            "font.size": 10, "grid.color": GRID, "grid.linewidth": .8, "legend.fontsize": 9,
            "lines.linewidth": 2, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED}


def pyplot():
    """Return pyplot on the file-only backend with the shared style applied."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update(style())
    return plt


@lru_cache
def revision():
    try:
        proc = subprocess.run(["git", "describe", "--always", "--dirty"], cwd=ROOT,
                              capture_output=True, text=True, check=True)
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    return proc.stdout.strip()


def command():
    """The running command, with paths relative to the repository."""
    words = []
    for word in sys.argv:
        path = Path(word)
        if path.is_absolute() and path.is_relative_to(ROOT):
            word = path.relative_to(ROOT).as_posix()
        words.append(word.replace("\\", "/"))
    return " ".join(words)


def save(fig, path):
    import matplotlib.pyplot as plt
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    script = Path(sys.argv[0]).name or "interactive"
    # Lay the figure out once and keep that layout. Figure legends are anchored
    # to the page, which the tight crop moves, so restate each anchor in figure
    # coordinates. The note then goes below everything already drawn.
    fig.canvas.draw()
    for legend in fig.legends:
        anchor = legend.get_bbox_to_anchor().transformed(fig.transFigure.inverted())
        legend.set_bbox_to_anchor(anchor.bounds, transform=fig.transFigure)
    fig.set_layout_engine("none")
    bottom = fig.get_tightbbox().y0/fig.get_figheight()
    fig.text(.995, min(0., bottom)-.012, f"{script}  |  plot code {revision()}", ha="right", va="top",
             fontsize=7, color=MUTED)
    fig.savefig(path, dpi=DPI, facecolor="white", bbox_inches="tight", pad_inches=.12,
                metadata={"Source": command(), "Software": f"Telltale {revision()}"})
    plt.close(fig)
    print(path)


def origin(path):
    """Return the recorded command and revision of a saved figure."""
    from PIL import Image
    with Image.open(path) as image:
        return {key: image.info.get(key) for key in ("Source", "Software")}
