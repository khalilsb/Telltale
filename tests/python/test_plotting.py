from itertools import combinations

import numpy as np
import pytest

from aeroflow import plotting

# Severe dichromacy in linear RGB (Machado, Oliveira and Fernandes, 2009).
VISION = {"normal": np.eye(3),
          "protan": [[.152286, 1.052583, -.204868], [.114503, .786281, .099216], [-.003882, -.048116, 1.051998]],
          "deutan": [[.367322, .860646, -.227968], [.280085, .672501, .047413], [-.011820, .042940, .968881]]}


def linear(color):
    c = np.array([int(color[i:i+2], 16) for i in (1, 3, 5)])/255
    return np.where(c <= .04045, c/12.92, ((c+.055)/1.055)**2.4)


def oklab(rgb):
    lms = np.array([[.4122214708, .5363325363, .0514459929], [.2119034982, .6806995451, .1073969566],
                    [.0883024619, .2817188376, .6299787005]])@np.clip(rgb, 0, 1)
    return np.array([[.2104542553, .7936177850, -.0040720468], [1.9779984951, -2.4285922050, .4505937099],
                     [.0259040371, .7827717662, -.8086757660]])@np.cbrt(lms)


def test_greys_have_no_hue():
    for level in (1., .2):
        np.testing.assert_allclose(oklab(np.full(3, level))[1:], 0, atol=1e-4)


@pytest.mark.parametrize("vision,floor", [("normal", 15), ("protan", 8), ("deutan", 8)])
def test_neighbouring_series_stay_distinct(vision, floor):
    points = [oklab(np.array(VISION[vision])@linear(c)) for c in plotting.SERIES]
    for a, b in zip(range(len(points)), range(1, len(points))):
        assert 100*np.linalg.norm(points[a]-points[b]) >= floor, (plotting.SERIES[a], plotting.SERIES[b])
    # The first three are used together most often, in any arrangement.
    for a, b in combinations(range(3), 2):
        assert 100*np.linalg.norm(points[a]-points[b]) >= floor, (plotting.SERIES[a], plotting.SERIES[b])


def test_series_are_readable_on_white():
    for color in (*plotting.SERIES, plotting.INK, plotting.MUTED, plotting.ALERT):
        luminance = np.array([.2126, .7152, .0722])@linear(color)
        assert 1.05/(luminance+.05) >= 3, color


def test_saved_figure_records_its_origin(tmp_path, monkeypatch):
    monkeypatch.setattr("sys.argv", [str(plotting.ROOT/"verification"/"probe.py"), "build/run"])
    plt = plotting.pyplot()
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    plotting.save(fig, tmp_path/"new"/"probe.png")
    origin = plotting.origin(tmp_path/"new"/"probe.png")
    assert origin["Source"] == "verification/probe.py build/run"
    assert origin["Software"].startswith("Telltale ")


def test_saved_figure_keeps_its_title_and_note(tmp_path):
    from PIL import Image
    plt = plotting.pyplot()
    heights = []
    for title in (None, "A title above the axes"):
        fig, ax = plt.subplots(figsize=(4, 3))
        ax.plot([0, 1], [0, 1])
        if title:
            fig.text(.1, 1.08, title)
        plotting.save(fig, tmp_path/"probe.png")
        with Image.open(tmp_path/"probe.png") as image:
            heights.append(image.height)
    assert heights[1] > heights[0]+.05*3*plotting.DPI


def test_note_stays_clear_of_an_outside_legend(tmp_path, monkeypatch):
    import numpy as np
    from PIL import Image
    plt = plotting.pyplot()

    def rows(note):
        fig, ax = plt.subplots(figsize=(4, 3), layout="constrained")
        ax.plot([0, 1], [0, 1], label="a long label that reaches the right edge")
        fig.legend(loc="outside lower right")
        if not note:
            monkeypatch.setattr(fig, "text", lambda *a, **k: None)
        plotting.save(fig, tmp_path/"probe.png")
        with Image.open(tmp_path/"probe.png") as image:
            dark = (np.asarray(image.convert("L")) < 200).any(axis=1)
        return np.flatnonzero(np.diff(dark.astype(int)) == 1).size

    # The note must add its own band of ink below the legend.
    assert rows(True) == rows(False)+1


@pytest.mark.parametrize("legend", [
    {"loc": "outside lower center"},
    {"loc": "upper center", "bbox_to_anchor": (.5, .9)},
    {"loc": "lower right"},
])
def test_saving_does_not_move_legends(tmp_path, legend):
    plt = plotting.pyplot()
    fig, ax = plt.subplots(figsize=(4, 3), layout="constrained" if "outside" in legend["loc"] else None)
    ax.plot([0, 1], [0, 1], label="line")
    ax.set_xlabel("x")
    fig.text(.1, 1.08, "A title above the page")
    box = fig.legend(**legend)
    offsets = []

    def record(event):
        offsets.append((box.get_window_extent().p0-ax.get_window_extent().p0)/fig.dpi)

    fig.canvas.mpl_connect("draw_event", record)
    plotting.save(fig, tmp_path/"probe.png")
    assert len(offsets) >= 2
    assert abs(offsets[-1]-offsets[0]).max() < .02
