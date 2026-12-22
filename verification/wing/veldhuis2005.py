"""Reads the measured profiles of fig. 6.60 of Veldhuis (2005) into prowim-slipstream.csv. (#81, piece 2)

L. L. M. Veldhuis, Propeller Wing Aerodynamic Interference, thesis, TU Delft, 2005, fig. 6.60 on page 232: the total pressure rise
and the tangential velocity behind the propeller of PROWIM, against r/R, at 4 degrees, 63 mm (0.266 D) behind the disc, on the
nacelle's outboard and inboard sides. The open circles are the measurements and the solid ones the thesis's fitted function; only
the open circles are read.

The scan is too large to keep here. Its pages are CCITT images, which PIL decodes once each stream is wrapped in a TIFF header; the
figure is image 247. Each of the four panels is calibrated on its grid: the long lines of the frame and the grid are found by
counting dark pixels along each row and column, and given the values printed on the axes. A marker is about 13 pixels across.
The solid markers are found first, as dark discs. An open circle is a ring of dark pixels with a white middle, tested only on
the pixels outside the solid markers, since many open circles lie partly under one. An open circle hidden wholly under a solid
one is lost, so some radii are missing from the table. Only r/R from 0.45, inside which the nacelle spoils the measurements, to
0.99, beyond which the curves meet the frame, is read, and points in the legend are dropped. Two open circles at the inboard
edge, broken in the scan, are given by eye and moved to the best ring within 4 pixels. Every point is drawn on a copy of the
page (--overlay), and was checked there by eye.

    python veldhuis2005.py veldhuis-2005.pdf [--out prowim-slipstream.csv] [--overlay overlay.png]
"""
import argparse
import io
import re
import struct
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

PAGE = 247
FIRST = 0.45  # inside this radius the nacelle spoils the measurements, and the thesis replaces them; they are not read
LAST = 0.99   # the outermost open circles lie at 0.987; beyond, the curves meet the frame and make false rings
# Open circles the scan breaks too much to be found, as (side, quantity, r/R, value) read by eye; each is moved to the best ring
# within 4 pixels.
BY_EYE = [("inboard", "dpt_pa", 0.985, 50), ("inboard", "vt_ms", 0.985, -0.35)]
# name, quantity, box (left, top, right, bottom) around the frame in pixels, x values of the vertical lines, y values of the
# horizontal lines (top to bottom), legend box to drop.
PANELS = [
    ("outboard", "dpt_pa", (262, 650, 842, 1102), [.2, .4, .6, .8, 1.], [1500, 1000, 500, 0, -500, -1000], (528, 970, 786, 1058)),
    ("inboard", "dpt_pa", (1064, 650, 1644, 1102), [.2, .4, .6, .8, 1.], [1500, 1000, 500, 0, -500, -1000], (1335, 977, 1585, 1062)),
    ("outboard", "vt_ms", (243, 1273, 843, 1717), [.2, .4, .6, .8, 1.], [8, 6, 4, 2, 0, -2], (512, 1592, 770, 1685)),
    ("inboard", "vt_ms", (1046, 1273, 1644, 1717), [.2, .4, .6, .8, 1.], [8, 6, 4, 2, 0, -2], (1308, 1588, 1570, 1680)),
]


def page(pdf, index):
    """The index-th image of the file, decoded."""
    data = pdf.read_bytes()
    images = [m.group(1) for m in re.finditer(rb"\d+ 0 obj(.*?)endobj", data, re.S) if re.search(rb"/Subtype ?/Image", m.group(1))]
    body = images[index]
    head, start = body[:body.find(b"stream")], body.find(b"stream")+6
    start += 2 if body[start:start+2] == b"\r\n" else 1
    raw = body[start:body.rfind(b"endstream")].rstrip(b"\r\n")
    width, height = (int(re.search(key+rb" (\d+)", head).group(1)) for key in (rb"/Width", rb"/Height"))
    k = re.search(rb"/K (-?\d+)", head)
    group = 4 if k and int(k.group(1)) < 0 else 3
    tags = sorted([(256, 4, width), (257, 4, height), (258, 3, 1), (259, 3, group), (262, 3, 1 if b"/BlackIs1 true" in head else 0),
                   (273, 4, 0), (277, 3, 1), (278, 4, height), (279, 4, len(raw))] + ([(292, 4, 0)] if group == 3 else []))
    offset = 8+2+12*len(tags)+4
    ifd = struct.pack("<H", len(tags))
    for tag, kind, value in tags:
        value = offset if tag == 273 else value
        ifd += struct.pack("<HHI", tag, kind, 1)+(struct.pack("<HH", value, 0) if kind == 3 else struct.pack("<I", value))
    image = Image.open(io.BytesIO(b"II*\x00"+struct.pack("<I", 8)+ifd+b"\x00\x00\x00\x00"+raw))
    image.load()
    return image.convert("L")


def lines(dark, axis, values):
    """Pixel positions of the long lines along `axis` (0: rows, horizontal lines; 1: columns, vertical lines), one per value."""
    counts = dark.sum(axis=1-axis)
    long = np.flatnonzero(counts > 0.4*dark.shape[1-axis])
    groups = np.split(long, np.flatnonzero(np.diff(long) > 2)+1)
    found = np.array([float(g.mean()) for g in groups if len(g)])
    # The grid is evenly spaced between the two edges of the frame; the legend's edges are long lines too, and are not taken.
    expected = np.linspace(found[0], found[-1], len(values))
    snapped = [found[np.argmin(np.abs(found-e))] for e in expected]
    if max(abs(s-e) for s, e in zip(snapped, expected)) > 2:
        raise SystemExit(f"the lines {found} are not an even grid of {len(values)}")
    return snapped


def disc(radius):
    r = int(np.ceil(radius))
    y, x = np.mgrid[-r:r+1, -r:r+1]
    return np.hypot(x, y)


def peaks_of(score, threshold):
    peaks = (score == ndimage.maximum_filter(score, size=7)) & (score > threshold)
    labels, n = ndimage.label(peaks)
    return ndimage.center_of_mass(peaks, labels, range(1, n+1))


def solid(dark, core=5.0, cover=7.0):
    """Where the solid markers lie: discs dark to `core` pixels from the centre, each widened to `cover`."""
    d = disc(core)
    kernel = (d <= core).astype(float)
    centres = peaks_of(ndimage.correlate(dark.astype(float), kernel/kernel.sum(), mode="constant"), 0.97)
    mask = np.zeros_like(dark)
    yy, xx = np.mgrid[:dark.shape[0], :dark.shape[1]]
    for cy, cx in centres:
        r = int(cover)+1
        y0, y1, x0, x1 = max(int(cy)-r, 0), int(cy)+r+1, max(int(cx)-r, 0), int(cx)+r+1
        mask[y0:y1, x0:x1] |= np.hypot(yy[y0:y1, x0:x1]-cy, xx[y0:y1, x0:x1]-cx) <= cover
    return mask


def markers(dark, clean, ring=(5.0, 6.8), middle=3.5, sectors=16, gaps=3, seen=0.3):
    """Centres of open circles. The ring of an open circle is 5 to 6.8 pixels from its centre, with white inside 3.5 pixels.
    Many lie partly under a solid marker, so the solid markers are found first and the test uses only the pixels outside them:
    at least `seen` of the ring must be outside, all but `gaps` of the `sectors` that hold such pixels must hold a dark one (the scan breaks some rings), half
    of them must be dark, and the middle, where it is outside, must be white. The middle is tested on `clean`, the panel
    without its grid, since a grid line may cross an open circle."""
    known = ~solid(dark)
    d = disc(ring[1])
    band = (d >= ring[0]) & (d <= ring[1])
    annulus, inner = band.astype(float), (d <= middle).astype(float)
    def sum_over(image, kernel):
        return ndimage.correlate(image.astype(float), kernel, mode="constant")
    band_known, band_dark = sum_over(known, annulus), sum_over(dark & known, annulus)
    middle_known, middle_dark = sum_over(known, inner), sum_over(clean & known, inner)
    fraction = np.where(band_known >= seen*annulus.sum(), band_dark/np.maximum(band_known, 1), 0)
    fraction = np.where(middle_dark <= 0.1*np.maximum(middle_known, 1), fraction, 0)
    r = int(np.ceil(ring[1]))
    y, x = np.mgrid[-r:r+1, -r:r+1]
    sector = (np.floor((np.arctan2(y, x)+np.pi)/(2*np.pi)*sectors).astype(int)) % sectors
    out = []
    for cy, cx in peaks_of(fraction, 0.5):
        iy, ix = int(round(cy)), int(round(cx))
        if iy < r or ix < r or iy+r >= dark.shape[0] or ix+r >= dark.shape[1]:
            continue
        k = known[iy-r:iy+r+1, ix-r:ix+r+1] & band
        if len(set(sector[k])-set(sector[k & dark[iy-r:iy+r+1, ix-r:ix+r+1]])) <= gaps:
            out.append((cy, cx))
    return out, fraction


def refined(fraction, row, column, reach=4):
    """The best ring within `reach` pixels of a position found by eye, for the rings the scan breaks too much to be found."""
    r0, c0 = int(round(row)), int(round(column))
    window = fraction[r0-reach:r0+reach+1, c0-reach:c0+reach+1]
    i, j = np.unravel_index(np.argmax(window), window.shape)
    if window[i, j] < 0.35:
        raise SystemExit(f"no ring near the position given by eye at ({row:.0f}, {column:.0f})")
    return r0-reach+i, c0-reach+j


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("prowim-slipstream.csv"))
    parser.add_argument("--overlay", type=Path)
    args = parser.parse_args()
    image = page(args.pdf, PAGE)
    dark = np.asarray(image) < 128
    overlay = image.convert("RGB")
    draw = ImageDraw.Draw(overlay)
    rows = []
    for side, quantity, (left, top, right, bottom), xs, ys, legend in PANELS:
        box = dark[top:bottom, left:right]
        columns = lines(box, 1, xs)
        heights = lines(box, 0, ys)
        to_x = np.polyfit(np.array(columns)+left, xs, 1)
        to_y = np.polyfit(np.array(heights)+top, ys, 1)
        clean = box.copy()
        for x in columns:
            clean[:, max(int(round(x))-2, 0):int(round(x))+3] = False
        for y in heights:
            clean[max(int(round(y))-2, 0):int(round(y))+3, :] = False
        found, fraction = markers(box, clean)
        by_eye = []
        for s, q, r, value in BY_EYE:
            if (s, q) == (side, quantity):
                # pixel position from the calibration, inverted
                px, py = (r-to_x[1])/to_x[0], (value-to_y[1])/to_y[0]
                by_eye.append(refined(fraction, py-top, px-left))
        for row, column in found+by_eye:
            py, px = row+top, column+left
            if legend[0] <= px <= legend[2] and legend[1] <= py <= legend[3]:
                continue
            r, value = np.polyval(to_x, px), np.polyval(to_y, py)
            if not (FIRST <= r <= LAST and ys[-1] < value < ys[0]):
                continue
            rows.append((side, quantity, r, value))
            draw.ellipse((px-7, py-7, px+7, py+7), outline=(255, 0, 0), width=2)
        for x in columns:
            draw.line((x+left, top, x+left, bottom), fill=(0, 160, 0))
        for y in heights:
            draw.line((left, y+top, right, y+top), fill=(0, 160, 0))
    if args.overlay:
        overlay.save(args.overlay)
    rows.sort()
    with open(args.out, "w", encoding="utf-8", newline="\n") as f:
        f.write("# Veldhuis (2005), fig. 6.60: measured total pressure rise (Pa) and tangential velocity (m/s) behind the propeller of\n"
                "# PROWIM at 4 deg, 63 mm (0.266 D) behind the disc, q = 1500 Pa, on each side of the nacelle. The open circles only,\n"
                "# read by veldhuis2005.py; see slipstream-limits.md.\n")
        f.write("side,quantity,r_over_R,value\n")
        for side, quantity, r, value in rows:
            f.write(f"{side},{quantity},{r:.4f},{value:.4g}\n")
    for side in ("outboard", "inboard"):
        for quantity in ("dpt_pa", "vt_ms"):
            print(side, quantity, sum(1 for s, q, *_ in rows if s == side and q == quantity), "points")


if __name__ == "__main__":
    main()
