"""Reads Lan's points ("Present Method") from fig. 5.3 of the scanned report into lan1974-fig5-3.csv. (#81)

C. E. Lan, An analytical investigation of wing-jet interaction, NASA CR, University of Kansas, April 1974, NTRS 19740013520.
The scan is too large to keep here. Its pages are CCITT images, which PIL decodes once each stream is wrapped in a TIFF header.
The figure is the 41st image (index 40). Each axis is calibrated by a straight line through its ticks, found by eye on the page:
y/R_j = 0 to 4 at columns 301, 698.5, 1095.5, 1493.5 and 1892.5, and the ratio 0.25 to -0.05 at rows 296 to 1493.5. Each
marker is a ring with a dot in it. Circles are fitted to its inner and its outer edge, along 360 rays from the centre, and the
rays that meet the dot or a curve of the figure are trimmed away. The two fits agree within 0.5 pixel at every marker: 0.0013 in
y/R_j and 0.00013 in the ratio.

    python lan1974.py lan-1974-wing-jet.pdf [--out lan1974-fig5-3.csv]
"""
import argparse
import io
import re
import struct
from pathlib import Path

import numpy as np
from PIL import Image

PAGE = 40
X_TICKS = ([0, 1, 2, 3, 4], [301, 698.5, 1095.5, 1493.5, 1892.5])
Y_TICKS = ([.25, .2, .15, .1, .05, 0, -.05], [296, 495.5, 695.5, 895, 1093, 1292.5, 1493.5])
ROUGH = [(.15, .136), (.50, .127), (.85, .104), (1.11, .051), (1.45, .039), (1.97, .030), (2.67, .022), (3.50, .017)]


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
    return np.array(image.convert("L")) < 128


def circle(points):
    """Least-squares circle, refitted without the points far from it."""
    keep = np.ones(len(points), bool)
    for _ in range(6):
        q = points[keep]
        s = np.linalg.lstsq(np.column_stack([2*q[:, 0], 2*q[:, 1], np.ones(len(q))]), (q**2).sum(1), rcond=None)[0]
        x, y = s[:2]
        r = np.sqrt(s[2]+x*x+y*y)
        off = np.abs(np.hypot(points[:, 0]-x, points[:, 1]-y)-r)
        keep = off < max(.75, 2.5*np.median(off[keep]))
    return x, y, r


def ring(dark, cx, cy):
    """Inner and outer edge of the dark run that crosses 7 pixels from (cx, cy), along each ray."""
    inner, outer, steps = [], [], np.arange(0, 16, .1)
    for t in np.linspace(0, 2*np.pi, 360, endpoint=False):
        c, s = np.cos(t), np.sin(t)
        run = [dark[int(round(cy+d*s)), int(round(cx+d*c))] for d in steps]
        if not run[70]:
            continue
        i = j = 70
        while i > 0 and run[i-1]:
            i -= 1
        while j < len(run)-1 and run[j+1]:
            j += 1
        inner.append((cx+steps[i]*c, cy+steps[i]*s))
        outer.append((cx+steps[j]*c, cy+steps[j]*s))
    return np.array(inner), np.array(outer)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("lan1974-fig5-3.csv"))
    args = parser.parse_args()
    dark = page(args.pdf, PAGE)
    px, py = np.polyfit(*X_TICKS, 1), np.polyfit(*Y_TICKS, 1)
    rows = []
    for y, ratio in ROUGH:
        cx, cy = np.polyval(px, y), np.polyval(py, ratio)
        for _ in range(3):
            inner, outer = ring(dark, cx, cy)
            (xi, yi, _), (xo, yo, _) = circle(inner), circle(outer)
            cx, cy = (xi+xo)/2, (yi+yo)/2
        apart = np.hypot(xi-xo, yi-yo)
        if apart > .5:
            raise SystemExit(f"the fits of the marker near y/R_j = {y} are {apart:.2f} pixels apart")
        rows.append(((cx-px[1])/px[0], (cy-py[1])/py[0]))
    with args.out.open("w", newline="", encoding="utf-8") as out:
        out.write("# Lan (1974), fig. 5.3, the points of his method: span loading added by a centred round jet over that of strip\n"
                  "# theory. A = 5.25, D/c = 0.6, mu = V0/Vs = 0.735, no rotation. Read by lan1974.py; see slipstream-limits.md.\n"
                  "y_over_radius,ratio\n")
        for y, ratio in rows:
            out.write(f"{y:.4f},{ratio:.4f}\n")


if __name__ == "__main__":
    main()
