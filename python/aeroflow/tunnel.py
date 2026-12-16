"""Lift interference of a closed rectangular wind tunnel, by images of the wing.

Solid walls turn the flow a lifting wing would set up in free air. The method of images
puts copies of the wing outside the tunnel so that no flow crosses a wall. A wall normal
to the span mirrors the wing with the same lift. A wall above or below it, normal to the
lift, mirrors it with the opposite lift. The images raise the incidence the wing feels.

Axes as in aeroflow.wing: x downstream, y along the span, z along the lift. The wing is
replaced by one horseshoe vortex per strip, its bound vortex on the quarter-chord line and
its legs along x. The free-stream speed is 1.
"""
from dataclasses import dataclass
import math

import numpy as np


@dataclass
class Tunnel:
    """A tunnel whose walls are at y = 0 and y = height, or y = +-height/2 (no floor
    mount), and at z = +-width/2. A semispan wing stands on the floor, y = 0, which is
    its plane of symmetry; pass it as the full wing with its mirror image."""
    height: float
    width: float
    semispan: bool = True

    @property
    def period(self):
        """Distance between same-sign images along the span."""
        return 2*self.height if self.semispan else self.height


def upwash(tunnel, edges, circulation, points, *, bound_x=.25, span_images=120, lift_images=16):
    """Upwash of the images alone at points (x, y) on z = 0, for a unit stream.

    `edges` are the strip edges across the whole span and `circulation` the strips'.
    The images are at y + n period, z = m width with sign (-1)^m, (n, m) != (0, 0).
    The sum over m alternates, so its last term is halved. With that, the rows cancel far
    along the span, and the sum over n needs no tail as long as its reach,
    span_images*period, is several times lift_images*width."""
    edges, circulation = np.asarray(edges, float), np.asarray(circulation, float)
    points = np.atleast_2d(np.asarray(points, float))
    # The trailing vortex from edge k carries the drop in circulation across it, downstream.
    shed = np.concatenate([[0.], circulation])-np.concatenate([circulation, [0.]])
    out = np.zeros(len(points))
    n = np.arange(-span_images, span_images+1)*tunnel.period
    for m in range(-lift_images, lift_images+1):
        sign = (-1.)**m*(.5 if abs(m) == lift_images else 1.)
        z = -m*tunnel.width                   # the point's height above this row of images
        shift = n[n != 0] if m == 0 else n
        for i, (px, py) in enumerate(points):
            x = px-bound_x
            y = py-edges[:, None]-shift[None, :]
            r2 = y*y+z*z
            r = np.sqrt(x*x+r2)
            # Trailing legs: vorticity along +x gives w = -v_theta component = strength*y/(...)
            legs = shed[:, None]*y/(4*math.pi*r2)*(1+x/r)
            # Bound vortices along +y from edge k to k+1: w = -G x/(4 pi (x^2+z^2)) [y/r].
            d2 = x*x+z*z
            ends = y/r
            bound = -circulation[:, None]*x/(4*math.pi*d2)*(ends[:-1]-ends[1:]) if d2 > 0 else 0.
            out[i] += sign*(legs.sum()+np.sum(bound))
    return out


def small_wing_factor(tunnel):
    """delta in w/U = delta S CL / C for a vanishingly small wing in the middle of the
    tunnel, at its bound vortex; C is the tunnel's cross-section."""
    span = 1e-4*min(tunnel.height, tunnel.width)
    w = upwash(tunnel, [-span/2, span/2], [1.], [(.25, 0.)])[0]
    return w*tunnel.height*tunnel.width/(2*span)          # S CL = 2 G b / U
