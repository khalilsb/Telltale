# Limits for the slope of the mean line in the lattice

Set on 20 December 2026 ([issue #85](https://github.com/khalilsb/Telltale/issues/85)) and committed before the change was written
or run. The developer set them, and the owner has not reviewed them.

The lattice took the slope of the mean line from the straight line between a panel's front and back edges. The flow
condition now uses the slope at the control point itself. Nodes, vortices and control points stay where they are.

| Check | Limit |
|---|---|
| Wings without camber: output of `aero-wing` | byte-identical |
| Parabolic mean line of small camber in two dimensions, 1, 2, 4 and 8 panels: zero-lift angle, against thin-section theory | relative error below 1e-6 |
| NACA 24xx in two dimensions, 4 panels or more: zero-lift angle, against thin-section theory (−2.077°) | within 2% |
| Rectangular NACA 24xx wing of aspect ratio 6 at 4°: lift with 4 panels along the chord, against 32 | within 1% |
| The independent ring-vortex lattice, with the same normals: circulation on the cranked, cambered wing | relative difference below 1e-10 |
| Near-field against far-field forces on the cranked, cambered wing | the limits already in `lifting_line.py` |

The zero-lift angles with 1 and 2 panels, the pitching moment and the root bending are reported without a limit. A NACA mean line
has a kink in its curvature at the position of maximum camber, so few panels are not exact on it.

Every result is reported whether or not it meets its limit, and nothing is tuned to it.
