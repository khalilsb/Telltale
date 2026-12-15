# 10. Comparison with measurements

Chapters 1 to 9 check that the code solves its equations. This chapter checks whether
those equations describe a real airfoil. It compares NACA 0012 with wind-tunnel data at
the same Reynolds number and trip position. Every error is model minus measurement, and
the points where the model stops are counted, not dropped.

## Data

| Source | What | Conditions |
|---|---|---|
| Ladson, NASA TM 4074, 1988 | Lift and drag | Re = 6 million, M = 0.15. Grit strips 0.01c wide at x/c = 0.05 on both sides; No. 80, 120 and 180 grit |
| Ladson, Hill and Johnson, NASA TM 100526, 1987 | Pressure | Re = 9 million, M = 0.3, tripped |
| Gregory and O'Reilly, R&M 3726, 1970 | Upper-surface pressure | Re = 2.88 million, low speed, tripped |

The files are copied unchanged from the
[NASA Turbulence Modeling Resource](https://tmbwg.github.io/turbmodels/naca0012_val.html)
into `verification/airfoil/experiment/`. Ladson repeated each condition with three grit
sizes. The spread between them is the measurement scatter, and no agreement can be claimed
below it. In drag it is 1% at 0° and up to 8% at 4°.

## Held-back points

Points can be tuned without meaning to: a setting gets chosen because it matched. To guard
against that, the data were split before any Telltale result was compared with them. The
split was committed first, and it is in `verification/airfoil/experiment/README.md`.

- **Development set**, run freely while the comparison was built: No. 80 grit at
  −4°, −2°, 0°, 2° and 4°, and Gregory's pressure at 0°.
- **Held-back set**, run once after the settings were frozen in a commit: No. 80 grit at 6°
  and 8°, every No. 120 and No. 180 grit point up to 8.3°, and Ladson's pressure at
  9 million.

## Model and frozen settings

The model is the one-way boundary layer of [chapter 6](06-boundary-layers.md). It solves
the inviscid outer flow, marches each layer from stagnation, and takes drag from the
momentum deficit at the trailing edge with the Squire–Young formula
([chapter 7](07-viscous-wake.md)). There is no displacement feedback, so **lift and
pressure are inviscid**.

| Setting | Value |
|---|---|
| Section | NACA 0012 with the closed trailing edge, 1,024 panels |
| Grid | 320 × 320 over 2.5 chords, square-root nose fit, free air |
| Trip | `trip_x_over_c = 0.05` on each side, 0.01c transition length |
| Turbulent model | Transported energy and shear lag |
| Compressibility | None. Lift and pressure are also compared after a Prandtl–Glauert factor $1/\sqrt{1-M^2}$ |

Wind-tunnel strips sit at a fixed x/c, not at a fixed distance from stagnation. The trip
option `trip_x_over_c` follows them. On each side, it finds where the wall first reaches
$x = x_{\text{nose}} + 0.05\,c$, and measures the surface distance to that point from the
converged stagnation point. At 4° that gives 0.077c on the upper side and 0.052c on the
lower side.

On the development set, going from 240² to 480² changes drag by at most 0.5% and lift by
0.1%, so the grid is not what limits the comparison.

## Results

![Development set](../figures/ladson-development.png)

![Held-back set](../figures/ladson-held-back.png)

| Set | Points | Stopped | Drag error, mean (range) | Lift error, range |
|---|---:|---:|---:|---:|
| Development | 5 | 0 | −2.1% (−5.6% to 0.0%) | +8% to +17% |
| Held back | 18 | 6 | −2.2% (−6.3% to +1.1%) | +6% to +16% |

Lift errors are relative, and only shown where $|C_L| > 0.05$. The tables of every point
are in `verification/airfoil/ladson-development.csv` and `ladson-held-back.csv`.

**Drag.** Up to 4° the model is 2% low on average. It lies inside the spread of the three grit
sizes at −2° and 4°. At −4°, 0° and 2° it is 1.7%, 2.1% and 2.5% below the lowest of the three.

**Lift.** The model's lift slope is 0.121 per degree, and the measurements fit 0.109 per
degree: 11% lower. A Prandtl–Glauert factor at M = 0.15 would add another 1%. The measurements
also cross zero lift at about +0.07° rather than 0°, and that offset is most of the error at
2°. The remaining gap is what displacement feedback should close: the boundary layer
thickens toward the trailing edge, decambers the section, and lowers its lift. A one-way
model cannot capture that. The coupled Joukowski runs lose 2% of lift this way
([chapter 8](08-coupling.md#from-0-to-5)). How much a coupled NACA 0012 loses is the next
measurement to make.

**Pressure.** At 0° the model matches the measured pressure between 5% and 95% of chord. The
root-mean-square difference there is 0.012 on each side of Ladson's 9 million data, and 0.012
against Gregory and O'Reilly. Over all points it is 0.022 on the upper side and 0.013 on the
lower side for Ladson, and 0.063 for Gregory. The extra comes from the first 5% of chord.
There, pressure falls from 1 to −0.4 within 0.05c, so a small error in a tap's position, or
in reading Gregory's photocopied plot, becomes a large pressure difference.
A Prandtl–Glauert factor for Ladson's M = 0.3 makes the upper side worse, 0.029. The tunnel
model's aspect ratio was only 1.33, and the source warns that the flow may not have been
two-dimensional.

The first held-back run split Ladson's pressure file at the wrong place. The file runs from
the trailing edge forward along the lower side, then back along the upper side, and the
script had assumed the opposite. The fix changed only how the file is read. The model and
its settings did not change, and the numbers above are from the corrected reading.

**Stopped points.** All six held-back points at 6° and 8° stop in the boundary layer:

```text
upper side, 0.0765 chords from stagnation: laminar separation before or at trip
```

The upper-side pressure rise behind the suction peak separates the laminar layer before it
reaches the strip at x/c = 0.05. In the tunnel, the layer at 6 million most likely becomes
turbulent on its own before that point, and the model has no natural transition. Predicting
transition is [issue #16](https://github.com/khalilsb/Telltale/issues/16). Until then the
model cannot reach these angles with this trip.

## What this does not show

- Lift with displacement feedback. Coupling an airfoil with a finite trailing-edge angle
  needs a Kutta condition that allows for sources at the edge. Today's only allows for them
  at the Joukowski cusp ([issue #27](https://github.com/khalilsb/Telltale/issues/27)).
- Compressibility beyond a correction factor. See [issue #9](https://github.com/khalilsb/Telltale/issues/9).
- Anything above 4°, as explained above.

## Code and checks

| Part | Location |
|---|---|
| Data and the held-back split | `verification/airfoil/experiment/` |
| Comparison | `verification/airfoil/ladson.py` |
| Trips at a chordwise position | `aero::trip_arcs_at_x` in `src/fixed_trip.cpp` |

The CTests `naca0012-ladson` and `naca0012-ladson-held-back` run both sets. They record
every signed error in the [verification report](../verification.md), with no pass limit,
because they are measurements of the model, not tests of the code.
