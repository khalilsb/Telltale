# 10. Comparison with measurements

Chapters 1 to 9 check that the code solves its equations. This chapter checks whether
those equations describe a real airfoil and a real wing. It makes five comparisons:

- NACA 0012 lift, drag and pressure against wind-tunnel data at the same Reynolds number
  and trip position.
- Where the laminar layer of the NLF(1)-0416 becomes turbulent, against the transition
  positions measured on it with no trip.
- The load along the span of a rectangular NACA 0012 wing, against pressures measured on a
  wing standing on a tunnel floor.
- The lift slope of seven tapered wings with thick cambered sections, against forces measured
  in a tunnel whose wall corrections are stated.
- The lift slope of the sections of those wings, against the same sections measured in two dimensions.

Every error is model minus measurement, and the points where the model stops are counted,
not dropped. In the first three, some measurements were held back until the settings were frozen.
In the last two the limits and settings were committed before the first run.

## NACA 0012 lift and drag

### Data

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

### Held-back points

Points can be tuned without meaning to: a setting gets chosen because it matched. To guard
against that, the data were split before any Telltale result was compared with them. The
split was committed first, and it is in `verification/airfoil/experiment/README.md`.

- **Development set**, run freely while the comparison was built: No. 80 grit at
  −4°, −2°, 0°, 2° and 4°, and Gregory's pressure at 0°.
- **Held-back set**, run once after the settings were frozen in a commit: No. 80 grit at 6°
  and 8°, every No. 120 and No. 180 grit point up to 8.3°, and Ladson's pressure at
  9 million.

### Model and frozen settings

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

### Results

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
([chapter 8](08-coupling.md#from-0-to-5)). How much NACA 0012 loses is [below](#naca-0012-with-displacement-feedback).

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
turbulent on its own before that point, and these runs have no natural transition.
Predicted transition has since been added ([chapter 6](06-boundary-layers.md#predicted-transition)),
and [below](#naca-0012-with-predicted-transition) it is used on these points. The runs of this section are unchanged.

## NACA 0012 with displacement feedback

All 23 force points were run again with the layer's displacement fed back to the outer flow
([chapter 8](08-coupling.md#a-trailing-edge-of-finite-angle)). The points and their split are
unchanged, but every one of them had been seen by then, so this is development, not a held-back
test. The settings came from convergence and from exact flows. They were committed before a coupled load was
compared with a measured one. Two things changed afterwards, both in issue #49: the layer's
speed at the trailing edge was corrected, and the four updates after the starting fit gives way take smaller
steps. The step size changes the path, not the converged answer. The numbers below are from after the change, with
those from before in brackets.

![Lift error and drag of the one-way and the coupled model](../figures/ladson-coupled.png)

| | Inviscid or one way | Coupled | Ladson |
|---|---:|---:|---:|
| Lift slope per degree, with Prandtl–Glauert | 0.122 | 0.113 (0.114) | 0.109 |
| Drag error, 17 points, mean | −2.2% (−2.1%) | −2.6% (−2.5%) | |

- **Coupling closes 66% (58%) of the gap in lift slope, with panels of 0.004 at the edge.** The coupled slope is still 4% (5%)
  above the measured one. Lift errors range from −0.016 to +0.026 (−0.020 to +0.030). Part of that is an offset: the measured lift is zero at
  about +0.07°.
- **Drag barely changes.** Each point moves by less than 1%, and the model stays about 2.6% low.
- **The six points at 6° and 8° still stop** in the one-way start, with laminar separation ahead of the trip.

What makes up the remaining 4% is not known. Candidates are the turbulent closures near the trailing edge, the
wake, which here runs straight for half a chord, and the tunnel. Resolution at the edge accounts for part of it: the
panels there were fixed at 0.004 before the comparison, and at 2° panels of 0.001 take another 0.4% off the lift, a loss that has not settled
([chapter 8](08-coupling.md#what-the-lift-loss-depends-on)). The table of every point is
`verification/airfoil/ladson-coupled.csv`.

## NACA 0012 with predicted transition

Both comparisons here were made after the fixed-trip results were known. They are development
quality: they describe the model and do not judge it, and they have no limits.

### Ladson's points again

All 23 force points were run again with transition predicted ahead of the 0.05c trip
($N_{\text{crit}}=9$, default settings). The 0.01c transition length is the frozen one, and zero is
an abrupt switch.

| Transition length | Points that ran | Mean drag error | Range | Mean at 6° (3 points) |
|---|---:|---:|---|---:|
| 0.01c | 20 | −1.2% | −6.3% to +5.8% | +4.1% |
| 0 | 20 | −0.2% | −5.2% to +7.3% | +5.4% |

- **The three points at 6° now run.** $N$ reaches 9 on the upper side at $x/c=0.030$. The layer would
  separate at 0.042, still ahead of the trip.
- **The three points at 8° still stop.** The layer separates at 0.016 with $N$ near 7. Switching to
  turbulent there (`at_laminar_separation: transition`) does not help at 8.30°: the energy and shear-lag
  march then fails near the trailing edge.
- Up to 4° nothing changes, because the trip comes first on both sides.

**The drag at 6° depends on the grid.** The runs above use 320² cells. The same point, 6.09°, on
other grids:

| Cells | Drag, length 0.01c | Drag, length 0 |
|---:|---:|---:|
| 240² | 0.00898 | 0.00909 |
| 320² | 0.00896 | 0.00907 |
| 400² | 0.00889 | 0.00899 |
| 480² | 0.00866 | stops |
| 560² | stops | stops |

The stops say `no attached energy root`, at the trailing edge. The onset moves by less than 0.001c, so
transition is not the cause. The inviscid speed falls to zero at a trailing edge with a finite angle, and
a finer grid follows it further down. The layer on the upper side is close to separation there at 6°, and
its shape factor rises with every refinement. A one-way run has nothing to relieve that pressure rise. The
errors at 6° in the table are therefore not converged: they say that the points run at 320², and no more.

TM-4074 gives no transition positions, so this is only a check on drag. The table is
`verification/airfoil/ladson-free-transition.csv`.

### Beside XFOIL

![Transition and drag on NACA 0012 beside XFOIL](../figures/naca0012-xfoil.png)

XFOIL uses the same growth rate. The polar is from airfoiltools.com: XFOIL 6.96 at 1 million,
$N_{\text{crit}}=9$, −8° to 8°. It is a secondary source, and the panels and iteration settings behind it are
not given. A point is compared only where $N$ reaches 9 with at least 0.3 in hand before laminar
separation. Each of the 63 incidences gives two sides.

| Compared at the same | Points | Median difference in $x_{\text{tr}}$ | Range |
|---|---:|---:|---|
| Incidence | 60 of 126 | −0.115c | −0.146c to −0.038c |
| Lift | 64 of 126 | −0.097c | −0.163c to −0.022c |

The section and the polar are symmetric, so each pair of points at $\pm\alpha$ is one comparison made twice.

This code's transition is always upstream. At the same lift its drag is higher by 14% at the median
within ±3°, and by 2.7% beyond, where transition is often at laminar separation in both codes. Over the whole polar
the median is 5.2%, from −1.2% to +15.6%. At zero lift the drag differs most, and the onset is at 0.55c
against XFOIL's 0.69c. The laminar layer was solved there by finite differences on the same inviscid speeds
([chapter 6](06-boundary-layers.md#the-shape-rules-on-an-airfoil)). It points to two causes:

1. **The shape rule.** The default rule gives $N=9$ at 0.553c. With the finite-difference layer, $N$ is 6.7
   at that point.
2. **The one-way edge speed.** The finite-difference layer stops at separation near 0.59c with $N$ near 8,
   so on inviscid speeds no rule can put a natural onset at 0.69c. XFOIL's layer thickens the body, and
   probably feels a weaker pressure rise. The polar holds no pressures, so this has not been checked.

At the same incidence the lift differs too: the inviscid lift slope is 12.8% above XFOIL's.
How the 0.13c at zero lift divides between these causes, and whether others such as XFOIL's own laminar
closure take part, has not been measured. That needs the coupling of
[issue #34](https://github.com/khalilsb/Telltale/issues/34). A rerun with a laminar layer that removes
the first cause is [below](#naca-0012-beside-xfoil).

## NLF(1)-0416 transition

The NLF(1)-0416 is a natural-laminar-flow section for general aviation. Somers tested it with no trip and
recorded where the layer became turbulent, at four Reynolds numbers and over most of the
lift range. This tests predicted transition: the envelope $e^N$ method of
[chapter 6](06-boundary-layers.md#predicted-transition) on a real section.

### Measurements

| Source | What | Conditions |
|---|---|---|
| Somers, NASA TP-1861, 1981 | Section coordinates, pressure orifices, and transition position against lift (Fig. 9) | Langley Low-Turbulence Pressure Tunnel, M = 0.10, R = 1, 2, 3 and 4 million, no trip |

A microphone was connected to one orifice at a time, moving aft from the leading edge, and
turbulent flow was heard as a rise in noise. So the test only places transition between two
adjacent orifices. Each measurement is a **bracket**: at a measured lift coefficient, the
last laminar orifice and the first turbulent one. On the aft part of the section the
orifices are 0.05c apart.

![The brackets read from TP-1861 Fig. 9](../figures/nlf0416-brackets.png)

The report gives Fig. 9 only as plots, so the 140 brackets were read from the scans.
Two readers, working apart, listed every symbol by eye: 278 in all, with its surface, fill
and orifice. They agreed on 274. The script `verification/airfoil/tp1861_fig9.py` then
fits each scan's axes to its grid lines and checks the readings against the scan. Each
symbol lies within 0.003c of its orifice. The fill of each symbol that no other overlaps,
236 of the 278, matches the scan. A search down every orifice column finds no solid symbol
that was missed. It pairs the symbols into brackets.
The six brackets that rest on a symbol only one reader saw, or on one hidden under another
symbol, are marked uncertain and are not scored. The figure above draws the brackets over
the scans; the details are in `verification/airfoil/experiment/README.md`.

### Development and held-back brackets

The split was chosen and committed before any Telltale result was compared with a bracket.

- **Development set**, run freely: every bracket at R = 2 and 4 million (Fig. 9b and d),
  78 brackets.
- **Held-back set**, run once after the settings, the measure of agreement and its limits
  were committed: every bracket at R = 1 and 3 million (Fig. 9a and c), 62 brackets.
  1 million is an extrapolation with more laminar separation, and 3 million lies between
  the development Reynolds numbers.

The held-back brackets were not unseen. While the comparison was planned, a prototype
outside this repository compared predictions with brackets read by eye from all four
figures, held-back ones included, at a few lift coefficients, as the README records. No
result of the committed code had been compared with a held-back bracket.

### Frozen settings

The comparison is one way. The inviscid flow sets the edge speed, and the laminar layer and
the envelope method then place the onset. There is no displacement feedback and no model
of a laminar bubble.

| Setting | Value |
|---|---|
| Edge speed | The panel method `aeroflow.panel`, 1,600 panels. The cut-cell solver takes this section turned about its trailing edge, because its lower surface rises above the chord line aft of x/c ≈ 0.80; [chapter 3](03-lift.md#nlf1-0416-in-the-cut-cell-solver) compares its edge speeds with these |
| Lift | Each bracket runs at the angle where the inviscid lift equals its measured $c_l$ |
| Layer | Each side, from stagnation to the trailing edge, replayed through `aero-verify --transition` |
| Envelope | $N_{\text{crit}} = 9$, shape `falkner_skan_wedge`, `at_laminar_separation: transition`, no trip |
| Bands, not scored | $N_{\text{crit}}$ = 7.2 and 11, and the shapes `falkner_skan_lambda` and `thwaites_fit` |

Lift is matched rather than angle because the section's inviscid zero-lift angle is
−4.53° and the measured one is about −3.8°. $N_{\text{crit}} = 9$ is XFOIL's value for an
average wind tunnel. It was not tuned, because the test does not give the tunnel's
turbulence level. At eight development conditions, going from 1,600 to 3,200 panels moves
the onset by at most 0.0007c, and by 0.001c over all 140 brackets. The coordinates have five
digits, and eight random roundings of them move the onset by up to 0.0055c at those eight
conditions.

Each prediction carries its cause. `amplification` means $N$ reached $N_{\text{crit}}$.
`laminar_separation` means the layer separated first, and the run switched to turbulent
there. An amplification onset is **clamp-driven** when more than half of $N_{\text{crit}}$
grew while the shape factor was held at the end of the Falkner–Skan table. Such an onset is
set by the clamp, not by the correlations.

### How agreement is measured

The error $d$ is the distance in x/c from the predicted onset to the nearer end of the
bracket. It is 0 inside the bracket, positive downstream of it and negative upstream.

A held-back bracket is **scored** when its reading is firm, its onset comes from
amplification without the clamp, and it is not next to the lower-surface jump described
below. The limits, approved before the held-back run, apply to
the scored brackets of each surface:

$$
\operatorname{median}|d| \le 0.025\,c, \qquad \max|d| \le 0.10\,c .
$$

A surface with fewer than five scored brackets is **not judged**. The limits allow for the
0.05c orifice spacing, a reading error of 0.02 to 0.03 in $c_l$, and how far $N_{\text{crit}}$
moves the onset.

Points where the layer separates first are not scored against the limits. They are compared
with the same brackets as a bubble of zero length, and a negative $d$ is expected there. The
code switches at separation, while the microphone hears turbulent flow only near
reattachment, downstream.

On the lower surface, transition moves from near the nose to about 0.6c over 0.3 to 0.5 in
$c_l$, at 1.3c to 1.6c per unit $c_l$. Through this **jump**, a lift error of a few
hundredths moves the onset by more than one orifice spacing, so the jump is compared in $c_l$
instead. The measured jump lies between the highest $c_l$ with transition ahead of x/c = 0.3
and the lowest with it behind. The predicted jump is the $c_l$ at which the predicted onset
crosses 0.3. Where both ends of the measured jump are known, the lower-surface brackets from
0.1 below its lower end to 0.1 above its upper end are not scored. Where only one end is
known, none is left out.

### Results

![Development set](../figures/nlf0416-development.png)

![Held-back set](../figures/nlf0416-held-back.png)

In both figures a filled circle is a scored onset, an open circle one that was set aside,
and a cross an onset at laminar separation. The thin line through each marker spans
$N_{\text{crit}}$ = 7.2 to 11. On many crosses it is too short to see.

| Set | Surface | Brackets | Amplification first | Separation first | Scored | Median $\lvert d\rvert$ | Max $\lvert d\rvert$ |
|---|---|---:|---:|---:|---:|---:|---:|
| Development | Upper | 41 | 21 | 20 | 19 | 0.046 | 0.229 |
| Development | Lower | 37 | 5 | 32 | 3 | 0 | 0.046 |
| Held back | Upper | 29 | 12 | 17 | 11 | **0.035, not met** | 0.068, met |
| Held back | Lower | 33 | 4 | 29 | 1 | not judged | not judged |

| Set | Surface | Separation first, compared | Median $d$ |
|---|---|---:|---:|
| Development | Upper | 20 | 0.000 |
| Development | Lower | 30 | −0.031 |
| Held back | Upper | 15 | −0.012 |
| Held back | Lower | 28 | −0.062 |

Set aside from scoring in the held-back set: three uncertain brackets, one clamp-driven
onset, and three lower-surface brackets near the jump. No run failed. Every point is in
`verification/airfoil/nlf0416-development.csv` and `nlf0416-held-back.csv`.

| Reynolds number | Set | Measured jump, $c_l$ | Predicted jump, $c_l$ | Error |
|---|---|---|---:|---:|
| 1 million | Held back | −0.15 to 0.08 | 0.054 | 0 |
| 2 million | Development | 0.08 to 0.21 | 0.130 | 0 |
| 3 million | Held back | below 0.319 | 0.176 | 0 |
| 4 million | Development | below 0.445 | 0.211 | 0 |

At 3 and 4 million the figure shows no bracket with transition near the nose, so only the
upper bound of the jump is known.

**Upper surface.** The held-back median of 0.035c is above its 0.025c limit, so the
comparison does not meet its tolerance there. The largest error, 0.068c, is within its
limit. The error is one-sided: only one scored onset is upstream of its bracket, by
0.001c, and eight of the eleven are downstream by more than 0.01c. The largest errors are
at high lift, where transition is near the leading edge. With $N_{\text{crit}} = 7.2$ the
onsets move 0.015c to 0.045c upstream, and the median would be 0.019c. That is not a
result: $N_{\text{crit}}$ was frozen at 9 before the run, and choosing it now, after seeing
the held-back error, would make the held-back set a development set. Where the upper layer
separates first, the switch lands within 0.012c of the bracket at the median.

**Lower surface.** Above a lift coefficient that rises with Reynolds number, from 0.32 at
1 million to 0.56 at 4 million, the model's lower layer separates at 0.56c to 0.60c, before
$N$ reaches 9. Nearly all the brackets there lie between 0.60c and 0.70c. Only at 3 and
4 million does the lowest-lift one contain the separation point. Elsewhere the switch is
upstream by 0.01c to 0.08c, which a laminar bubble from separation to reattachment would
explain, since the model has none. Only one held-back bracket is scored, so the
lower surface is not judged. The jump in $c_l$ is
predicted inside, or consistent with, the measured range at all four Reynolds numbers.

**Why the onsets are downstream.** The model's lift and pressure are inviscid. The real
boundary layer decambers the section, so the real section needs a higher angle for the same
lift: at zero lift the inviscid angle is about 0.7° lower than the measured one. At the
lower angle the pressure peak near the upper leading edge is weaker, the layer is more
stable, and $N$ grows more slowly. This is the likely cause of the downstream bias. It has
not been measured. The cut-cell solver now couples this section turned about its trailing edge
([chapter 3](03-lift.md#nlf1-0416-coupled)), but only with a fixed trip. The onsets here need
transition that moves with the coupled solution
([issue #34](https://github.com/khalilsb/Telltale/issues/34)).

A later check made the bias larger, not smaller. On these edge speeds the default shape rule puts a
given $N$ about 0.04c too far upstream
([chapter 6](06-boundary-layers.md#the-shape-rules-on-an-airfoil)). That error acts in the opposite direction to the bias seen here,
so it does not explain the bias. With a better laminar layer the bias is larger again, and most
upper-surface onsets become laminar separation
([below](#with-a-laminar-layer-with-history)).

## With a laminar layer with history

The NACA 0012 and NLF(1)-0416 comparisons above were frozen with the default shape rule, which
overpredicts $N$ on airfoils by about 30% ([chapter 6](06-boundary-layers.md#the-shape-rules-on-an-airfoil)).
[Issue #45](https://github.com/khalilsb/Telltale/issues/45) added `amplification_shape: finite_difference`, a laminar layer
whose $N$ is within 5% of a finite-difference reference
([chapter 6](06-boundary-layers.md#a-laminar-layer-with-history)), and all three comparisons were run again with
it. Every point had been seen before, so these runs are development quality. They describe the model and
have no limits. Nothing else was changed: the edge speeds, $N_{\text{crit}}=9$, the trips and the scoring rules
are the frozen ones.

### NLF(1)-0416

![Development set, with the finite-difference layer](../figures/nlf0416-development-finite-difference.png)

![Held-back set, with the finite-difference layer](../figures/nlf0416-held-back-finite-difference.png)

| Set | Surface | Brackets | Amplification first | Separation first | Scored | Median $\lvert d\rvert$ | Max $\lvert d\rvert$ |
|---|---|---:|---:|---:|---:|---:|---:|
| Development | Upper | 41 | 16 (21) | 25 (20) | 15 (19) | 0.088 (0.046) | 0.244 (0.229) |
| Development | Lower | 37 | 3 (5) | 34 (32) | 1 (3) | 0.048 (0) | 0.048 (0.046) |
| Held back | Upper | 29 | 2 (12) | 27 (17) | 2 (11) | 0.078 (0.035) | 0.100 (0.068) |
| Held back | Lower | 33 | 3 (4) | 30 (29) | 1 (1) | 0.059 (0.002) | 0.059 (0.002) |

The frozen run's values are in brackets. The jump in $c_l$ on the lower surface is still
inside, or consistent with, the measured range at all four Reynolds numbers. The tables are
`verification/airfoil/nlf0416-development-finite-difference.csv` and `nlf0416-held-back-finite-difference.csv`.

**Transition moves aft, as #45 expected.** $N$ now grows more slowly, so it reaches 9 later. On the upper
surface every scored onset is now downstream of its bracket, where before all but a few were: by 0.088c at the
median in the development set, against 0.046c. The rule hid about half of the bias.

**Most upper-surface onsets are now laminar separation.** The layer separates before $N$ reaches 9 at 25 of
the 41 development brackets and 27 of the 29 held-back ones. Where that happens, the switch lands inside the
bracket at the median in both sets, with 8 and 7 inside and the rest spread either side. A laminar bubble from
separation to transition would put the measured transition at or just behind the separation point, and the model
has none.

So on this section the better laminar layer does not bring natural transition closer to the measurements. It
makes the upper surface separation-driven, and the bias in the onsets that remain larger. The cause suggested
above, the inviscid lift and pressure, is untouched by it.

### NACA 0012 beside XFOIL

![Transition and drag on NACA 0012 beside XFOIL, with the finite-difference layer](../figures/naca0012-xfoil-finite-difference.png)

| Compared at the same | Points | Median difference in $x_{\text{tr}}$ | Range |
|---|---:|---:|---|
| Incidence | 20 (60) of 126 | −0.071c (−0.115c) | −0.073c to −0.066c |
| Lift | 22 (64) of 126 | −0.028c (−0.097c) | −0.042c to −0.020c |

The frozen run's values are in brackets. The strips of the drag polar use the same layer. Where
$N$ reaches 9, transition is now 0.028c upstream of XFOIL's at the same lift, at the median,
against 0.097c. But fewer points reach 9 with 0.3 in hand: on the upper side only from 2.25° to
4.75° at the same lift, and the mirror image on the lower side. At lower lift the layer separates
first near mid-chord, and at higher lift near the nose. At zero lift it separates at 0.596c with $N$ at
8.1, where XFOIL has transition at 0.687c. That is the second cause above, the one-way edge speed,
and the better layer cannot remove it. At the same lift the drag is higher than XFOIL's by 8.2% at the
median within ±3°, against 14%, and by 3.2% beyond. Over the whole polar the median is 4.9%, from
−0.9% to +8.9%. The table is `verification/airfoil/naca0012-xfoil-finite-difference.csv`.

### Ladson's points with predicted transition

| Transition length | Points that ran | Mean drag error | Range |
|---|---:|---:|---|
| 0.01c | 17 (20) | −2.2% (−1.2%) | −6.3% to +1.1% |
| 0 | 17 (20) | −1.2% (−0.2%) | −5.2% to +2.2% |

The frozen run's values are in brackets. Up to 4° the drag changes by less than 0.001%, because the trip at 0.05c comes first on
both sides. **The points at 6° stop again**, three at each transition length. The upper layer now separates at $x/c=0.030$ with $N=6.2$,
where the default rule had reached 9. Without `at_laminar_separation: transition` a laminar separation stops the
run, as it does at 8°. The table is `verification/airfoil/ladson-free-transition-finite-difference.csv`.

## The NACA 0012 semispan wing

The first two comparisons are two-dimensional. This one tests the vortex lattice of
[chapter 11](11-finite-wings.md) on a wing with a tip.

### The test

Applin measured the pressures on a rectangular, untwisted NACA 0012 wing in Langley's
14- by 22-foot tunnel (NASA TM-110148, 1995). The wing stood on the floor, which acts as its
plane of symmetry, so it stands for a full wing of aspect ratio 5.89. It had ten rows of
about 60 taps, from 3% to 99% of the semispan, and grit strips at 5% chord. It was run at 15, 30 and
60 psf (M = 0.10 to 0.20, Re = 2.4 to 4.7 million), with the floor's boundary layer
sucked off and not.

The report prints the pressures only as plots. In its 1995 electronic copy the plots are
drawings, so `verification/wing/tm110148.py` reads the coordinates of every symbol. Most
runs are plotted twice, and the two readings agree exactly. That check also showed that the
report's Fig. 4 repeats its 12° curves at 14°, 16° and 18°, so nothing above 12° is used.

### What is compared

The **section load** is the integral of the pressure jump along the chord,

$$
C_n(\eta)=\int_0^1\bigl(C_{p,\text{lower}}-C_{p,\text{upper}}\bigr)\,d(x/c),\qquad \eta=\frac{2y}{b},
$$

by the trapezoid rule over the taps. On an exact NACA 0012 pressure that rule is at most 1.4%
low. A symmetric wing carries no load at 0°, but the measured one carries up to −0.058, from a
tilted stream or faulty taps. So both sides are compared as $\Delta C_n=C_n(\alpha)-C_n(0°)$. The **root
bending** of a rectangular wing follows from the same loads,

$$
C_b=\frac14\int_0^1\Delta C_n\,\eta\,d\eta .
$$

The lattice runs as a thin flat wing, 80 strips by 8 panels, with no thickness, no boundary
layer and no compressibility. The **tunnel walls** are included, by images of the wing
([chapter 11](11-finite-wings.md#tunnel-walls)). They raise the load by about 6%. The report
lists its corrections, and none of them is for this effect.

The held-back runs, the settings and the tolerance were committed before any measured load
was computed (`verification/wing/experiment/README.md`). The developer set the tolerance, and
the owner has not reviewed it.

### Results

![Section load along the span, held-back runs](../figures/semispan-held-back.png)

Scored runs: 60 psf, suction on, at −4°, 4°, 6° and 8°, over the nine stations out to 95% of
the semispan.

| Quantity | Result | Limit | Met |
|---|---:|---:|---|
| Median error in section load, 36 points | 6.0% | 5% | no |
| Largest error in section load | 15.5% | 10% | no |
| Error in root bending at 4°, 6° and 8° | 3.6%, 3.9%, 3.3% | 7% | yes |
| Error in root bending at −4° | 8.2% | 7% | no |

**The tolerance is not met.** The lattice carries more load than the wing at almost every
station. All 27 points at 4°, 6° and 8° are within 10%, and the five points beyond 10% are at
−4°. Part of that contrast comes from the run at 0°. Its load lies below the line through the
other angles, by 0.009 on average, and subtracting it lowers the error at positive angles and
raises it at −4°. Taking the zero load from a straight line instead shows how much:

| Zero load taken from | Median error | Largest error | Root bending at −4°, 4°, 6°, 8° |
|---|---:|---:|---|
| The 0° run (the protocol) | 6.0% | 15.5% | 8.2%, 3.6%, 3.9%, 3.3% |
| A line fitted from −4° to 8° | 7.3% | 10.6% | 5.8%, 6.0%, 5.5%, 4.4% |
| The same line without the 0° run | 7.7% | 9.6% | 5.2%, 6.5%, 5.9%, 4.7% |

So the larger errors at −4° are mostly the zero, and the typical error at positive angles is
nearer 7% than 6%. The median limit is missed by more in this reading. The table was added
after the held-back run. The scores of the protocol stand.

A Prandtl–Glauert correction makes the agreement worse: a median of 7.5% and at most
17.4% over the same points.

Over all held-back runs from 4° to 8° either way, the largest error inboard of the tip
station is 30%, at 15 psf. The slope of load against incidence, fitted over every angle from
−4° to 8°, does not lean on the single run at 0°:

| Dynamic pressure, suction | Mean slope error | Without tunnel walls |
|---|---:|---:|
| 60 psf, on | +5.7% | −0.3% |
| 60 psf, off | +4.7% | −1.2% |
| 30 psf, on (development, −4° to 4°) | +11.4% | +5.0% |
| 30 psf, off | +6.8% | +0.8% |
| 15 psf, on | +14.8% | +8.2% |
| 15 psf, off | +10.0% | +3.8% |

The slope fit was added after the first development run, and has no limit. Fitted from −4° to
8° like the others, the 30 psf run with suction gives +9.7%, and +3.4% without walls.

![Pressure jump along the chord](../figures/semispan-chordwise.png)

**Where the load is missing.** The measured pressure jump falls to zero by about 95% of the
chord, and the lattice's does not. Over the last third of the chord the lattice carries more.
That is what a boundary layer does: it thickens towards the trailing edge and takes lift off
there, as in [chapter 8](08-coupling.md). Thickness explains part of it as well.

**The boundary layer alone is not expected to explain the gap.** To account for 5.7% of wing
load, the section slope would have to be 7% below the thin-wing value of $2\pi$, about 0.102 per
degree. Ladson's tripped NACA 0012, above, has 0.108 to 0.109, which is only 0.4% to 1.5% below
$2\pi$, because thickness raises the slope nearly as much as the layer lowers it. Those tests
were at a Reynolds number of 6 million, and these runs are at 2.4 to 4.7 million. The slope
would have to fall much faster with Reynolds number than a turbulent layer suggests.

**The walls.** Without them the mean slope at 60 psf agrees within about 1%. That is an average
over the span: the stations run from +2.5% inboard to −11% near the tip with suction, and from
+6.6% to −13% without. On the scored points free air has a median error of 1.6% and a largest
of 15.0%, so it misses the 10% limit too. The walls are there, so leaving them out is not a
better model. But if the report had corrected its angles for them without saying so, numbers
like these would follow. The report cannot settle that.

**The trend with speed is unexplained.** The lattice's error grows from 5.7% at 60 psf to 14.8%
at 15 psf with suction, and from 4.7% to 10.0% without. Halving the Reynolds number thickens a
turbulent layer by roughly 15%, which is far too little. A fixed error in a pressure transducer
drops out when the 0° run is subtracted, and out of a slope. Suction makes the error 3 to 5
points larger at 15 and 30 psf, which should not depend on the wing's own layer. An error in the
measured dynamic pressure would scale every $C_p$. At 0° the pressures at 15 psf are 7%
smaller than at 60 psf with suction and 3% without, which would fit. At 4° it is the other way
round, 3% and 6%, which does not. So the cause is open.

**The tip.** At 98.8% of the semispan the lattice has 33% to 51% too little load in the scored runs. The
measured pressures there show extra suction over the front 40% of the chord at 4°, and at 8°
also near the trailing edge. The station is
0.035 chords from the tip, under the vortex that rolls up around it. The lattice's wake is
flat. This station was left out of the tolerance beforehand.

### With strips that change the lift

![Section load with and without the layers' displacement](../figures/semispan-coupled.png)

The same scored runs, with a boundary layer on every strip that displaces the flow
([chapter 12](12-wing-strips.md#strips-that-change-the-lift)): a tripped NACA 0012 section at the report's Reynolds number
of 4.71 million. Tunnel walls, lattice and metric are unchanged. The runs had already been seen without
the layers, so this is **not a blind test**. The limits and settings were committed before the run, and no
setting was adjusted after it. The script was then made faster: it starts the tunnel walls from the one-way wing and takes −4° from
4° by symmetry. The section loads stayed within 0.00001 of the first run.

| Quantity | One-way | Coupled | Limit | Met |
|---|---:|---:|---:|---|
| Median error in section load, 36 points | 6.0% | 1.1% | 5% | yes |
| Largest error in section load | 15.5% | 13.1% | 10% | **no** |
| Error in root bending at −4° | 8.2% | 3.1% | 7% | yes |
| Error in root bending at 4°, 6° and 8° | 3.6%, 3.9%, 3.3% | −1.3%, −1.1%, −1.8% | 7% | yes |

- **The layers take about 5% off the load** inboard and 4% near the tip. That is as much as the
  lattice had too much: at 4°, 6° and 8° the median error falls from 5.7% to 0.6%.
- **The miss is at 95% of the semispan at 8°**, where the load is now 13% too low. The one-way wing was
  10% too low there. It is the only one of the 36 points beyond 10%. The flow around the tip adds load
  there that a flat wake does not have, and the layers can only take load away.
- The errors at −4° are still the largest inboard, up to 9%, for the reason given above: the zero of the 0° run.

**This is not a validation of the coupled wing.** The section behind it has a lift slope of 0.102 per
degree. That is the slope this wing seems to need, but Ladson measured 0.108 to 0.109 on the same section in
another tunnel. These strips leave the thickness out, and the next section puts it in. The trend with speed below
60 psf was not run again and stays unexplained.

### With thickness as well

![Section load with thickness and layers](../figures/semispan-thick.png)

The same runs, with the thickness of the NACA 0012 in the lift as well as the layers
([chapter 12](12-wing-strips.md#thickness-in-the-lift)). The limits and the code were committed first, with the
expectation that the agreement would get worse, and the settings were not changed afterwards. This is **not a blind test** either.

| Quantity | One-way | Layers | Thickness and layers | Limit | Met with both |
|---|---:|---:|---:|---:|---|
| Median error in section load, 36 points | 6.0% | 1.1% | 7.4% | 5% | **no** |
| Largest error in section load | 15.5% | 13.1% | 17.4% | 10% | **no** |
| Error in root bending at −4° | 8.2% | 3.1% | 9.9% | 7% | **no** |
| Error in root bending at 4°, 6° and 8° | 3.6%, 3.9%, 3.3% | −1.3%, −1.1%, −1.8% | 5.2%, 5.4%, 4.5% | 7% | yes |

- **The good agreement with the layers alone was two errors cancelling.** With both effects the load is
  1 to 2% above that of the thin wing without layers, and so further from the measurement.
- **This wing carries about 7% less load than the strips say**, and the reason is not known. The section behind the strips
  has a slope 3.6% above Ladson's, which is part of it. The strips' error at a thick tip goes the other way. The tunnel
  walls add 6% to the load, so how they act here, and what the report had already corrected for, is the first thing to look
  into. This one wing cannot decide it.
- At 95% of the semispan the error at 8° is 9%, where it was 13% with the layers alone.

The semispan wing is **not validated**, and no result built on these strips should be called validated until that gap
is explained.

## Seven tapered wings

The semispan wing above is one wing in one tunnel, and its report does not say whether the incidence was corrected for the
walls. This comparison adds seven wings whose corrections are stated, with the aspect ratios and sections of a transport wing.

### The test

Neely, Bollech, Westrick and Graham tested seven unswept tapered wings in the Langley 19-foot pressure tunnel (NACA TN 1270,
1947). They have aspect ratios of 8, 10 and 12, taper ratios of 2.5 and 3.5, and NACA 44-series sections: 14.7% to 24% thick at
the root, 12% at the tip, with 2.4° to 4.5° of washout. The name of a wing gives its taper ratio, aspect ratio, series and root
thickness, so 2.5-8-44,16 has a NACA 4416 root. Each wing spans 15 ft and was run smooth, and again rough, with carborundum grains
over the first 8% of the chord on both sides. The Reynolds numbers of the tables are 2.9 to 4.3 million and the Mach numbers 0.13
to 0.20.

The report says: "Jet-boundary and air-flow-misalinement corrections have been applied to the angle of attack and drag
coefficient." Its Tables II and III give the lift slope, the angle of zero lift and the pitching moment of each wing. It measured
forces only, so there is no load along the span here.

Three things it does not state, each settled before the first run (`verification/wing/tn1270-limits.md`):

- **The size of the wall correction.** For a closed round section of 19 ft, which its Fig. 2 suggests, the classic correction is
  4% to 6% of the incidence per unit lift. That is as large as the gap this comparison looks for.
- **How the washout and the thickness vary along the span.** They are taken along straight lines between the root section and the
  tip section, which gives less twist inboard than a washout that grows linearly. The linear reading is run beside it.
- **The incidences behind the slope.** The model's slope is the line through −4°, −3°, −2° and −1° of the root chord.

**The tip was frozen in a shape that is not the report's.** The review found it after the first run. The frozen planform rounds
the tip with a parabola that has its vertex at the tip, and so meets the straight edges at an angle. The report's Fig. 1 has each
edge turn tangentially into the tip. With the figure's tip the root chord is 0.4% to 0.5% smaller, and the span over the root's
thickness comes out at 34.9 to 35.0, and 23.33 on the seventh wing, where the report gives 35 and 23.3. The frozen planform gives
34.8 and 23.2. It stays the scored one, because it was the one frozen, and the figure's tip is run beside it.

### What the model can run

The lattice is meant to be compared with thickness and coupled layers together: thickness raises the lift slope, the layers lower
it, and either alone is wrong by more than the gap in question. On these sections that is only partly possible. The coupled
layers of [chapter 12](12-wing-strips.md#how-far-the-start-reaches) stop where the layer at the trailing edge nears separation,
and with 4% camber and a trip a thick root reaches that at low lift. When the limits were written, only the two wings with roots of
16% or thinner could be run, and those near zero lift. [Issue #100](https://github.com/khalilsb/Telltale/issues/100) then gave
the coupled section a second start, and two more wings, with roots of 18.4% and 20%, couple near zero lift. On the three with
roots of 22.1% and 24%, 40% to 52% of the area couples at −2° ([issue #102](https://github.com/khalilsb/Telltale/issues/102)).
So three models are run:

| Model | Wings | Compared with a limit |
|---|---|---|
| Thin lattice, with the test's Mach number | all seven | no: its sections have the slope of a thin wing |
| Thickness without layers, with the Mach number | all seven | no: the layers are left out |
| Thickness and coupled layers, trip at 0.08c | the two with roots of 16% or thinner, and the two added | yes |

The two added wings are scored by the same rule and limit, which were committed for them before their slope was run. They were
chosen as the first two were, on the share of the area that couples at −2° and on nothing else.

A trip at 0.08c is neither of the tested surfaces. The grains of the rough wing thicken the layer, and the smooth wing's layers
are laminar further back. So the tripped model should lie between the measured rough slope and the smooth one, and nearer the
smooth one. The limit is that it lies no more than 2% outside that bracket. The coupled runs are at Mach 0, because `aero-wing`
refuses layers with a Mach number, and their slope is multiplied by what the Mach number adds to the thick wing: 0.6% on the
first two wings and 1.0% on the two added.

An incidence counts if the thickness alone converges, at least 99.5% of the area couples, only strips of the rounded tip fail,
and the coupling settles before the program's ceiling of 40 passes. The program's own flag cannot be used: `converged` is false whenever a strip fails, and
the narrow strips at the very tip of the rounded planform do, with 99.9% of the area coupled. The ceiling was added to the rule
after the review, which found that a loop stopped at the ceiling would otherwise have counted. The scored incidences took 4 passes
at most.

Neither the thin slopes nor the bracket were blind: a formula for thin wings and a trial on a similar wing had shown roughly where
they would fall. The limits file lists what had been seen.

### Results

```{figure} ../figures/wing-tn1270.png
:alt: Lift slope and angle of zero lift of the seven wings of NACA TN 1270, measured and from aero-wing thin, with thickness, and with thickness and coupled layers

Left: the lift slope of each wing. The grey bar runs from the measured rough slope to the smooth one. Right: the angle of zero
lift with the two readings of the washout.
```

Slopes per degree, with the difference from the measured smooth slope in brackets:

| Wing | Smooth | Rough | Thin | Thickness | Thickness and layers | Area that couples at −2° |
|---|---:|---:|---:|---:|---:|---:|
| 2.5-8-44,16 | 0.0820 | 0.0774 | 0.0841 (+2.6%) | 0.0920 (+12.2%) | **0.0846 (+3.2%)** | 100% |
| 2.5-10-44,20 | 0.0860 | 0.0796 | 0.0887 (+3.2%) | 0.0991 (+15.3%) | **0.0883 (+2.7%)** | 100% |
| 2.5-12-44,24 | 0.0870 | 0.0792 | 0.0920 (+5.8%) | 0.1051 (+20.7%) | | 43% |
| 2.5-8-44,24 | 0.0795 | 0.0732 | 0.0841 (+5.7%) | 0.0948 (+19.3%) | | 40% |
| 3.5-8-44,14.7 | 0.0812 | 0.0785 | 0.0839 (+3.3%) | 0.0913 (+12.4%) | **0.0846 (+4.2%)** | 100% |
| 3.5-10-44,18.4 | 0.0852 | 0.0790 | 0.0889 (+4.3%) | 0.0988 (+15.9%) | **0.0889 (+4.3%)** | 100% |
| 3.5-12-44,22.1 | 0.0870 | 0.0795 | 0.0927 (+6.5%) | 0.1052 (+21.0%) | | 52% |

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Area of the lattice against the report's Table I | within 0.06% | 0.2% | yes |
| Mean aerodynamic chord of the planform against Table I | +0.3% to +0.7% | 1% | yes |
| Incidences that count, on each of the first two wings | 4 of 4 | at least 3 | yes |
| The same on the two added wings: 2.5-10-44,20 and 3.5-10-44,18.4 | 3 of 4, 4 of 4 | at least 3 | yes |
| Slope with thickness and layers, outside the bracket: 2.5-8-44,16 | 3.2% above the smooth slope | 2% | **no** |
| The same: 3.5-8-44,14.7 | 4.2% above the smooth slope | 2% | **no** |
| The same, added: 2.5-10-44,20 | 2.7% above the smooth slope | 2% | **no** |
| The same, added: 3.5-10-44,18.4 | 4.3% above the smooth slope | 2% | **no** |
| Thin slope of 2.5-12-44,24 over 2.5-8-44,24, against the measured ratio | +0.03% | 3% | yes |

- **The full model is too high.** With thickness and layers the slope lies 3.2% and 4.2% above the smooth wing's, where it should
  lie below it, and 9.4% and 7.8% above the rough wing's. The two results are recorded as known in `tn1270.py` and are reported at
  every run. In the first run they were 2.9% and 3.9%, and 2.5% and 4.1% on the two added wings. Where transition lies ahead of the trip,
  the change of [one case, one answer](#one-case-one-answer) moves the result.
- **The two added wings say the same.** Their slopes lie 2.7% and 4.3% above the smooth wing's, and 10.9% and 12.5% above the
  rough wing's. The limits file had expected 3% to 5% from the first two wings, so this was not a blind test. These two are less
  sure than the first two: their roots are found only by the gentle start, near the edge of what the attached layers can
  describe, and on 2.5-10-44,20 one of the four incidences does not count, with 94% of the area coupled. The output of
  `aero-wing` marks such strips with `gentle_start`.
- **The rise with aspect ratio agrees, and that is a weak check.** 2.5-8-44,24 and 2.5-12-44,24 have the same root and tip
  sections and aspect ratios of 8 and 12; their washout is 2.4° and 3.0° and their Reynolds numbers 4.3 and 2.9 million. The
  measured slope rises by 9.4% between them. The thin lattice's rises by the same within 0.03%, and with thickness by 1.2% more.
  The report's own calculation, a lifting line with measured section data, misses the ratio by 2.5%. But the measured slopes are
  good to perhaps 1%, and an error of the lattice large enough to put the wing of aspect ratio 8 3% high would move this ratio
  by less than 1%. So this agreement does not clear the lattice.
- **Thickness without layers moves the slope the wrong way.** 2.5-8-44,16 and 2.5-8-44,24 have the same planform. With the
  thicker root the measured slope is 3.0% lower. The thin lattice gives no change and the thick one 3.1% more.
- **The thin lattice is 2.6% to 6.5% high,** more on the thicker roots. A thin wing does not lose slope to its layers, and these
  sections do: the rough wings have 3% to 9% less slope than the smooth ones. The report says the roughness on 2.5-8-44,24 was
  lighter than on the others.
- **The washout along straight lines fits better, except with thickness alone.** The angle of zero lift, model less measured
  smooth:

  | Model | Straight lines | Linear |
  |---|---|---|
  | Thin, seven wings | −0.35° to −0.01° | +0.01° to +0.60° |
  | Thickness alone, seven wings | −0.61° to −0.23° | −0.24° to +0.42° |
  | Thickness and layers, the first two wings | +0.16°, +0.07° | +0.81°, +0.64° |
  | Thickness and layers, the two added wings | +0.32°, +0.28° | not run |

  Thickness alone makes the angle more negative with either reading, so it cannot tell them apart. This was not scored.
- **The report's tip changes little.** With the tip of Fig. 1 the thin slopes are 0.08% to 0.19% lower, and the slopes with
  thickness and layers are 3.1% and 4.1% above the smooth wing's in place of 3.2% and 4.2%.
- The pitching moment at zero lift is 0.005 to 0.020 more negative than measured. Doubling the panels in both directions changes
  the thin slopes by at most 0.04%.

### What it says about the semispan wing

The limits file said beforehand what each result would mean. A slope more than 2% above the smooth wing means the model is too
high on a wing whose wall correction is stated, so the excess on the semispan wing is less likely to be that test's walls alone.
That is a statement about likelihood, written before the run. It is not a measurement of those walls.

How much too high is not fixed by this test. A tripped model should lie below the smooth wing, so the 3.2% and 4.2% are the
least of it, and the 9.4% and 7.8% above the rough wing are the most. On the two added wings the same two ends are 2.7% and 4.3%,
and 10.9% and 12.5%.

Two things were worked out after the run. They are not tests.

- **A known excess of the section is of the size of the least excess here.** In two dimensions the section behind the strips,
  with thickness and layers, has a lift slope 3.6% above Ladson's for a NACA 0012 tripped at 0.05c, at a Reynolds number of 6
  million ([chapter 12](12-wing-strips.md#thickness-in-the-lift)). A wing of aspect ratio 8 has 0.76 of its section's slope, so
  the same excess on these sections would put the wing 2.7% high. These cambered sections have since been compared with
  measurements, [below](#the-sections-behind-these-wings): their excess is larger.
- **These wings alone do not separate the lattice from the section.** The rise of the slope with aspect ratio is its only check of
  the lattice alone, and it is too weak for that, as said above.

So the excess on the semispan wing is still unexplained, and nothing here tests that tunnel's walls. What is new is that the full
model is too high, by 2.7% at the least, on a second set of wings measured in another tunnel.

This rests on four wings of aspect ratios 8 and 10, near zero lift, with a trip that is neither tested surface. It does not
validate the wing.

### The sections behind these wings

Is the wing too steep because its sections are, or because of how the strips are put together? The sections can be compared on
their own. Abbott, von Doenhoff and Stivers (NACA Report 824, 1945) measured the 44 series in two dimensions in the Langley
low-turbulence pressure tunnel, smooth and with the same grains over the same 8% of the chord as the wings. The authors of
TN 1270 calculated their wings from section data of that tunnel.

**The measured slopes** are the two faired lines of the report's Fig. 38(a), at a Reynolds number of 6 million, traced from the
scan by `verification/wing/r824.py`. They are drawn through five families of sections. The report's plots of lift against
incidence were traced as well. **The two readings disagree:** the traced smooth slope is 1.4% above the line on the NACA 4412, and
3% to 4% below it on the 4415 and the 4418. The faired lines are the scored ones, chosen before the run.

**The model** is the section that `aero-wing` puts behind a strip, with the trip at 0.08c, over −4° to 0°.

**From the section to the wing.** A section slope $a_0$ that is too high by a small fraction puts the wing's slope $a$ too high by
less, because the downwash grows with the lift. On an elliptic wing of aspect ratio $A$, per radian,

$$
a=\frac{a_0}{1+a_0/(\pi A)},\qquad \frac{\mathrm{d}a}{a}=\frac{a}{a_0}\,\frac{\mathrm{d}a_0}{a_0},
$$

and $a/a_0$ is 0.80 at an aspect ratio of 8 (the 0.76 used above is that of `aero-wing` itself, whose lattice has a chord). These wings are tapered, with a thickness that varies along the span, so
Prandtl's lifting line is solved on each planform instead. With $\theta$ from $y=\tfrac b2\cos\theta$ and the circulation as a
series of odd terms, the coefficients $A_n$ follow from

$$
\sum_{n\ \text{odd}} A_n\sin n\theta\,\left(n\mu+\sin\theta\right)=\mu\,\alpha\sin\theta,\qquad
\mu(\theta)=\frac{c\,a_0}{4b},\qquad C_L=\pi A\,A_1 .
$$

It is solved twice, with the model's section slopes and with the measured ones. Only the ratio of the two is used, which is what
the sections bring. The model's slopes for this step are at a Reynolds number of 4 million, near that of the wings, over −4° to −2°,
where sections up to 20% thick converge. The measured ones are the faired lines, at 6 million and near the design lift. The level of a lifting line is not good enough for this: with the measured section slopes it lies 1.8% to
5.0% above the measured wings. Dividing the wing's excess by what its sections bring gives what is left for the wing.

```{figure} ../figures/wing-section-slope.png
:alt: Section lift slopes of the NACA 44 series against thickness, measured and computed, and the excess of four wings beside what their sections bring

Left: the section slopes. Right: how far four wings of NACA TN 1270 lie above the measured smooth slope, and how much of that
their sections bring.
```

The limits were set by the developer and committed before the script was written
([`section-slope-limits.md`](../../verification/wing/section-slope-limits.md)). The owner has not reviewed them.
`verification/wing/section_slope.py` checks them as the CTest `wing-section-slope`. **The section slopes are not a blind test:**
the model's at a Reynolds number of 4 million and the measured ones had been seen, and the file says that the sections were
expected to miss their limit.

| Section, 6 million | Model | Measured smooth | Rough | Above the smooth | Without layers |
|---|---:|---:|---:|---:|---:|
| NACA 4412 | 0.1121 | 0.1072 | 0.1047 | **+4.6%** | +12.8% |
| NACA 4415 | 0.1118 | 0.1060 | 0.1017 | **+5.5%** | +16.8% |
| NACA 4418 | 0.1102 | 0.1045 | 0.0980 | **+5.4%** | +21.1% |

| Wing | Above the measured smooth slope | What its sections bring | What is left for the wing |
|---|---:|---:|---:|
| 2.5-8-44,16 | +3.2% | +3.9% | −0.7% |
| 3.5-8-44,14.7 | +4.2% | +3.7% | +0.5% |
| 2.5-10-44,20 | +2.7% | +3.4% | −0.7% |
| 3.5-10-44,18.4 | +4.3% | +3.9% | +0.3% |

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Incidences that converge, three sections | 5, 5 and 4 of 5 | at least 3 | yes |
| Section slope outside the bracket from rough to smooth: NACA 4412 | 4.6% above the smooth slope | 2% | **no** |
| The same: NACA 4415 | 5.5% above the smooth slope | 2% | **no** |
| The same: NACA 4418 | 5.4% above the smooth slope | 2% | **no** |
| What is left for the wing, four wings, largest | 0.7% | 2.5% | yes |
| Lifting line on an elliptic wing, against the exact slope | below $10^{-5}$ | 0.1% | yes |
| Rise from thin to thick sections, lifting line against `aero-wing` | 0.7% | 1.5% | yes |

The elliptic wing tests one term of the series only; the last row is the check that covers the taper and the varying thickness. The
step to the wings also needs all five section slopes at 4 million, and the script fails without them.

- **The section is too steep.** The layers take off two thirds to three quarters of what the thickness adds beyond the measured slope, and
  not the rest. The cause is not known, but it is not in this code alone: XFOIL has the same excess, once its
  equation at a sharp edge is out of the way ([below](#the-section-beside-xfoil)).
- **Near the design lift, where the report takes its slopes,** the excess is much the same: 4.3% and 4.7% on the NACA 4412 and 4415
  from −1° to 2°. The NACA 4418 has too few incidences there.
- **At 12% thickness it is not the camber.** A NACA 0012 with the same trip at 0.08c is 5.0% above the faired smooth line and 4.2%
  above Ladson, whose section was tripped at 0.05c. The faired smooth line is 0.7% below Ladson's slope and the rough line 3.1%
  below it. Thicker sections without camber were not compared.
- **Against the smooth surfaces the sections bring about as much as the wings show.** What is left is within
  the 2.5% that the two tests together are good to. It is not known better than that. The wings' slopes include their Mach number,
  0.6% to 1.0% of slope, and the model's sections do not, and the Reynolds numbers differ. Other choices, worked out after the run and
  without a limit, all leave less:

  | What is left for the wing | 2.5-8-44,16 | 3.5-8-44,14.7 | 2.5-10-44,20 | 3.5-10-44,18.4 |
  |---|---:|---:|---:|---:|
  | As scored | −0.7% | +0.5% | −0.7% | +0.3% |
  | Sections at 6 million | −1.1% | +0.1% | −1.6% | −0.3% |
  | The same, with the Mach number of the wing's rough table, as in its coupled slope | −1.8% | −0.6% | −2.6% | −1.4% |
  | As scored, with the traced curves as the measured slopes | −2.9% | −1.1% | −3.8% | −2.7% |

  So none of these leaves an excess larger than the tests can resolve, and the wings may even be up to 4% lower than their sections
  call for. The lattice is not cleared by this: an error of a few percent on the low side would not be seen.
- **The traced curves need caution.** On the NACA 4418 they give the same slope smooth and rough, where the faired rough line is 6%
  below the smooth one. The slope at 20% is extended from those at 15% and 18%.
- **Against the rough surfaces** the sections are 7.1% to 12.4% too steep, and 1.1% to 3.3% is left for the wings:
  on 3.5-10-44,18.4 more than the 2.5%. The trip lies between the two surfaces, so a small excess of the wing itself is not ruled out.
- **At a Reynolds number of 3 million** the sections are 3.4% to 4.3% above the same smooth lines.
- The NACA 4418 fails at 0° and converges at −1° and 1°, both from the gentle start. Its slope is the line through the other
  four incidences.

### The section beside XFOIL

Is the section too steep because of a fault in this code? XFOIL solves the same kind of model, an integral layer with lag coupled to a
panel method, and was written by others. Both ran the same four sections at a Reynolds number of 6 million with the trip at 0.08c.
The two share the kind of closure, so where they agree, both can still be wrong.

```{figure} ../figures/wing-section-xfoil.png
:alt: Lift slopes of the model and XFOIL against the length of the last panel, the speed across the trailing edge, and the error of two edge equations against exact flows

Above: how far the slopes lie above the measured ones, against the length of the panel at the edge. Below: the speed across the edge
of a NACA 0012, and the error of the edge equation with the wake and without it, against exact flows.
```

The limits are in [`xfoil-slope-limits.md`](../../verification/wing/xfoil-slope-limits.md). The developer set them, and the owner has
not reviewed them. `verification/wing/section_xfoil.py` checks them as the CTest `wing-section-xfoil`, with XFOIL's results from a table.

| Check | NACA 0012 | NACA 4412 | NACA 4415 | NACA 4418 | Limit | Met |
|---|---:|---:|---:|---:|---:|---|
| Slope without layers, model over XFOIL | 0.00% | +0.01% | 0.00% | 0.00% | 0.2% | yes |
| Slope with layers, model over XFOIL | +2.1% | +2.5% | +4.6% | +10.8% | 2% | **no** |

**One term at the edge accounts for the difference.** Both ask for no flow just inside the trailing edge. XFOIL leaves the wake's sources
out of that equation, and the model counts them ([chapter 12](12-wing-strips.md#one-section-with-its-layers)). This was looked for
after the comparison, so the three tests of it have no limits:

- *XFOIL without that equation gives the model's slope.* It uses the equation only where it calls the edge sharp. With the edge opened by
  0.00011 of the chord it calls it blunt and asks for a streamline at the last node instead. The section is all but the same: without layers the
  slope moves by 0.02% at most. With layers it jumps, and the difference is gone on all four sections:

  | Model over XFOIL, 200 panels | NACA 0012 | NACA 4412 | NACA 4415 | NACA 4418 |
  |---|---:|---:|---:|---:|
  | Edge closed, as compared above | +2.1% | +2.5% | +4.6% | +10.8% |
  | Opened by 0.00009c, still sharp to XFOIL | +2.0% | +2.5% | +4.6% | +10.5% |
  | Opened by 0.00011c, blunt to XFOIL | 0.0% | −0.2% | −0.1% | +0.1% |
  | Opened by 0.0003c | −0.3% | −0.4% | −0.4% | −0.4% |
  | Opened by 0.001c | −1.0% | −1.1% | −1.2% | −1.3% |

- *The model without that term gives XFOIL's speed at the edge.* With XFOIL's displacement as input it is 0.851, 0.857, 0.837 and 0.826,
  within 1.1% of XFOIL's on all four sections. With the term it is 0.96 to 1.08.
- *Coupled without that term, the model behaves as XFOIL does.* The slope falls to 0.6%, 0.8% and 2.3% below XFOIL's at the same last panel
  on the first three sections, and depends on that panel as XFOIL's does. So the term explains somewhat more than the
  difference. The NACA 4418 converges at one incidence of five in this form, which is too few for a slope.

The first test takes away the whole equation and not the one term. XFOIL with the term put in was not run, because that needs its source
to be changed and built.

**The exact flows favour the model's equation.** On the Kármán–Trefftz sections of [chapter 3](03-lift.md#sources-at-the-edge) the flow
with blowing and wake sources is known. The limits for this were committed before the two forms were compared:

| Speed on the two panels at the edge, largest error / free stream | 16° edge | 16°, cambered | 1° edge | 6°, drooped | Limit | Met |
|---|---:|---:|---:|---:|---:|---|
| With the wake's sources, as in the model | 0.005 | 0.004 | 0.001 | 0.004 | 0.02 | yes |
| Without them, as in XFOIL | 0.019 | 0.018 | 0.014 | 0.018 | | |
| The second over the first | 3.9 | 4.6 | 21 | 4.7 | at least 2 | yes |

Only the last row tells the two forms apart; both are below 0.02. They differ at the edge only, and the lift at given sources is within
0.08% of the exact one either way. The term matters because the layers respond to the speed at the edge, and the lift to the layers.

**XFOIL's slope depends on its last panel at a sharp edge.** The model's changes by about 0.2% at most on the first three sections when the
panels at the edge are halved and the wake intervals cut to a sixth.

| Slope above the measured one | NACA 0012 | NACA 4412 | NACA 4415 | NACA 4418 |
|---|---:|---:|---:|---:|
| XFOIL, last panel 0.009c to 0.011c | +2.0% | +1.7% | −0.1% | −10.8% |
| XFOIL, 0.005c to 0.006c, as compared above | +2.1% | +2.0% | +0.8% | −4.8% |
| XFOIL, 0.0006c to 0.0008c | +3.3% | +3.7% | +4.0% | +2.8% |
| XFOIL, edge opened by 0.00011c, 0.005c to 0.006c | +4.2% | +4.7% | +5.5% | +5.4% |
| XFOIL, edge opened by 0.00011c, 0.0007c to 0.001c | +4.4% | +4.9% | +5.7% | +5.6% |
| Model | +4.2% | +4.6% | +5.5% | +5.4% |

Measured is Ladson's slope for the NACA 0012 and the faired smooth line of Report 824 for the others.

- **The excess over the measurements is not a fault of this code alone.** Without its equation for a sharp edge XFOIL has all of it, on all
  four sections, at a gap too small to matter without layers. So it lies in what the two share, the closures and the thin layer at the edge, or in the measurements. This
  comparison cannot tell these apart, and the cause is still open.
- **Both codes close the trailing edge,** where the original four-digit formula leaves it open by 0.0025c at 12% thickness. That does not explain the excess: the
  table above has XFOIL's slope rising with the gap, so an open edge makes it larger.
- **XFOIL's agreement with the measured slopes at its usual panels is no guide:** it comes with a last panel of about 0.005c on a sharp
  edge, and goes with a shorter panel or a hair's breadth of gap.

### The drag of the same sections

A design study ranks wings by drag at the same lift, so the difference between two sections matters more than the level. Report 824 also
gives the drag of the NACA 4412, 4415 and 4418, from a survey of the wake. Every symbol of its plots was read, to about 1%. They are smooth sections at Reynolds
numbers of 3, 6 and 9 million, and sections with standard roughness at 6 million.

**The model** is the coupled section behind a strip of `aero-wing`. Its drag is the Squire–Young value of [chapter 12](12-wing-strips.md#the-layers-and-the-drag),

$$
c_d=2\,\frac{\theta}{c}\left(\frac{U_e}{U_\infty}\right)^{(H+5)/2},
$$

of the two layers joined at the trailing edge. Smooth sections are compared with predicted transition, as in [one case, one answer](#one-case-one-answer) below. The rough ones are compared with a trip at 0.08c. The
grains thicken the layer and a trip does not, so the tripped drag has to lie between the smooth and the rough one, and only its ratios are scored. With $c_d(t,c_l)$ for the
thickness $t$, the error of a ratio is

$$
\varepsilon_t=\frac{\langle c_d(t,c_l)/c_d(0.12,c_l)\rangle_{\text{model}}}{\langle c_d(t,c_l)/c_d(0.12,c_l)\rangle_{\text{measured}}}-1,
$$

where the mean is over lift coefficients of 0, 0.2, 0.4 and 0.6.

```{figure} ../figures/wing-section-drag.png
:alt: Drag against lift of three NACA 44-series sections, measured smooth and rough and computed with predicted transition and with a trip, and how much more drag the thicker sections have

Drag against lift at a Reynolds number of 6 million, and how much more drag the two thicker sections have than the NACA 4412.
```

The limits were set by the developer and committed before the first run, and no computed drag of these sections had been looked at
([`section-drag-limits.md`](../../verification/wing/section-drag-limits.md)). The owner has not reviewed them. The CTest is `wing-section-drag`.

| Check, 6 million | NACA 4412 | NACA 4415 | NACA 4418 | Limit | Met |
|---|---:|---:|---:|---:|---|
| Smooth, predicted transition: mean error of the drag | −4.0% | **−5.2%** | **−9.3%** | 5% | only at 12% |
| Smooth: drag over that of the NACA 4412, computed and measured | | 1.051, 1.064 | 1.094, 1.158 | | |
| The error of that ratio | | −1.3% | **−5.5%** | 3% | not at 18% |
| Trip against rough: drag over that of the NACA 4412, computed and measured | | 1.056, 1.067 | 1.112, 1.128 | | |
| The error of that ratio | | −1.0% | −1.4% | 3% | yes |
| Tripped drag between the smooth and the rough one | yes | yes | yes | yes | yes |
| Lifts that can be compared, smooth and tripped, of 4 | 4, 4 | 4, 4 | 4, 3 | 3 | yes |

- **The model gives thickness too little drag, and that is the firm result.** The order of the three sections is right, but with predicted transition the NACA 4418 gets 9% more drag than the 4412, where 16% is measured. A
  study of wing thickness with this model would favour thick sections too much.
- **The level is too low on all three, at every lift, by 3% to 10%.** In the first run it was +1.7%, 0.0% and −6.0%. That agreement was partly luck: the switch to turbulent
  [held transition too far forward](#one-case-many-converged-states), and that added drag. The ratio was −7.5% at 18% then. The change that took this away was not made to fit these measurements, and it makes the level worse.
- **The result no longer depends on the number of panels.** Before, the level moved by 7% between 400 and 600 panels. Over all four lifts it is now:

  | Panels, mean over four lifts | 400 | 512 (default) | 600 | 700 |
  |---|---:|---:|---:|---:|
  | NACA 4412, error of the drag | −4.0% | −4.0% | −4.0% | −4.0% |
  | NACA 4418, error of the drag | −9.3% | −9.3% | −9.3% | −9.3% |
  | Error of the ratio of the two | −5.5% | −5.5% | −5.5% | −5.5% |
  | NACA 4412 at −4°: transition on the upper side, x/c | 0.56 | 0.56 | 0.56 | 0.56 |

- **The level changes little with the Reynolds number.** From 3 to 9 million the computed drag falls by 11% to 13%, and the measured one by 13% to 15%:

  | Smooth, mean error of the drag | 3 million | 6 million | 9 million |
  |---|---:|---:|---:|
  | NACA 4412 | −6.8% | −4.0% | −5.0% |
  | NACA 4415 | −7.6% (3 lifts) | −5.2% | −6.1% |
  | NACA 4418 | −7.8% | −9.3% | −7.3% |

- **Part of the missing drag of thickness may be the test.** The measured 16% is 12% at 9 million, where 9% is computed, and 12% at 3 million, where 11% is computed. At both the ratio is within the limit of 3%. Some symbols at 3 million lie off the curve.
- **A rough wing is outside the model.** The tripped drag is 22% to 24% below that of the rough sections in the mean. The trip makes the layer turbulent, but it does not have the drag or the thickening of the grains.
- **With a trip the ratios are within 2%.** The laminar part or transition could be the reason that they are worse without one. This comparison does not show it, because
  at 3 and 9 million the smooth ratios are within 3% as well.
- **Higher lift is not scored, but the model now reaches it.** With predicted transition the layers used to stop at a lift of about 0.7. At 6 million they now go to 1.3 on the NACA 4412, 1.2 on the 4415 and 0.8 on the 4418. On the first two it starts to rise about where the measured one does, and lies further below it there than at low lift.

### Sections without the break in the mean line

The NACA 23012, 23015 and 23018 have the same thickness form, but slope and curvature of their mean line are continuous. With $m=0.2025$ and $k_1=15.957$ it is

$$
\frac{y_c}{c}=\begin{cases}\dfrac{k_1}{6}\left[x^3-3mx^2+m^2(3-m)x\right], & x<m,\\[2ex] \dfrac{k_1m^3}{6}(1-x), & x\ge m,\end{cases}
$$

with $x$ in chords. The second derivative, $k_1(x-m)$ ahead of $m$ and zero behind it, has no jump. The wing programs take four-digit sections only, so here the points are given to `aero-verify`. They agree with the ordinates in Report 824 within 0.03% of the chord up to half chord, and within 0.15% near the tail, whose edge is closed here.

The measured drag of the smooth 23012 and 23015 has a step near zero lift, where transition on the lower side moves back from the nose. So this comparison also says something about where transition is.

```{figure} ../figures/wing-section-drag-230.png
:alt: Drag against lift of three NACA 230-series sections, measured smooth and rough and computed with a trip and with predicted transition from two starts, which lie on each other, and how much more drag the thicker sections have

Drag against lift at a Reynolds number of 6 million, and how much more drag the two thicker sections have than the NACA 23012, over lifts from −0.4 to 0.3 (smooth 23018: from −0.2).
```

The limits were set by the developer and committed before the first run ([`section-drag-230-limits.md`](../../verification/wing/section-drag-230-limits.md)). The owner has not reviewed them. That for the step is not blind: the place of transition
had been seen, the drag had not. The CTest is `wing-section-drag-230`.

| Check, 6 million | NACA 23012 | NACA 23015 | NACA 23018 | Limit | Met |
|---|---:|---:|---:|---:|---|
| Smooth, predicted transition: mean error of the drag | **−6.2%** | **−6.5%** | **−9.2%** (4 lifts of 5) | 5% | no |
| Smooth: drag over that of the NACA 23012, computed and measured | | 1.023, 1.026 | 1.031, 1.071 | | |
| The error of that ratio | | −0.2% | **−3.7%** | 3% | not at 18% |
| Trip against rough: the error of the same ratio | | **+5.1%** | **+8.0%** | 3% | no |
| Tripped drag between the smooth and the rough one | yes | yes | yes | yes | yes |
| Lift at the step of the drag, computed and measured | 0.100, 0.069 | −0.040, 0.004 | | within 0.1 | yes |

- **Thickness costs too little drag without the break, too.** The NACA 23018 is 3.7% too low against the 23012 over the four lifts that it reaches, and 5.4% over lifts from −0.2 to 0.2. So the break of the four-digit mean line is not needed for this error.
- **The level is too low on all three.** In the first run it was −3.6%, −4.1% and −6.7%, with [transition held too far forward](#one-case-many-converged-states). It depends much on the critical amplification: with 7 it is −2.2%, −2.2% and −4.6%, and with 11 −9.6%, −9.9% and −13.1%.
  By the rule in the limits file a level that moves by more than 5% this way is not judged, and that is now so for all three. The critical amplification stands for the turbulence of the tunnel, and 9 was fixed beforehand. It was not chosen again to make the drag fit.
- **The step is where it should be at 6 million, but it does not move with the Reynolds number as the measured one does.** On the NACA 23012 the measured step is at a lift of 0.08, 0.07 and 0.18 at 3, 6 and 8.8 million, and the computed one at 0.01, 0.10 and 0.11. On the 23015 it is off by 0.14 at 2.6 million and by 0.05 at 8.9 million.
- **The rough sections say little about the model.** Smooth, the NACA 23018 is measured with 7% more drag than the 23012, and with roughness with 3%. With a trip the model gives 12%. What the grains add depends on the section and the lift, and a trip has none of it.

### One case, many converged states

This was so until transition stopped feeling its own switch, which is [the next section](#one-case-one-answer). The numbers here are of the program before that. The two tests still compute them, with a setting for checks only.

The program starts the coupling in one of [two ways](12-wing-strips.md), the gentle one only when the standard one fails. Run from both, the same smooth section often converged to **different results**. At 6 million the drag differs by up to 3.1%, 5.4% and 4.9% on the NACA 23012, 23015 and
23018, by up to 9.4% on the NACA 4412, and by up to 5.4% on the NACA 0012. Transition lies up to 0.13c apart. The gentle start never gives more drag.

These are only two of many. A run can also begin from the converged state of another critical amplification. From 14 of them, and always with 9 for the result:

| Case, 6 million | Runs that converge | Different drags | Highest over lowest drag |
|---|---:|---:|---:|
| NACA 0012, 0° | 12 | 10 | +13.0% |
| NACA 23015, 1° | 13 | 12 | +9.0% |
| NACA 23018, 0° | 13 | 13 | +8.5% |

- **So the smooth drag of a section with coupled layers was not determined to better than about 10%,** and a difference of a few percent between two sections with predicted transition meant nothing. With a trip ahead of it the place of transition is given, and this does not arise.
- **The reason is the switch at laminar separation.** There the layer becomes turbulent at once, without the transition length, and its displacement thickness drops. The outer flow sees the flux

  $$
  v_w=\frac{d(U_e\delta^*)}{ds},
  $$

  which is strongly negative at the drop, like suction. The flow speeds up ahead of it and slows down steeply behind it. A laminar layer cannot pass that fall in speed, so it separates where the switch already is, and the switch keeps itself in place.

```{figure} ../figures/wing-section-two-states.png
:alt: Speed at the wall about transition for three cases, from the standard and from the gentle start. The standard one has a steep fall at its switch, further forward. On the right, drag against the place of transition for the many states of three cases

Speed at the wall about transition, at a Reynolds number of 6 million. $N$ is the amplification at the switch. Transition is predicted at 9. On the right, the states that the table counts.
```

- **Once the switch is there, the prediction has no say.** When the critical amplification is raised from 9 to 30 in a converged state, not one of the 72 transitions at separation in these three cases moves. Where the switch ends up depends on the way there. A run from the start does follow the critical amplification, on the whole, but not steadily.
- **By default it is more often too far forward.** On the 230-series, 14 of the 47 switches behind 0.1c have an amplification below 7, and from the gentle start 2 of 40. The gentle start is no cure: on the upper side of the NACA 4412 it, too, can stop at 5 to 6.
- **That does not make the drag better.** From the gentle start it is lower still, 4% to 9% too low on the three sections. The agreement of the level by default was partly owed to transition too far forward.

### One case, one answer

Transition is now predicted on the wall speed without the suction of its own switch, and laminar separation no longer sets it. [Chapter 12](12-wing-strips.md#transition-that-does-not-feel-its-own-switch) has the equations. The change was developed on the NACA 0012, 4412, 4418, 23015 and 23018, and their drag was not compared with measurements
meanwhile. The limits were then committed ([`switch-limits.md`](../../verification/wing/switch-limits.md); the owner has not reviewed them), and five other sections were run: NACA 0015, 2412, 2415, 4415 and 23012, from −4° to 4°. The CTest is `wing-one-answer`.

```{figure} ../figures/wing-one-answer.png
:alt: Drag against the place of transition for three sections. Before, the converged states are scattered, now each section has one point. On the right, transition here against transition in XFOIL, a little ahead of it everywhere

Left: every converged run of three sections at 6 million, started from 14 other critical amplifications. Open symbols are the program before the change. The filled ones lie on each other. Right: the place of transition against that of XFOIL 6.99.
```

| Converged, of 45 | 1 million | 3 million | 6 million | 9 million |
|---|---:|---:|---:|---:|
| Before | 4 | 22 | 35 | 43 |
| Now | 24 | 43 | 45 | 45 |
| Now, from both starts | 0 | 36 | 42 | 44 |
| Largest difference of the drag between the starts | | 0.003% | 0.003% | 0.001% |

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Drag from the two starts, any case | within 0.003% | 0.1% | yes |
| The same without a transition length, 6 million | within 0.2% | 0.5% | yes |
| Cases that converge at 3, 6 and 9 million | 43, 45, 45 of 45 | 40, and not fewer than before | yes |
| From 14 other critical amplifications, three sections: highest over lowest drag | +0.01% (before: 3% to 14%) | 0.2% | yes |
| The same: runs that converge, NACA 23012, 2412 and 4415 | 14, **9** and 13 of 14 | 10 | not on the 2412 |
| Critical amplification raised, 90 pairs: transition moves forward | never | 0.002c | yes |
| 400, 600 and 700 panels against 512: change of the drag | up to 0.08% | 2% | yes |
| Trip at 0.02c: the same digits as in the old way | yes | yes | yes |
| Trip at 0.6c, behind transition: the drag without a trip (added after the review) | the same digits | 0.1% | yes |
| Beside XFOIL, 8 cases: distance of transition, mean | **0.059c** | 0.05c | no |
| Beside XFOIL: difference of the drag, mean | **+9.0%** | 5% | no |

- **A case has one answer now.** It does not depend on the start or on the number of panels, and it follows the critical amplification. On the 230-series the amplification at transition behind 0.1c is 9 everywhere, where it was below 7 on 14 of 47 sides.
- **More cases converge.** Those of the NACA 2412 that do not, from other critical amplifications, still have a residual of 2 to 8 ten-thousandths when the count of updates is used up. So close to the tolerance, their number depends on the compiler: 9 of 14 converge on Windows and 11 on Linux. At 1 million nearly half of the cases still fail. That row has no limit.
- **Transition is 0.02c to 0.09c ahead of XFOIL's in every case.** A likely reason is the laminar shape factor. Here it comes from Thwaites' method, and in XFOIL from a second equation. [Chapter 6](06-boundary-layers.md#the-shape-rules-on-an-airfoil) shows that this choice moves transition by as much. It was not tested on these cases.
  XFOIL did not converge on the NACA 0012 at 0°, so eight of nine cases are compared.
- **The drag is above XFOIL's, and on the NACA 4415, where both can be compared, below the measured one.** So XFOIL's drag is even lower, and it only shows what the same kind of method gives.
- **The measured drag agrees less well than before,** by 2% to 6% of the drag [on the 44-series](#the-drag-of-the-same-sections) and the [230-series](#sections-without-the-break-in-the-mean-line). The place of the switch hid part of that error. At 6 million the drag is now too low at every lift that is compared, on all six sections. What causes it is not known.

## What this does not show

- Coupled lift at 6° and above. The laminar layer separates ahead of the trip there, before the first update.
- Compressibility beyond a correction factor. See [issue #9](https://github.com/khalilsb/Telltale/issues/9).
- NACA 0012 from 6° with a fixed trip, and above 6° with predicted transition, as explained above.
- Predicted transition on the solver's own wall speeds, scored against measurements. The
  NLF(1)-0416 brackets are scored on panel-method speeds. The cut-cell solver now takes the
  section, and [chapter 3](03-lift.md#nlf1-0416-in-the-cut-cell-solver) reports how far its
  speeds move the onset, but the brackets have not been rescored on them.
- Transition that moves with the coupled solution. The onset here is one way, on inviscid
  speeds ([issue #34](https://github.com/khalilsb/Telltale/issues/34)).
- Laminar bubbles. One-way layers switch to turbulent at laminar separation, so where the real
  layer reattaches downstream the onset is early. Coupled layers run on past separation, with a shape factor that is held, and not with that of a bubble.
- A swept wing, and the drag of a wing. The semispan
  test measured pressures only, and the drag of the seven tapered wings was not compared, so the profile drag of
  [chapter 12](12-wing-strips.md) has no measured wing behind it.
- The full model on a thick cambered root. Three of the seven tapered wings cannot be run with coupled layers
  ([issue #102](https://github.com/khalilsb/Telltale/issues/102)), and the four that can were run only near zero lift.
- The seven tapered wings at higher lift, their drag, and their highest lift over drag, which is what a design study ranks by.
- Why the smooth drag of the coupled sections is 4% to 9% too low, and more so on thick ones.
- Why the coupled sections are about 5% too steep ([issue #105](https://github.com/khalilsb/Telltale/issues/105)).
- Free transition on NACA 0012 against measured transition points. The comparison with XFOIL is
  one code against another.

## Code and checks

| Part | Location |
|---|---|
| Data and the held-back splits | `verification/airfoil/experiment/`, `verification/wing/experiment/` |
| NACA 0012 comparison | `verification/airfoil/ladson.py` |
| NACA 0012 with displacement feedback | `verification/airfoil/ladson.py --coupled`, table `ladson-coupled.csv` |
| NACA 0012 beside XFOIL | `verification/airfoil/naca0012_xfoil.py` |
| Trips at a chordwise position | `aero::trip_arcs_at_x` in `src/fixed_trip.cpp` |
| Brackets read from TP-1861 Fig. 9 | `verification/airfoil/tp1861_fig9.py` |
| NLF(1)-0416 comparison | `verification/airfoil/nlf0416.py` |
| Transition on given edge speeds | `aero-verify --transition`, in `apps/verify.cpp` |
| Pressures read from TM-110148 | `verification/wing/tm110148.py` |
| The seven tapered wings | `verification/wing/tn1270.py`, limits in `verification/wing/tn1270-limits.md`, tables in `verification/wing/experiment/tn1270_*.csv` |
| Section drag | `verification/wing/section_drag.py` and `section_drag_230.py`, measurements read by `verification/wing/r824_drag.py` |
| One answer per case | `verification/wing/one_answer.py`, limits in `verification/wing/switch-limits.md`, XFOIL's table by `verification/wing/xfoil_reference.py` |
| The section beside XFOIL | `verification/wing/section_xfoil.py`, tables by `verification/wing/xfoil_reference.py` |
| Semispan wing comparison | `verification/wing/semispan.py` |
| Tunnel walls | `python/aeroflow/tunnel.py` |

The CTests `naca0012-ladson` and `naca0012-ladson-held-back` run both NACA 0012 sets. They
record every signed error in the [verification report](../verification.md), with no pass
limit, because they are measurements of the model, not tests of the code. The same holds for
`naca0012-ladson-free-transition` and `naca0012-xfoil`.

The CTest `nlf0416-brackets` reads the scans again and checks that the bracket table has not
changed. `nlf0416-transition` and `nlf0416-transition-held-back` run the two NLF(1)-0416
sets. The held-back limits were frozen before the run, so the upper-surface median appears
in the report as "not met, known". If a later change meets that limit, or moves the median
by more than 0.002c, the test fails, so that the record is updated on purpose.

`semispan-wing` and `semispan-wing-held-back` run the two sets of the semispan wing in the
same way. Its three unmet limits are recorded as "not met, known".
