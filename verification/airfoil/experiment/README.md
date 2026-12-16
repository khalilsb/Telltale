# NACA 0012 measurements

These files are copied unchanged from the NASA Turbulence Modeling Resource
(<https://tmbwg.github.io/turbmodels/naca0012_val.html>, NACA 0012 validation case).
They are United States government work.

| File | Source | Conditions |
|---|---|---|
| `CLCD_Ladson_expdata.dat` | Ladson, NASA TM 4074, 1988 | Re = 6 million, M = 0.15, grit strips 0.01c wide at x/c = 0.05 on both surfaces; No. 80, 120 and 180 grit |
| `CP_Ladson.dat` | Ladson, Hill and Johnson, NASA TM 100526, 1987 | M = 0.3; tripped at Re = 3 and 9 million, free transition at 6 million; aspect ratio 1.33 |
| `CP_Gregory_expdata.dat` | Gregory and O'Reilly, R&M 3726, 1970 | Re = 2.88 million, low speed, tripped; upper surface only, digitized from a photocopy |

The trip position comes from the text of TM 4074 (NTRS 19880019495): "carborundum strips
were applied to both the model upper and lower surfaces at the 0.05c station. The strips
were about 0.01c in width."

## Which points are held back

This split was chosen and committed before any Telltale result was compared with these
data. Points in the development set may be run as often as needed while the comparison is
built. Held-back points are run once, after the comparison code and every model setting are
frozen, and their signed errors are published whatever they are, failed runs included.

**Development set**

- Ladson 1988, No. 80 grit: α = −4.04, −2.14, −0.05, 2.05, 4.04. Lift and drag.
- Gregory and O'Reilly 1970: α = 0. Upper-surface pressure.

**Held back**

- Ladson 1988, No. 80 grit: α = 6.09, 8.30.
- Ladson 1988, No. 120 and No. 180 grit: every point with |α| ≤ 8.3. Lift and drag.
- Ladson, Hill and Johnson 1987, Re = 9 million, tripped: α = 0.021. Pressure on both
  surfaces.

The three grit sizes repeat the same conditions, so their spread at one angle is the
measurement scatter. It sets the floor for any claim of agreement.

## Settings frozen before the held-back run

- Mach number: the model is incompressible. Errors are given both raw and after a
  Prandtl–Glauert correction, 1/√(1−M²): 1.1% at M = 0.15, 4.8% at M = 0.3.
- Reynolds number: matched to each data set.
- Trip: at x/c = 0.05 on each side, with the 0.01c transition length used in chapter 8
  (Ladson's strips are 0.01c wide). The Gregory data file does not give a trip position,
  so the same one is used there. At 0° it barely affects pressure.
- Grid and domain: whatever the development set settles on, recorded with the results.

## Predicted transition on the same points (#38)

`ladson.py --free-transition` runs every force point of both sets again, with transition
predicted ahead of the trip. Every one of them had been seen by then, the held-back ones
included, so this is a development run. It writes `ladson-free-transition.csv` and leaves the
two fixed-trip tables alone.

# NACA 0012 polar from XFOIL

`naca0012_xfoil_1M.csv`: XFOIL 6.96, Re = 1 million, Mach 0, N_crit = 9, free transition, from
<http://airfoiltools.com/polar/details?polar=xf-n0012-il-1000000>, read on 2026-12-16 and cut to −8° to 8°.
It is another code's output and not a measurement. The site does not give the paneling or the iteration settings.

# NLF(1)-0416 transition

Somers, *Design and Experimental Results for a Natural-Laminar-Flow Airfoil for General
Aviation Applications*, NASA TP-1861, 1981 (NTRS 19810015487,
<https://ntrs.nasa.gov/citations/19810015487>). United States government work. Tested in
the Langley Low-Turbulence Pressure Tunnel at M = 0.10, chord 60.902 cm, transition free.

| File | Source |
|---|---|
| `nlf0416.dat` | Table I, the design coordinates, with the nose point (0, 0) added to each side. All 61 points were compared with the scan and with `nlf416.dat` from the UIUC coordinate database; they agree digit for digit |
| `nlf0416_orifices.csv` | Table II, the pressure orifices, read from the scan (PDF page 21). The NTRS text layer misreads two of them (`.04.9943`, `.0134104` for 0.049943 and 0.084104) |
| `tp1861/fig9a.jpeg` … `fig9d.jpeg` | Fig. 9 (a) to (d), R = 1, 2, 3 and 4 million: the page images embedded in the NTRS PDF (pages 50 to 53), copied without re-encoding. About 300 dpi |
| `nlf0416_fig9_symbols.csv` | Every symbol of Fig. 9: surface, fill, orifice and pixel centre, read by eye by two independent readers |
| `nlf0416_transition.csv` | The brackets, written from the symbols and the scans by `../tp1861_fig9.py` |

## How transition was measured

From the text of TP-1861: a microphone was connected to one orifice at a time, moving aft
from the leading edge, and the start of the turbulent layer was heard as a rise in noise.
"The transition location can only be determined as lying somewhere between two adjacent
orifices." In Fig. 9 an open symbol is an orifice where the flow is laminar and a solid one
an orifice where it is turbulent; circles are the upper surface and squares the lower. No
measurements were made above R = 4 million, where tunnel noise was too high.

So each row of `nlf0416_transition.csv` is one bracket: at a measured lift coefficient
`cl`, the last laminar orifice `x_last_laminar` and the first turbulent one
`x_first_turbulent`. The microphone hears turbulent flow, so where the layer separates in
a laminar bubble, the first turbulent orifice is near reattachment, downstream of
separation. TP-1861 reports such a bubble on the upper surface at R = 2 million and
α = 0°, which disappears as α increases, and none on the upper surface at R = 4 million.
It also notes that the Eppler code, which places transition at laminar separation,
predicts transition upstream of the measured locations for the same reason.

## How the brackets were read

Two readers, each working without the other's results or the script's, listed every
symbol of the four figures by eye, with its surface, fill, orifice and pixel centre.
Each refined the centres with a template fit of their own. They agreed on
274 symbols, with the same surface, fill and orifice, centres within 2.5 px, and cl
within 0.003. They differed on four: at Fig. 9(a), x/c = 0.55, cl = 0.20, one blob is read either
as a solid square or as a solid circle drawn inside an open square, and at Fig. 9(b),
cl = 1.62, one reader inferred an open circle hidden under a solid one at the axis.

`tp1861_fig9.py` then fits the axes of each scan to its grid lines (about 0.6 px rms),
checks the fit against the frame lines (within 3 px, or 0.0045 in cl, at the top of
Fig. 9(d), where the scan is slightly stretched; 0 or 1 px elsewhere), checks that every symbol centre lies
within 0.003c of its orifice, that the fill of every symbol not overlapped by another
matches the scan better than the other fill, and that a template search down every
orifice column finds no strong mark the readers missed. That search finds every solid
symbol but only about half of the open ones, so it guards against a missed turbulent
orifice, not reliably against a missed laminar one. It pairs each solid symbol with the open one on its row and writes the brackets.
Every bracket joins two adjacent orifices.

A bracket is `uncertain` when one of its symbols was seen by only one reader or is not
visible at all: three rows whose partner would be hidden under another symbol or cut by
the axis, and the three rows that use the four disputed symbols. The hidden partner is
assumed to sit at the adjacent orifice, as it does in every visible row. Uncertain
brackets are listed, but they are not scored.

Cross-checks: the R = 4 million brackets agree, row for row, with an earlier reading by
eye of a 220 dpi render, made while this comparison was planned, and the R = 3 million
ones with a rougher earlier reading.

## Which points are held back

Chosen before any Telltale result was compared with any bracket.

- **Development set**: every bracket at R = 2 and 4 million (Fig. 9 b and d).
- **Held back**: every bracket at R = 1 and 3 million (Fig. 9 a and c). R = 1 million is
  an extrapolation with more laminar separation; 3 million lies between the two
  development Reynolds numbers.

What has been seen. While the plan for this comparison was drafted, a prototype (not in
this repository) compared predictions with brackets read by eye from all four figures, at
a few lift coefficients, so the held-back figures are not unseen. Reading the brackets
for this file also meant looking at every figure. No result of the code committed here
has been compared with a held-back bracket before the run that publishes them.

## Settings frozen before the first comparison

The comparison is one-way: the inviscid flow sets the edge speed, and the laminar layer
and the envelope method then place the onset. There is no displacement feedback and no
model of a laminar bubble.

- **Edge speed.** The independent linear-vorticity panel method,
  `python/aeroflow/panel.py`, not the cut-cell solver: the cut-cell solver cannot take
  this section yet, because its lower surface rises above the chord line aft of
  x/c = 0.79 (issue #33). Each side is replayed through `aero-verify --transition` from
  the stagnation point to the trailing edge, at the panel nodes.
- **Geometry.** `nlf0416.dat`, through the cubic spline of `aeroflow.coordinates`
  (not-a-knot, in chord length between points), with 1600 panels spaced by cosine in arc
  length on each side of the point of least x. Chosen on development conditions
  (R = 2 and 4 million, cl = 0, 0.4, 0.8 and 1.2) before any bracket was compared: from
  1600 to 3200 panels the onset moves by at most 0.0007c. The coordinates have five
  digits: eight random perturbations of every point by up to ±0.5×10⁻⁵ move the onset
  by up to 0.0055c at those conditions (0.0023c except one).
- **Lift.** Each bracket is run at the angle where the inviscid lift equals its measured
  `cl` (secant on α to 10⁻⁹). Lift is matched, not α: the inviscid zero-lift angle is
  −4.53°, and TP-1861 measures about −3.8°.
- **Reynolds number** of the figure, on the chord; free-stream speed 1. M = 0.10 is
  treated as incompressible (the Prandtl–Glauert factor is 1.005).
- **Envelope settings.** N_crit = 9, `amplification_shape = falkner_skan_wedge`,
  `at_laminar_separation = transition`, no trip.
  - N_crit = 9 is the XFOIL manual's value for an average wind tunnel. It is not
    calibrated here: the tunnel's turbulence level during the test is not given. The
    onset is also published at N_crit = 7.2 (Mack's relation at Tu = 0.15%) and 11
    (within the XFOIL manual's 10 to 12 for a clean tunnel), as a band. It is not scored.
  - The other two amplification shapes are published as a model-error band. They are
    not scored.
- **Trigger.** Each prediction is labelled by its cause from `aero-verify`:
  `amplification` (N reached N_crit) or `laminar_separation` (λ reached −0.09 first).
  An amplification onset is **clamp-driven** when more than half of N_crit was gained
  where the shape was held at a table end (`n_clamped_at_onset > 4.5`); chapter 6 says
  such an onset is set by the clamp, not the correlations.

## Metric and tolerance

- **d** is the signed distance in x/c from the predicted onset to the nearer edge of the
  bracket: 0 inside it, positive downstream of `x_first_turbulent`, negative upstream of
  `x_last_laminar`.
- **Scored**: held-back `firm` brackets whose prediction is an `amplification` onset
  that is not clamp-driven, excluding the lower-surface jump below.
- **Lower-surface jump.** The lower-surface transition jumps between the nose region and
  about 0.6c within a small range of cl (TP-1861 Fig. 10). Near the jump a small error in
  lift moves x_tr by half a chord, so it is scored in cl instead. At each Reynolds
  number, from the `firm` lower-surface brackets: cl_low is the highest cl of a bracket
  with `x_first_turbulent` ≤ 0.3, and cl_high the lowest cl of one with
  `x_last_laminar` ≥ 0.3. The predicted jump is the cl at which the predicted onset
  crosses x/c = 0.3, the lowest such cl found by stepping cl by 0.05 from −1.0 to 1.6
  and bisecting to 0.001. Its error is 0 between cl_low and cl_high and the distance to the
  nearer one outside, with a sign: positive when the predicted jump is at higher cl. Where both exist, the lower-surface brackets from cl_low − 0.1 to
  cl_high + 0.1 are left out of d. Where only one exists, the figure does not show the
  jump: only that bound is checked, and no bracket is left out. The jump error is
  published with no limit.
- **Tolerance**, approved by the owner on 2026-12-15, before the held-back run: on each
  surface, for the scored held-back brackets, median |d| ≤ 0.025c and max |d| ≤ 0.10c.
  A surface needs at
  least 5 scored held-back brackets to be judged; with fewer it is reported as not
  judged, not as met. The basis: the aft orifices are 0.05c apart; in the prototype,
  N_crit from 9 to 11 moved x_tr by 0.03 to 0.07c; and a reading error of 0.02 to 0.03
  in cl, times dx_tr/dcl of 0.3 to 1.05 per unit cl, moves it by 0.01 to 0.03c.
- **Separation-triggered points** are scored separately, against the same brackets, as
  the result of a zero-length bubble. They have no limit. A negative d is expected there:
  the code places transition at separation and the microphone hears it at reattachment.
- **Coverage.** The counts of brackets by set, surface and trigger, clamp-driven and
  failed points included, are published with the results.

The development set may be run as often as needed. The held-back set is run once, after
the comparison code and these settings are committed, and its errors are published
whatever they are.
