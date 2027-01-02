# Limits for the seven tapered wings of NACA TN 1270

Set on 21 December 2026 ([issue #99](https://github.com/khalilsb/Telltale/issues/99)) and committed before `aero-wing` was run on
any of the seven planforms. The developer set them, and the owner has not reviewed them.

## Why a second wing

The lattice carries about 6% too much load on the [NACA 0012 semispan wing](experiment/README.md). The tunnel walls are modelled in
that comparison and add about 6%, and its report does not say whether the incidence was corrected for them. This report states its
corrections.

## The source

Neely, Bollech, Westrick and Graham, *Experimental and Calculated Characteristics of Several NACA 44-Series Wings with Aspect Ratios
of 8, 10, and 12 and Taper Ratios of 2.5 and 3.5*, NACA TN 1270, 1947 (NTRS 19930081871,
<https://ntrs.nasa.gov/citations/19930081871>). United States government work. The file as downloaded has 23,525,800 bytes and
SHA-256 `c68c8c4ed4eee7dc2ece3f8896ff3ec5222116da3199d415fcfc8c6b5b14b748`; its first 436 bytes come before the PDF header.

| File | Source |
|---|---|
| `experiment/tn1270_wings.csv` | Table I, typed from the scan |
| `experiment/tn1270_characteristics.csv` | Tables II (smooth) and III (rough), typed from the scan and checked against enlarged crops. The column `mach_fig3` was read from the lines of Fig. 3 |

## The test

| Quantity | Value |
|---|---|
| Wings | Seven, unswept, no dihedral: "the quarter-chord line was perpendicular to the plane of symmetry". Straight taper, "with parabolic tips extending over the outer 5 percent of the semispan" |
| Sections | NACA 44-series. Roots of 14.7% to 24%, tips of 12% (Table I) |
| Washout | 2.4° to 4.5° at the construction tip (Table I) |
| Span and area | 15 ft; 18.66 to 28.02 sq ft |
| Tunnel | Langley 19-foot pressure tunnel, air at about 0.0055 slug per cubic foot. Full span, on two struts (Fig. 2) |
| Reynolds number | 1.5 to 7.0 million on the mean aerodynamic chord. The tables are at 2.87 to 4.32 million |
| Mach number | 0.06 to 0.25. At the tables' Reynolds numbers 0.13 to 0.19 smooth and 0.13 to 0.20 rough, read from Fig. 3 to about 0.005 |
| Surface | Smooth, or rough: No. 60 carborundum grains (0.011 in) "over a surface length of 8 percent chord measured from the leading edge on both upper and lower surfaces" |
| Corrections | "Corrections for support tare and interference have been applied to all force-test data. Jet-boundary and air-flow-misalinement corrections have been applied to the angle of attack and drag coefficient." |
| Measured | Lift, drag and pitching moment from −4° to the stall, and the profile drag by wake surveys. No load along the span |

## What the report does not state

- **The size of the jet-boundary correction, and the test section.** Fig. 2 shows a round wall. A closed round section of 19 ft is
  assumed here, from that figure and the tunnel's name. With the classic factor of 0.125 for a small wing in such a tunnel, the
  correction is 0.71°, 0.57° and 0.47° per unit lift coefficient at aspect ratios 8, 10 and 12. That is 5.8%, 4.9% and 4.1% of the
  measured incidence per unit lift. The span is 0.79 of the diameter, so the factor the authors used was probably larger.
- **How the washout and the thickness vary along the span.** The symbols name a "construction tip chord" and the "twist at
  construction tip", and Fig. 1 shows the root and the tip chord lines crossing at the quarter chord. Two readings are run:
  - *Straight lines*: the surface is made of straight lines between the root section and the construction tip section. The twist is
    then $\epsilon_t\,\eta\,c_t/c$ and the thickness over the chord $(t_r(1-\eta)+t_t\,\eta)/c$, with $c$ the chord of the straight
    taper. This reading is the one scored. It is the developer's judgement, from the word "construction".
  - *Linear*: the twist and the thickness over the chord vary linearly with $\eta$.
- **The incidences the slope was taken over.** The text says "at low angles of attack".
- **The accuracy of the measurements.**

## What had been seen when this was written

- Tables I to III, with the report's own calculated columns, and its text: the calculated slopes were "as much as 4 percent lower
  than the experimental values" at aspect ratios 10 and 12.
- **The thin lattice is not blind.** Helmbold's formula for a thin wing gives 0.0857 per degree at aspect ratio 8.04 and 0.0930 at
  12.06, which is 4.5% and 6.9% above the measured smooth slopes. Their ratio is 1.085 against the measured 1.094.
- **Trials on a generic wing**, which is none of the seven: span 11, chords 1.6 and 1.0, 2° of linear washout, 4% camber at 0.4,
  12% thick at the tip, Reynolds number 4 million, 40 strips. They were run to find which settings the coupled layers converge with:

  | Root, layers | Incidence | Share of the area that couples |
  |---|---|---|
  | 18%, free transition, length 0.01, 0.05 and 0.15 | 2° | 49%, 49%, 40% |
  | 18%, free transition, $N$ = 5 | 2° | 64% |
  | 18%, trip at 0.08c | 2° | 42%, and 56% at a Reynolds number of 8 million |
  | 12% everywhere (NACA 4412), trip | 2° | 100% |
  | 15% everywhere (NACA 4415), trip | 2° | 25% |
  | 18%, 2% camber, trip | 2° | 81% |
  | 18%, no camber, trip | 2° | 100% |
  | 16%, trip | −4°, −3°, −2°, −1° | 100% at each |
  | 16%, free transition, length 0.05 | −4°, −3°, −2°, −1° | 74%, 94%, 99.8%, 100% |
  | 20%, trip | the same | 73%, 73%, 56%, 49% |
  | 24%, trip | the same | 49%, 42%, 36%, 30% |

  Every strip that fails with a trip says "no attached energy root", on the upper side at 0.97 to 1.0 of the chord or in the wake.
  With a rounded tip and 80 strips, the last strip, of chord 0.08, fails as well, and the result then says `converged: false`
  with 99.99% of the area coupled.
- **The bracket check below is not blind either.** The generic wing has aspect ratio 8.5, near that of the two wings that can be
  coupled. With a 16% root and a trip its coupled lift was −0.070, 0.014, 0.097 and 0.182 at −4° to −1°: 0.0839 per degree at Mach 0.
  Scaled roughly to aspect ratio 8.04 and Mach 0.13 that is about 0.083, near the measured smooth 0.0820. The margin of 2% below had
  been chosen before this was worked out, and was not changed.
- No run of `aero-wing` on a planform of Table I.

## What the model can run

`aero-wing` is meant to be compared as thickness with coupled layers: thickness raises the lift slope, the layers lower it, and
either alone is wrong by more than the question asked here. The trials show that the coupled layers do not converge on a section
with 4% camber that is 15% thick or more, with a trip, at 2°; near zero lift a 16% root still couples and a 20% root does not. Five
of the seven roots are 18.4% or thicker. So:

- **Thin** and **thick without layers** run on all seven wings and are published. Neither is scored: the first has the section slope
  of a thin wing and is known to be high, the second leaves the layers out.
- **Thick with coupled layers** is run on the two wings whose roots are 16% or thinner, 2.5-8-44,16 and 3.5-8-44,14.7, with a trip,
  near zero lift. That choice was made on convergence alone.
- On the other five the share of the area that couples at −2° is published.

A trip at 0.08c is not the report's rough wing. The grains thicken the layer, and a trip only makes it turbulent. It is not the
smooth wing either, whose layers are laminar further back. So the tripped model should lie between the two measured slopes, which
are 5.9% and 3.4% apart on these two wings.

## Settings frozen before the first run

- **Planform.** Lengths in feet, semispan 7.5. A straight taper from the root chord $c_s$ to the construction tip chord, $c_s$ over
  the taper ratio, with a straight unswept quarter-chord line. Over the outer 5% of the semispan the chord is that of the taper
  times $\sqrt{(1-\eta)/0.05}$, and the leading edge moves back by 0.4 of the chord it loses, so that the tip touches the
  construction tip chord 0.4 of it behind its leading edge (Fig. 1). $c_s$ is chosen so that this planform has the area of Table I.
- **Sections.** At $\eta$ = 0, 0.05, …, 0.95, then where the chord factor is 0.9, 0.8, …, 0.1, then at the tip with a factor of 0.05.
  The NACA 44 mean line, 4% at 0.4, on every section. `aero-wing` twists about the leading edge and the wings are twisted about
  the quarter chord; the height that differs is at most 0.02 ft and is left out.
- **Lattice.** 80 strips by 8 panels, cosine spacing, as on the semispan wing.
- **Lift coefficient.** On the area of Table I.
- **Incidences.** −4°, −3°, −2° and −1° of the root chord. The slope, the angle of zero lift and the pitching moment at zero lift
  come from the least-squares line through the four.
- **Mach number.** `mach_fig3` of the data file, in the thin and the thick runs. `aero-wing` refuses layers with a Mach number, so
  the coupled slope is run at Mach 0 and multiplied by the thick slope with the Mach number over the thick slope without.
- **Layers.** `trip_x_over_c` 0.08, `transition_length_over_c` 0.01, `coupling` `displacement`, and everything else at its default. The
  Reynolds number is Table III's, times the mean chord over the mean aerodynamic chord, since `aero-wing` takes it on the mean chord.
- **An incidence counts** if the thickness converged, at least 99.5% of the area coupled, and every strip that failed lies in the
  outer 5% of the semispan. The slope needs at least three incidences that count.
- **Walls.** None: the report's incidences are corrected.

## Limits

| Check | Limit |
|---|---|
| Each of the seven planforms: area of the lattice against Table I | within 0.2% |
| The same: mean aerodynamic chord of the frozen planform against Table I | within 1% |
| The two coupled wings: incidences that count | at least 3 of 4 |
| The two coupled wings: how far the slope lies outside the bracket from the measured rough slope to the measured smooth one, over the smooth one | below 2% |
| Thin lattice: slope of 2.5-12-44,24 over that of 2.5-8-44,24, against the measured smooth 0.0870/0.0795 | within 3% |

Published without a limit:

- The thin and the thick slope of all seven wings, against the measured smooth and rough ones and the report's own calculations.
- The angle of zero lift, the pitching moment at zero lift and its slope with the lift, with both readings of the washout.
- The scored slopes with the linear reading, and the thin slopes on 160 strips by 16 panels.
- 2.5-8-44,16 against 2.5-8-44,24: the same planform with a 16% and a 24% root. The measured slope falls by 3.0% smooth and 5.4%
  rough.
- The share of the area that couples at −2° on the five wings with thicker roots.

## Basis

- **The margin of 2%.** The slopes are printed to four decimals, but they were taken from faired curves: perhaps 1%. The
  jet-boundary correction is 5.8% of the incidence at aspect ratio 8, and its factor is not stated: perhaps a fifth of that, 1.2%.
  The Mach number adds 0.9% and is known to a fifth of that. The strips with thickness carry 1.1% too little lift on a rectangular
  wing ([thickness-limits.md](thickness-limits.md)). These add in quadrature to about 2%.
- **A model that is right should lie below the smooth slope**, because its layers are turbulent from 0.08c and the smooth wing's are
  not. So a result near the upper end of the bracket already means the model is somewhat high.
- **The 3%.** The report's own calculation misses the same ratio by 2.5%: 0.0848/0.0795 against 0.0870/0.0795.

## What each result would mean

Written before the run.

- **Above the smooth slope by more than 2%.** The model is too high on a wing whose wall correction is stated. The 6% on the
  semispan wing is then less likely to be that test's walls alone.
- **Inside the bracket.** The level is right to within the bracket's width, 3% to 6%. That is consistent with the semispan wing's
  excess coming from its walls, and it does not prove it.
- **Below the rough slope by more than 2%.** The model is too low here, and the semispan wing's excess is not explained.
- **The thin lattice above the smooth slopes by 4% to 7%** says nothing about the walls. The rough and the smooth tables differ by 3%
  to 9% in slope, so these sections lose lift slope to their layers, and a thin wing has none.

Whatever the bracket shows, it rests on two wings of aspect ratio 8, near zero lift, with a trip that is neither of the tested
surfaces. Every result is reported whether or not it meets its limit, and nothing is tuned to it.

## First run

Of 4d10e6d, on 21 December 2026, with the program of c1e8016. Nothing was changed for it.

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Area of the lattice against Table I, seven planforms | −0.02% to −0.06% | 0.2% | yes |
| Mean aerodynamic chord against Table I | +0.3% to +0.7% | 1% | yes |
| Incidences that count, 2.5-8-44,16 and 3.5-8-44,14.7 | 4 and 4 | at least 3 | yes |
| Coupled slope outside the bracket, 2.5-8-44,16 | **2.9% above the smooth slope** | 2% | **no** |
| The same, 3.5-8-44,14.7 | **3.9% above the smooth slope** | 2% | **no** |
| Thin slope of 2.5-12-44,24 over 2.5-8-44,24, against the measured ratio | +0.03% | 3% | yes |

| Wing | Measured smooth | Rough | Thin | Thick | Thick and coupled, trip | Area coupled at −2° |
|---|---:|---:|---:|---:|---:|---:|
| 2.5-8-44,16 | 0.0820 | 0.0774 | 0.0841 (+2.6%) | 0.0920 (+12.2%) | 0.0844 (+2.9%) | 100% |
| 2.5-10-44,20 | 0.0860 | 0.0796 | 0.0887 (+3.2%) | 0.0991 (+15.3%) | | 25% |
| 2.5-12-44,24 | 0.0870 | 0.0792 | 0.0920 (+5.8%) | 0.1051 (+20.7%) | | 13% |
| 2.5-8-44,24 | 0.0795 | 0.0732 | 0.0841 (+5.7%) | 0.0948 (+19.3%) | | 13% |
| 3.5-8-44,14.7 | 0.0812 | 0.0785 | 0.0839 (+3.3%) | 0.0913 (+12.4%) | 0.0844 (+3.9%) | 100% |
| 3.5-10-44,18.4 | 0.0852 | 0.0790 | 0.0889 (+4.3%) | 0.0988 (+15.9%) | | 30% |
| 3.5-12-44,22.1 | 0.0870 | 0.0795 | 0.0927 (+6.5%) | 0.1052 (+21.0%) | | 10% |

Slopes per degree; in brackets against the measured smooth slope.

- **The coupled slope is above the smooth wing's on both wings**, by 2.9% and 3.9%, and above the rough wing's by 9.0% and 7.5%. By
  the rule written above, the model is too high on a wing whose wall correction is stated. The two limits are recorded as known in
  `tn1270.py` and are reported at every run.
- **The linear reading** gives the same coupled slopes within 0.06%. (Corrected after the review: this first said 0.05%.)
- **The thin lattice** is 2.6% to 6.5% above the smooth slopes, more on the thicker roots, as expected.
- **The ratio across aspect ratio agrees.** From aspect ratio 8 to 12 at one root thickness the thin slope rises by the measured
  ratio within 0.03%. The report's own calculation misses it by 2.5%. (Reworded after the review: the heading first said that
  the ratio "is right".)
- **Thickness alone moves the slope the wrong way.** On the same planform, a 24% root in place of a 16% one lowers the measured
  slope by 3.0%. The thin lattice gives −0.1% and the thick one +3.1%.
- **The straight-line reading fits the measured angles of zero lift better with the thin lattice.** It is within 0.01° to 0.35° of
  the smooth ones with it, and 0.01° to 0.60° more positive with the linear reading. This was not scored. (Corrected after the
  review: this first said 0.02° to 0.35° and 0.01° to 0.66°, and did not say that it holds for the thin lattice only.)
- **160 by 16 panels** change the thin slopes by 0.01% to 0.04%.
- **The pitching moment at zero lift** is 0.005 to 0.020 more negative than measured, thin or thick.

Worked out after the run, so not a test: the section behind these strips is known to have a lift slope 3.6% above Ladson's for a
tripped NACA 0012 in two dimensions ([chapter 12](../../docs/theory/12-wing-strips.md)). On a wing of aspect ratio 8 the slope is
0.76 of the section's, so the same excess on these sections would put the wing 2.7% high. That is the size of the least excess
found here. (Revised after the review. This paragraph first went on to say that the result points at the section and not at the
lattice, and that 4% to 5% of the semispan wing's excess is then not explained by the section. Neither follows; see below.)

## After the review

One reviewer and then one verifier of the fixes, on 22 December 2026, after the first run. The scored results did not change.

- **Passes of the coupling.** An incidence could count although the coupling had stopped at the program's ceiling of 40 passes,
  unsettled: the program's own `converged` is false as soon as one strip fails, the last strips of the rounded tip do fail, and
  so the script could not use it. An incidence now also needs fewer than 40 passes. The eight scored incidences took 3 at most.
- **One condition the script still cannot see.** The program's `converged` also needs every strip's lift to be one that its
  thick section can carry. The result does not say so by itself, and the `thickness.converged` of a coupled result belongs to
  the run without layers. That run converged at the same four incidences, at lifts close to the coupled ones, so a strip that
  could not be carried is unlikely here; it was not checked.
- **The tip.** The frozen planform's tip is not that of Fig. 1. Its parabola has the vertex at the tip and meets the straight
  edges at an angle; the figure has each edge turn tangentially into the tip, which removes a sixth of the tip's rectangle where
  the frozen one removes a third. With the figure's tip and the area of Table I:

  | | Frozen planform | The tip of Fig. 1 | The report |
  |---|---|---|---|
  | Span over the root's thickness, six wings | 34.80 to 34.85 | 34.93 to 35.00 | 35 |
  | The same, 2.5-8-44,24 | 23.21 | 23.33 | 23.3 |
  | Mean aerodynamic chord against Table I | +0.3% to +0.7% | −0.04% to +0.07%, and −0.24% on 3.5-12-44,22.1 | |

  The −0.24% is the table's own: its 1.382 ft for 3.5-12-44,22.1 does not follow the other two wings of that taper, whose
  pattern gives 1.378 ft. The scan reads 1.382, with the third digit struck over. All of Table I was checked against the scan
  again after the review.

  So the frozen root chord is 0.4% to 0.5% too large, and the limit of 1% on the mean aerodynamic chord let that through. The
  frozen planform stays the scored one. The figure's tip is now run beside it without limits: the thin slopes are 0.08% to 0.19%
  lower with it, and the coupled slopes are 2.8% and 3.8% above the smooth wing's in place of 2.9% and 3.9%.
- **The angle of zero lift with the other models**, model less measured smooth. Thickness alone: −0.61° to −0.23° with straight
  lines and −0.24° to +0.42° with the linear reading, so it does not tell the readings apart. Thickness and layers, two wings:
  +0.15° and +0.07° with straight lines, +0.80° and +0.63° with the linear reading.
- **What the result does not show.**
  - The 2.9% and 3.9% are over the smooth wing, and a tripped model should lie below it. The excess is between those and the 9.0%
    and 7.5% over the rough wing. The section's known 3.6%, which is for a NACA 0012 at a Reynolds number of 6 million, accounts
    for the lower end only, if it holds for these sections at all.
  - The ratio across aspect ratio cannot clear the lattice. It rests on one pair and the thin model; with thickness the ratio is
    1.2% above the measured one; the measured slopes are good to about 1%; and an error of the lattice that put the wing of aspect
    ratio 8 3% high would move the ratio by under 1%.
  - The 7.4% of the semispan wing is a median error in section load, not a slope, so no remainder can be taken from it here. And
    nothing in this comparison tests that tunnel's walls.
- **The Mach factor** of the coupled slope uses the rough table's Mach number, since the coupled run has that table's Reynolds
  number. With the smooth table's the factor would differ by about 0.03% (an estimate from the two Mach numbers, not a run).
- **The rough slope of 2.5-8-44,24**, quoted above as 5.4% below that of 2.5-8-44,16: the report says the roughness on that wing
  "was lighter than on the other wings".
- **The table** `wing-tn1270.csv` of the first run had unquoted commas in its model names. It was written again.

## Two more wings, written before they were run

Added on 22 December 2026, with [issue #100](https://github.com/khalilsb/Telltale/issues/100). The developer set this, and the
owner has not reviewed it. It was committed before the coupled slope of either wing was computed.

**What changed in the model.** The coupled section has a second, gentler start, which is tried when the first one fails
([chapter 12](../../docs/theory/12-wing-strips.md#strips-that-change-the-lift)). Sections that the first start finds are found
as before, so the scored rows of 2.5-8-44,16 and 3.5-8-44,14.7 did not change in any digit.

**What had been seen when this was written.**

- The share of the area that couples at −2° on the five other wings, with the new start:

  | Wing | Root | Before | Now |
  |---|---|---|---|
  | 2.5-10-44,20 | 20% | 25% | 99.97% |
  | 3.5-10-44,18.4 | 18.4% | 30% | 99.98% |
  | 3.5-12-44,22.1 | 22.1% | 10% | 52% |
  | 2.5-12-44,24 | 24% | 13% | 43% |
  | 2.5-8-44,24 | 24% | 13% | 40% |

- Nothing else of a coupled run on these five wings: no lift, no slope, and no other incidence.
- The first two wings: 2.9% and 3.9% above the smooth slope, where their thin lattice is 2.6% and 3.3% above it.
- The thin and the thick lattice on the two wings added here: 3.2% and 4.3% above the smooth slope thin, 15.3% and 15.9% thick.
- So this is not a blind test. From the first two wings I expect the coupled slope of the two added wings to lie 3% to 5% above the
  smooth one, and so to miss the limit as well.

**The wings.** 2.5-10-44,20 and 3.5-10-44,18.4, chosen as the first two were: on the share of the area that couples, which must
reach 99.5% at −2°, and on nothing else. The other three wings stay out.

**Settings.** Those frozen above, without a change: the frozen planform, the washout along straight lines, 80 strips by 8 panels,
−4° to −1°, the trip at 0.08c, the Reynolds number of Table III, and the factor for the Mach number from the thick wing. An
incidence counts by the rule above, with the ceiling of 40 passes that the review added.

**Limits.**

| Check | Limit |
|---|---|
| Each of the two added wings: incidences that count | at least 3 of 4 |
| Each of the two added wings: how far the slope lies outside the bracket from the measured rough slope to the measured smooth one, over the smooth one | below 2% |

The brackets are 0.0796 to 0.0860 for 2.5-10-44,20 and 0.0790 to 0.0852 for 3.5-10-44,18.4.

Published without a limit: the two slopes against the smooth and the rough one, the angle of zero lift, and the largest number of
passes. The linear reading and the tip of Fig. 1 are not run on these two wings.

**What each result would mean.**

- *Above the smooth slope by more than 2%, like the first two:* the excess is not special to aspect ratio 8 or to roots of 16% and
  thinner. It still says nothing on whether the lattice or the section causes it.
- *Inside the limit:* the excess shrinks with aspect ratio or grows smaller on a thicker root. With two wings that differ in both,
  the two cannot be told apart.
- *Fewer than three incidences count:* the wing is reported as not run, and the share of the area at each incidence is given.

**A caution on these two.** Their roots are found only by the gentle start, and they lie near the edge of what the attached layers
can describe: the shape factor at the trailing edge of a NACA 4418 at −2° is 2.4, against 2.1 on a NACA 4415 there. The slope of
the model is less sure on them than on the first two wings, by an amount that is not known.

### First run of the two added wings

On 22 December 2026, with the addition above as committed in 7981984.

| Wing | Incidences that count | Smallest share of the area | Most passes | Slope | Above the smooth | Above the rough |
|---|---:|---:|---:|---:|---:|---:|
| 2.5-10-44,20 | 3 of 4 | 94.4% | 4 | 0.0882 | +2.51% | +10.7% |
| 3.5-10-44,18.4 | 4 of 4 | 99.92% | 3 | 0.0887 | +4.10% | +12.3% |

- **Neither meets the 2%.** Both lie above the smooth slope, as the first two wings do. The expectation above was 3% to 5%:
  3.5-10-44,18.4 lies in it and 2.5-10-44,20, at 2.51%, just below it. They are recorded as known in `tn1270.py`.
- **The caution above was written before the run,** with the rest of the addition. After the run its heading was given the
  words "written beforehand" (88f3eb3); the review asked for the committed text to stand as it was, and it does again.
- **One incidence of 2.5-10-44,20 does not count:** 94.4% of its area couples there. Its slope is the line through the other
  three.
- **The factor for the Mach number** is 0.98% and 1.03% on these two wings, against 0.6% on the first two.
- **The angle of zero lift** is 0.31° and 0.28° above the measured smooth one, and 0.09° and 0.02° below the measured rough one.
- **The other three wings** couple 52%, 43% and 40% of their area at −2°
  ([issue #102](https://github.com/khalilsb/Telltale/issues/102)).
- The scored rows of the first two wings did not change in any digit.
- **Seven rows without a limit moved in the eighth digit** against the run before the second start: the slopes and one
  angle of 2.5-8-44,16 with the linear reading and with the tangent tip, and the slopes of 3.5-8-44,14.7 with the tangent
  tip. The lift at −3° differs by 2e-9 and the same strips fail in the end
  ([`coupled-start-limits.md`](coupled-start-limits.md), the corrections at its end).

## After the change of transition, 31 December 2026

Transition [no longer feels its own switch](switch-limits.md). The layers of these wings turn turbulent ahead of the trip on some strips, so the coupled slopes move: 3.2%, 4.2%, 2.7% and 4.3% above the smooth wings' in place of 2.9%, 3.9%, 2.5% and 4.1%.
The four limits stay missed. With the linear reading of the washout, one of the four incidences of 3.5-8-44,14.7 no longer counts, with 99.2% of the area coupled. `tn1270.py` now records the new values as known. The tables above are those of the first run.
