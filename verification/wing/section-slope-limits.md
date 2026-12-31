# Limits for the lift slope of the NACA 44-series sections

Set on 22 December 2026 and committed before `section_slope.py` was written or run. The developer set them, and the owner has not
reviewed them.

## Why

With thickness and coupled layers the four wings of NACA TN 1270 that can be run have lift slopes 2.5% to 4.1% above the measured
smooth ones ([tn1270-limits.md](tn1270-limits.md)). Either the section behind the strips is too steep, or the wing built from the
strips is. This compares the section alone with the same section measured in two dimensions, and carries the difference to the wings.

## The source

Abbott, von Doenhoff and Stivers, *Summary of Airfoil Data*, NACA Report 824, 1945 (NTRS 19930090976,
<https://ntrs.nasa.gov/citations/19930090976>). United States government work. The file has 25,700,816 bytes and SHA-256
`9f27283b704821192fc9dba4ed625f62002903b5127bc869cd04ac0a5cc54efd`. [`r824.py`](r824.py) reads both tables from it.

| File | Source |
|---|---|
| `experiment/r824_slopes.csv` | Fig. 38(a): the faired lines of lift slope against thickness, smooth and rough, at a Reynolds number of 6 million |
| `experiment/r824_lift.csv` | Pages 141 to 143: lift against incidence of the NACA 4412, 4415 and 4418, traced between the symbols |

| Quantity | Value |
|---|---|
| Tunnel | Langley two-dimensional low-turbulence pressure tunnel, 3 by 7.5 ft, closed. Models of 2 ft chord across its whole width |
| Lift | From the pressures on the floor and the ceiling, corrected for the walls |
| Rough | 0.011 in carborundum over the first 0.08c on both surfaces, covering 5% to 10% of it: the grain and the extent of TN 1270's |
| Slope | "at values of the lift coefficient approximately equal to the design lift coefficient", at 6 million |
| Mach number | Not stated. TN 1270 says "not exceeding 0.17" of the section data it took from this tunnel |

**TN 1270 calculated its wings from section data of this tunnel**, so the sections and the wings are linked by the original authors
too. Their lifting line gives slopes 0.4% above to 3.8% below the measured smooth ones on the four wings.

## What the source does not settle

- **The faired lines are not the 44 series alone.** They pass through five families. The symbols of the 44 series lie under others
  at 12% and 15%. The report says that camber up to 4% has "no systematic effect" on the slope. At 18% the smooth symbol of the 44
  series is about 0.6% above the line, and at 21% the rough one is about 5% below it.
- **The two readings of the source disagree.** Per degree, smooth:

  | Section | Faired line | Traced curve, −3° to 1° | Traced curve, −3° to 3° |
  |---|---:|---:|---:|
  | NACA 4412 | 0.1072 | 0.1087 | 0.1076 |
  | NACA 4415 | 0.1060 | 0.1024 | 0.1030 |
  | NACA 4418 | 0.1045 | 0.1004 | 0.1008 |

  The faired line is 1.4% below the traced curve on the first and 3% to 4% above it on the other two. The traced points are good to
  about 0.1° and 0.005 in lift, which is 2% to 3% of a slope over 4°. The faired line is the scored one: it is the authors' own
  slope, and reading it adds only about 0.2%. On two of the three sections it is also the choice kinder to the model.

## What had been seen when this was written

**This is not a blind test.** Both sides were known:

- The lift of these sections at a Reynolds number of 4 million, with the same trip, from [coupled-start.csv](coupled-start.csv).
  Between −4° and 0° the slope is 0.1114, 0.1110 and 0.1087 per degree on the NACA 4412, 4415 and 4418. That is 4%, 5% and 4%
  above the faired smooth lines.
- Both tables above.
- The slopes of the four wings.
- A NACA 0012 tripped at 0.05c at 6 million: 0.1119 against Ladson's 0.1080, 3.6% above.

**So the section checks are expected to miss their limit.** They are kept because the limit is the one the wings were given, and
the two can then be read side by side. Not seen: any run at 6 or 3 million, and the slopes carried to the wings. A rough estimate
of those, with 0.76 to 0.80 of the section's excess reaching the wing, is 3.0% to 3.7%, which would leave −1.2% to +0.8% to the
wings.

## Settings frozen before the first run

- **Sections.** NACA 4412, 4415 and 4418. The NACA 4421 converges at one incidence and the 4424 at none, so they have no slope;
  their measured ones are in the table of the source.
- **Model.** `aero-verify --coupled-section`, trip at 0.08c, transition length 0.01c, everything else at its default: the section
  that `aero-wing` puts behind a strip. Mach 0, with no correction. At Mach 0.1 to 0.17 one would raise the model by 0.5% to 1.5%.
- **Incidences.** −4°, −3°, −2°, −1° and 0°, the range all three converge in and the one nearest the wings'. The slope is the
  least-squares line through those that converge, and needs at least three.
- **Reynolds number.** 6 million for the scored slopes. 3 million is published.
- **Carried to the wings.** Prandtl's lifting line, on the frozen planform of each wing, with the slope of the local thickness at
  each station: once with the model's section slopes and once with the measured smooth ones. The ratio of the two wing slopes, less
  one, is the excess that the sections bring. The model's section slopes for this are at 4 million, the wings' own Reynolds number
  to within a third, at thicknesses of 12%, 14%, 16%, 18% and 20%, over −4°, −3° and −2°, where all five are expected to converge.
  The wing's excess divided by the excess the sections bring, both as ratios, is **what is left for the wing**.

## Limits

| Check | Limit |
|---|---|
| NACA 4412, 4415, 4418 at 6 million: incidences that converge | at least 3 of 5 |
| The same: how far the slope lies outside the bracket from the faired rough slope to the faired smooth one, over the smooth one | below 2% |
| The four coupled wings: what is left for the wing after its sections, either way | below 2.5% |
| The lifting line alone: slope of an elliptic wing of aspect ratio 8 against $a_0/(1+a_0/\pi A)$ | within 0.1% |
| The same: how the wing slope rises from thin to thick sections without layers, against `aero-wing`, four wings | within 1.5% |

Published without a limit:

- The slopes at 3 million, and at 6 million from −1° to 2° (nearest the design lift of about 0.5), where at least three converge.
- The slope without layers, and that of a thin section, $2\pi$ per radian.
- The model against the traced curves over −3° to 1°, smooth and rough, and the angle of zero lift of both.
- A NACA 0012 with the same trip, from −4° to 4°, against the faired line at 12% and against Ladson. It shows whether the two
  sources agree on a section measured in both.
- What the sections bring if the measured rough slopes are used in place of the smooth ones.

## Basis

- **The 2%** is that of the wings. For the sections: the symbols lie within about 1.5% of the faired lines from 12% to 18%; the
  Mach number is 0.5% to 1.5%, and it works against the model; the range of incidence moves the model's slope by about 0.5%. These
  add in quadrature to about 2%.
- **The 2.5%**: 2% for the wing's own measurement and 0.8 of 2% for the section's, in quadrature.
- **The 1.5%**: the strips with thickness carry 1.1% too little lift on a rectangular wing
  ([thickness-limits.md](thickness-limits.md)), and a lifting line has no chordwise extent.

## What each result would mean

Written before the run.

- **Sections above the bracket by more than 2%, and less than 2.5% left for every wing.** The excess of the wings is that of their
  sections, within the accuracy of the two tests. The place to look is then the coupled section, not the lattice.
- **Sections above the bracket, and more than 2.5% left on some wing.** Both share the excess, or the two tests disagree.
- **Sections inside the bracket.** The excess belongs to the wings, or to their test.
- **Whatever it shows, it does not say why the section is too steep.** The traced curves would make the excess of the two thicker
  sections 3% to 4% larger, so its size is known to a few percent of the slope only.

Every result is reported whether or not it meets its limit, and nothing is tuned to it.

## First run

On 22 December 2026, with the limits above as committed in e4e69ce and the programs of 6251f64. It took half a minute.

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Incidences that converge: NACA 4412, 4415, 4418 | 5, 5 and 4 of 5 | at least 3 | yes |
| Slope outside the bracket: NACA 4412 | **4.42% above the smooth slope** | 2% | **no** |
| The same: NACA 4415 | **5.29% above the smooth slope** | 2% | **no** |
| The same: NACA 4418 | **5.45% above the smooth slope** | 2% | **no** |
| What is left for the wing: 2.5-8-44,16 | −0.61% | 2.5% | yes |
| The same: 3.5-8-44,14.7 | +0.51% | 2.5% | yes |
| The same: 2.5-10-44,20 | −0.73% | 2.5% | yes |
| The same: 3.5-10-44,18.4 | +0.37% | 2.5% | yes |
| Lifting line on an elliptic wing | below 0.001% | 0.1% | yes |
| Rise from thin to thick sections, lifting line over `aero-wing` | +0.65% to +0.68% | 1.5% | yes |

- **By the rule written above, the excess of the wings is that of their sections,** within the accuracy of the two tests. The three
  section limits are recorded as known in `section_slope.py`.
- **The sections were expected to miss,** at 4% to 5% from the runs at 4 million. They miss by a little more at 6 million.
- **The estimate for the wings** was −1.2% to +0.8% left. The result is −0.7% to +0.5%.
- **The NACA 4418 fails at 0°** and converges at −1° and 1°, both from the gentle start: a hole like the one in
  [coupled-start-limits.md](coupled-start-limits.md). If another compiler finds 0°, the slope would be about 0.3% lower, so the
  recorded values may move by 0.5% before the test fails, where the other scripts allow 0.2%.
- **A step not planned: the traced curves carried to the wings.** With them the sections bring 5.9%, 5.1%, 6.5% and 6.9%, and
  −2.8%, −1.1%, −3.8% and −2.6% is left. Three of these would miss the 2.5%, on the low side. So the
  conclusion that the sections account for the excess holds for the faired lines, and the excess of the sections could be larger.
  The slope at 20% was extended from the other three.
- **The level of the lifting line** with the faired smooth slopes is 1.8% to 5.0% above the measured wings, where the report's own
  calculation is 3.8% below to 0.4% above. A lifting line has no chordwise extent. Only ratios of it are used here.

## After the review

One reviewer, on 22 December 2026, after the first run. The scored results did not change in any digit.

- **The step to the wings mixes conditions,** and the text above says too little about it. The wings' slopes include their Mach
  number, 0.6% to 1.0% of slope, and the model's sections do not. The model's section slopes are at 4 million and the measured ones at 6
  million. With the sections at 6 million −1.2%, 0.0%, −1.7% and −0.4% is left, and with the wing's Mach number as well −1.8%,
  −0.7%, −2.7% and −1.5%, in the order of the table. The third would miss the 2.5%, on the low side. The Mach number is that
  of the rough table, as in the coupled slope of the wing; with the smooth table's the third is −2.4%. So "−0.7% to +0.5%" is what
  the frozen rule gives, and not how well the remainder is known.
- **The traced curves carried to the wings** came from no committed code. `section_slope.py` now publishes them, and the two cases
  above, without limits. The slope at 20% is extended along those at 15% and 18%; the reviewer found that other ways to extend it
  move 2.5-10-44,20 by up to 0.7 points. With the committed one its sections bring 6.6%, where the first run's note says 6.5%.
- **All five thicknesses must have a slope at 4 million,** or the four wing checks cannot be made and the script fails. That is a
  limit, and it was not in the table of limits: the settings only say that all five are expected to converge. It needs 15 cases, and
  those at 18% and 20% are found only by the gentle start, so this is where another compiler is most likely to fail the test. The
  script now names the case.
- **The drift of 0.5%** allowed for the recorded values was also set after the first run.
- **The elliptic wing** tests one term of the series only. The rise from thin to thick sections is the check that covers the taper
  and the varying thickness.
- **The NACA 0012** in the chapter: Ladson's was tripped at 0.05c, the model's here at 0.08c, and the faired line is smooth.
- **The traced rough slope of the NACA 4418** equals its smooth one, where the faired lines differ by 6%: one more reason to score
  the faired lines.

## After the change of transition, 31 December 2026

Transition [no longer feels its own switch](switch-limits.md). The slopes of the NACA 4412 and 4415 at 6 million are now 4.6% and 5.5% above the smooth lines, in place of 4.4% and 5.3%, and that of the 4418 is the same. At most 1.0% is left for the wings, in place of 0.7%. Which limits are met does not change. The tables above are those of the first run.
