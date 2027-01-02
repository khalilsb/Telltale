# Limits for the drag of the NACA 230-series sections

Set on 30 December 2026 and committed before any computed drag of these sections was looked at. The developer set them, and
**the owner has not reviewed them**.

## Why

The [comparison on the NACA 44-series](section-drag-limits.md) missed two limits on the 18% section. There, transition on the upper side was mostly at
laminar separation by the break of the four-digit mean line at 0.4c, so it was more a test of that break than of the way transition is predicted. The
question left open was whether the error with thickness goes away on a section without the break.

The NACA 23012, 23015 and 23018 have the same thickness form, at the same three thicknesses. Slope and curvature of their mean line are
continuous. The sections of regional turboprops are of this family.

## The source

NACA Report 824, pages 146 to 148, read by [`r824_drag.py`](r824_drag.py) into `experiment/r824_drag.csv`, 168 symbols. The remarks on
[reading and scatter](section-drag-limits.md#the-source) hold here too. The Reynolds numbers printed on the pages are 6.0 million, and near it 3.0 and 8.8 (NACA 23012),
2.6 and 8.9 (23015), 3.1 and 8.9 (23018).

**The measured drag has a step.** On the smooth 23012 and 23015 it falls by about 0.001 when the lift rises through a value near zero. That is what
happens when transition on the lower side moves back from the nose. So these plots say something about the place of transition, which those of the 44-series do not.

## What had been seen when this was written

- The measured drag of all three sections.
- From runs that did not print the drag, at 6 million, every degree from −6° to 8°:
  - **Which incidences converge.** Smooth: NACA 23012 from −5° to 2° without 0°, 23015 from −6° to 4°, 23018 from −6° to 5°. With the trip: all up to
    8°, on the 23018 up to 6°.
  - **Where transition is.** On the lower side it leaves the nose between lifts of 0.03 and 0.24 on the 23012, and between −0.08 and 0.02 on the 23015. **So the check on
    the step is not blind.**
- **Without the break, transition is still called laminar separation in most runs.** That was not expected. On the NACA 0012 at 0° the
  coupling causes it: with a quarter of the displacement, transition is by amplification at 0.346c, and with all of it at separation, at 0.330c.
- **But it does follow the critical amplification.** From 5 to 9 it moves back by typically 0.02c to 0.2c on nearly every side of the 230-series, and on
  the upper side of the NACA 4412 at −2° not at all. So this comparison does test the prediction, though not by itself.
- **It does not always follow it steadily.** A higher value sometimes puts transition a little further forward. So the converged result
  depends in part on how the iteration got there.

## Settings frozen before the first run

- **Model.** `aero-verify --coupled-section` with points: the five-digit mean line from its formula, and the panel spacing of the program. Transition length
  0.01c, critical amplification 9, 512 panels, everything else at its default, Mach 0.
- **Incidences.** Every degree from −5° to 5°, and at 6 million and smooth also every half degree from −1.5° to 2.5°.
- **Lift.** The comparison is at lift coefficients of −0.4, −0.2, 0, 0.2 and 0.3. The smooth 23012 does not converge above 0.35. Both drags are interpolated as for the
  44-series, over at most 2°. A lift that the model does not reach is left out and named. A section needs at least four of the five.
- **The step.** Measured: the lift at which the drag, linear between symbols, is halfway between that of the symbol at a lift of −0.09 and the lowest
  one. Computed: the lift at which transition on the lower side passes 0.2c, linear between converged incidences.

## Limits, all at 6 million

| Check | Limit |
|---|---|
| NACA 23012, 23015, 23018: lifts of the five that can be compared, smooth and tripped | at least 4 |
| **Smooth, predicted transition:** mean error of the drag over those lifts, each section | within 5% |
| **Difference between sections, smooth:** drag of the 23015 and of the 23018 over that of the 23012 at the same lift, mean, against the measured ratio | within 3% |
| The same with a trip, against the rough ratio | within 3% |
| Tripped: between the smooth and the rough drag at every lift compared | yes |
| **The step on the 23012 and the 23015:** computed lift against the measured one | within 0.1 |

Published without a limit:

- The error at each lift, and at the other two Reynolds numbers.
- The step at the highest Reynolds number.
- The mean error and the ratios with a critical amplification of 7 and 11, and with 400, 600 and 700 panels.
- Where transition is, and what the program gives as its cause.

## Basis

- **5% and 3%** are those of the 44-series, for the same reasons. The panels alone moved the level by about 5% there, so a level just inside or outside is
  no firm result, and the values with other panels have to be read beside it.
- **0.1 in lift** is about one degree. The symbols are 0.05 to 0.1 apart at the step.

## What each result would mean

Written before the run.

- **Ratios within 3%.** Then the error with thickness of the 44-series has to do with its mean line, or with what happens at the break.
- **The 23018 too low against the 23012 by about as much as the 4418 against the 4412.** Then the break is not the cause. The error comes with thickness, and
  the first use, ranking wings, cannot be trusted with different thicknesses.
- **The step at the right lift.** The prediction puts the change of transition on the lower side where the test has it.
- **A level that moves by more than 5% between a critical amplification of 7 and 11.** Then the level is set by that choice, and the test does not judge it.

Every result is reported whether or not it meets its limit, and nothing is tuned to it.

## First run

On 30 December 2026, with the limits above as committed in 6bb2b28, which also has the programs.

| Check, 6 million | NACA 23012 | NACA 23015 | NACA 23018 | Limit | Met |
|---|---:|---:|---:|---:|---|
| Smooth, predicted transition: mean error of the drag | −3.6% | −4.1% | **−6.7%** | 5% | not at 18% |
| Smooth: drag over that of the NACA 23012, computed and measured | | 1.021, 1.026 | 1.037, 1.071 | | |
| The error of that ratio | | −0.5% | **−3.1%** | 3% | not at 18% |
| Trip against rough: drag over that of the NACA 23012, computed and measured | | 1.053, 1.006 | 1.109, 1.034 | | |
| The error of that ratio | | **+4.7%** | **+7.3%** | 3% | no |
| Tripped drag between the smooth and the rough one | yes | yes | yes | yes | yes |
| Lift at the step, computed and measured | 0.088, 0.069 | −0.044, 0.004 | | within 0.1 | yes |
| Lifts that can be compared, smooth and tripped, of 5 | 5, 5 | 5, 5 | 4, 5 | 4 | yes |

The four misses are recorded as known in `section_drag_230.py`.

- **The NACA 23018 is compared at four lifts. The one left out is −0.4,** because the lift at −5° is −0.3994. It would have made the result worse: with a lift of −0.39 in its place the mean error is −7.2% and that of the ratio −3.6%.
- **Without the break the 18% section still gets too little drag against the 12% one.** Whether the break adds to that error cannot be told. The 3.1% is not a firm number: by lift, from −0.2 to 0.3, the error of the ratio is −3.4%, −6.4%, −5.3% and +2.3%. See also the two starts below.
- **The level is too low on all three sections,** at 6 million at every lift. By the rule above it is not judged on the NACA 23018, because on the same lifts the critical amplification, from 7 to 11, moves it by 6.0% of the measured drag. On the 23012 it is 4.3% and on the 23015 2.9%.

  | Smooth, 6 million, mean error of the drag | NACA 23012 | NACA 23015 | NACA 23018 |
  |---|---:|---:|---:|
  | Critical amplification 7 | −1.0% (4 lifts) | −1.4% (4) | −3.3% (4) |
  | 9, the default, with 512 panels | −3.6% | −4.1% | −6.7% (4) |
  | 11 | −5.4% | −5.1% | −8.9% |
  | 400 panels | −4.9% | −5.2% | −8.5% (4) |
  | 600 panels | | −2.4% | −5.0% |
  | 700 panels | | | −3.5% (4) |

  An empty place has fewer than four lifts.
- **The step is at the right lift at 6 million, but it does not move enough with the Reynolds number.** On the NACA 23012 the measured one goes from 0.07 to 0.18 between 6 and 8.8 million, and the computed one from 0.09 to 0.11. At the lowest Reynolds number it is off by 0.08 on the 23012 and by 0.14 on the 23015. On the
  23012 it is read across a gap of 0.16 in lift at 6 million, between −1° and 0.5°.
- **The tripped sections do not test thickness here.** Measured with roughness, the thicker sections have only 1% and 3% more drag, where the 44-series has 7% and 13%. The tripped drag is 16% to 37% below the rough one, and by the most on the NACA 23012
  at a lift of −0.4. What the grains add depends on the section and the lift, and a trip has none of it.

## After the first run: one case, many results

This was not planned, and it was looked at after the results above.

The program has [two starts](../../docs/theory/12-wing-strips.md) for the iteration, and uses the gentle one only when the standard one fails. Both were run on the same cases, at 6 million with predicted transition. **Both converge, to different states:**

| Section | Incidences at which both converge | Largest change of the drag | Largest move of transition |
|---|---:|---:|---:|
| NACA 23012 | 6 | 3.1% | 0.075c |
| NACA 23015 | 7 | 5.4% | 0.087c |
| NACA 23018 | 9 | 4.9% | 0.067c |
| NACA 4412 | 8 | 9.4% | 0.133c |
| NACA 4418 | 5 | 6.6% | 0.097c |
| NACA 0012, 0° to 3° | 4 | 5.4% | |

**They are two of many.** The review found that a run can also be started from a state of another critical amplification, and then stops at yet another place. The script now does that from 14 values between 5 and 30, always with 9 for the result:

| Case | Runs that converge | Different drags | Highest over lowest drag |
|---|---:|---:|---:|
| NACA 0012, 0° | 12 | 10 | +13.0% |
| NACA 23015, 1° | 13 | 12 | +9.0% |
| NACA 23018, 0° | 13 | 13 | +8.5% |

- **So the drag with predicted transition is not determined to better than about 10%.** That is more than the 3% that a comparison between sections needs. It is not a loose stopping rule: the reviewer's runs with a tolerance of 1e-7 kept the states of the two starts apart.
- **The reason is the switch at laminar separation.** The model turns the layer turbulent there at once, whatever the transition length. The displacement drops, and through the coupling
  the flow speeds up ahead of the drop and slows down steeply behind it: by 0.8 to 1.3 times the free stream a chord, against 0.15 to 0.33 in the other state at the same place. A laminar layer cannot pass that, so it separates where the switch already is.
- **The test of that:** when the critical amplification is raised from 9 to 30 in a converged state, not one of the 72 transitions at separation moves. The prediction has no say any more. Only a run from the start follows the critical amplification, because it is the way there that places the switch.
- **From the standard start the switch is more often too far forward.** Of the switches behind 0.1c on the 230-series, 14 of 47 have an amplification below 7 with the program's default, and 2 of 40 from the gentle start, both on the NACA 23018 at 4° and 5°. On the upper side of the NACA 4412 and 4418 the gentle start also stops at 5 to 6.
- **The ratio of the 18% to the 12% section depends on the start.** Over lifts of −0.2, 0 and 0.2, all that the gentle start reaches on both, it is 5.1% too low by default and 6.2% from the gentle start. The NACA 4418 is 7.5% too low against the 4412 by default and 5.7% from the gentle start, over four lifts. So the
  error with thickness is there on both families and from both starts, and its size cannot be compared between them.
- **The first explanation, in e8c376e, was wrong.** It said that the flow slows down *ahead* of the drop. It speeds up there.
- **The scored results are those of the program as it is,** from the standard start where it converges. From the gentle start the drag is 4.4%, 6.1% and 8.8% too low, over four lifts.

## After the review

One reviewer, on 30 December 2026. The data, the geometry, the frozen part of this file and the scoring were checked again and agreed. No scored result changed. What was wrong, and is corrected above:

- **"Two states" were many.** The spread was given as 5%, and in one case 9%.
- **It said that the error with thickness is smaller without the break.** The choice of the state moves the ratio by as much as the difference.
- The missing lift of the NACA 23018 was not named.
- The place of transition from the gentle start was said to be nearly the predicted one. That holds in the four cases of the figure, not everywhere.
- One symbol was missing, the NACA 23012 at 6 million and a lift of −0.72, half under another. There are 169 and not 168. It moves the measured drag at a lift of −0.4 by 0.02%.
- Two limits of the geometry checks in the script were not in this file: 1e-9 chords for the points against those of the program, and 0.03% of the chord for the ordinates up to half chord. They were set with the script, after the limits above. Nearer the tail the difference grows to 0.15%, because the program closes the trailing edge.

## Later

**31 December 2026: the program changed, and with it the results.** Transition no longer feels its own switch ([switch-limits.md](switch-limits.md)). The comparison was repeated with the same limits. The tables above are those of the first run.

| 6 million | First run | Now | Limit | Met |
|---|---:|---:|---:|---|
| NACA 23012, 23015, 23018, smooth: mean error of the drag | −3.6%, −4.1%, **−6.7%** | **−6.2%**, **−6.5%**, **−9.2%** | 5% | no |
| Error of the ratio to the 23012, smooth: 23015, 23018 | −0.5%, **−3.1%** | −0.2%, **−3.7%** | 3% | not on the 23018 |
| The same, tripped against rough | **+4.7%**, **+7.3%** | **+5.1%**, **+8.0%** | 3% | no |
| Error of the lift at the step: 23012, 23015 | 0.019, 0.048 | 0.031, 0.044 | 0.1 | yes |

A critical amplification of 7 in place of 11 now moves the level by 7.4%, 7.7% and 9.2% of the measured drag, so by the rule above it is not judged on any of the three. The sections about the many states describe the program before the change.
The script still computes them, with `onset_feels_switch`.
