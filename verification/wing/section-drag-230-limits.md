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
