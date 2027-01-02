# Limits for the drag of the NACA 44-series sections

Set on 30 December 2026 and committed before `section_drag.py` was run or any computed drag of these sections was looked at. The developer
set them, and **the owner has not reviewed them**.

## Why

The first use of this project is to rank wings at matched lift, in attached cruise and climb. That needs the drag of a section, and above all
the difference between the drags of two sections. So far the drag of a section has been compared with measurements on the NACA 0012 only.

## The source

NACA Report 824, pages 141 to 143, as for the [lift slope](section-slope-limits.md#the-source). [`r824_drag.py`](r824_drag.py) reads every
symbol of the drag plots into `experiment/r824_drag.csv`: smooth at Reynolds numbers of 3, 6 and 9 million, and with standard roughness at
6 million. The drag is from a survey of the wake.

| | |
|---|---|
| Reading a symbol | A square of the grid is 0.001 in drag and 37 pixels. The reading is good to about 2 pixels: 0.00005, or 1%. Where two symbols overlap, as at lifts of 0.4 and 0.6 on the NACA 4412, up to twice that |
| Mistake found | The first reading took zero lift on the page of the NACA 4415 two lines too far to the right, because its axis starts at −1.4 and not at −1.6. It was corrected before any computed drag was looked at |
| Scatter | Single symbols lie up to about 0.0003 off the curves drawn through them |
| Mach number | Not stated, at most about 0.17 |

## What is compared with what

- **Smooth, with predicted transition.** The smooth models kept a laminar layer over a good part of the chord. The model has no trip and predicts
  its transition, with $N_{\text{crit}}=9$, the default.
- **Rough, with a trip at 0.08c.** The roughness is 0.011 in grains over the first 0.08c of both sides. It makes the layer turbulent there, and
  it also thickens it, which a trip does not. So the tripped model has to lie **below** the rough drag, and above the smooth one. How far below
  is not known, so there is no limit on the distance.

## What had been seen when this was written

- The measured drag of all three sections.
- Which incidences converge, from a run that did not print the drag. At 6 million with predicted transition: NACA 4412 from −6° to 2°, 4415
  the same without 0°, 4418 from −6° to −2°, 0° and 2°. With the trip: up to 8°, 5° and 1°, the 4418 without 0°.
- On the NACA 0012: drag 2.6% below Ladson's with a trip, and 1.2% below with predicted transition ahead of that trip
  ([chapter 10](../../docs/theory/10-validation.md)). Beside XFOIL at 1 million, with free transition and without coupling, transition comes
  0.10c to 0.12c earlier and the drag is 14% higher within ±3°.
- The lift of these sections is 4% to 5% too steep ([limits](section-slope-limits.md)). Comparing at the same lift takes most of that out.

**So the smooth drag is expected to be too high.** No computed drag of a cambered section has been compared with a measured one before.

## Settings frozen before the first run

- **Model.** `aero-verify --coupled-section`, the section that `aero-wing` puts behind a strip, transition length 0.01c, everything else at its
  default, Mach 0.
- **Incidences.** Every degree from −6° to 8° at 6 million, and every second one at 3 and 9 million.
- **Lift.** The comparison is at lift coefficients of 0, 0.2, 0.4 and 0.6. The model's drag is interpolated linearly in lift between converged
  incidences at most 2° apart, and the measured one between the symbols on both sides, by a cubic that keeps the shape (PCHIP). A lift that
  the model does not reach is left out and named. A section needs at least three of the four.

## Limits, all at 6 million

| Check | Limit |
|---|---|
| NACA 4412, 4415, 4418: lifts of the four that can be compared, smooth and tripped | at least 3 |
| **Smooth, predicted transition:** mean error of the drag over those lifts, each section | within 5% |
| **Difference between sections, smooth:** drag of the 4415 and of the 4418 over that of the 4412 at the same lift, mean, against the measured ratio | within 3% |
| The same with a trip, against the rough ratio | within 3% |
| Tripped: between the smooth and the rough drag at every lift compared | yes |

Published without a limit:

- The error at each lift, and at 3 and 9 million.
- How the drag falls from 3 to 9 million, computed and measured.
- Where transition is predicted. The report does not give it.
- The tripped drag over the rough one.

## Basis

- **The 5%** is what the model's drag on the NACA 0012 is good to, 2.6% low in the mean, with room for the reading and the scatter.
- **The 3% between sections**: 1% for each reading and up to 2% for the scatter of a mean of a few symbols, in quadrature. It is also what the use
  needs: the measured sections differ by about 7% (4415) and 16% (4418), so an error of 3% still ranks them.

## What each result would mean

Written before the run.

- **Ratios within 3%, level off by more than 5%.** The model can rank these sections, and its totals carry a bias that is much the same on all.
- **Ratios off by more than 3%.** The model cannot be trusted to rank sections of different thickness. That comes before any wing.
- **Smooth too high and tripped below the rough by a like amount as on the NACA 0012.** Then the place of transition is the first thing to look at, not
  the turbulent layer.
- **Whatever it shows, it covers one family, thickness from 12% to 18%, and lift up to 0.6.** Working lift in climb is higher, and the coupled layers do
  not reach it on the thicker sections ([#102](https://github.com/khalilsb/Telltale/issues/102)).

Every result is reported whether or not it meets its limit, and nothing is tuned to it.

## First run

On 30 December 2026, with the limits above as committed in 3a2bc38 and the programs of 6235727.

| Check, 6 million | NACA 4412 | NACA 4415 | NACA 4418 | Limit | Met |
|---|---:|---:|---:|---:|---|
| Smooth, predicted transition: mean error of the drag | +1.7% | 0.0% | **−6.0%** | 5% | not at 18% |
| Smooth: drag over that of the NACA 4412, computed and measured | | 1.046, 1.064 | 1.071, 1.158 | | |
| The error of that ratio | | −1.7% | **−7.5%** | 3% | not at 18% |
| Trip against rough: drag over that of the NACA 4412, computed and measured | | 1.055, 1.067 | 1.106, 1.128 | | |
| The error of that ratio | | −1.1% | −1.9% | 3% | yes |
| Tripped drag between the smooth and the rough one | yes | yes | yes | yes | yes |
| Lifts that can be compared, smooth and tripped, of 4 | 4, 4 | 4, 4 | 4, 3 | 3 | yes |

The two misses are recorded as known in `section_drag.py`.

- **The smooth drag was expected to be too high, and it is not.** The expectation came from the NACA 0012 beside XFOIL without coupling.
- **The agreement at 6 million is partly a crossing.** The computed drag falls faster with the Reynolds number than the measured one. From 3 to 9 million it
  falls by 20%, 22% and 17% on the three sections, the measured one by 13%, 15% and 13%:

  | Smooth, mean error of the drag | 3 million | 6 million | 9 million |
  |---|---:|---:|---:|
  | NACA 4412 | +5.7% (2 lifts) | +1.7% | −2.9% |
  | NACA 4415 | +4.4% (2 lifts) | 0.0% | −4.7% |
  | NACA 4418 | −1.2% | −6.0% | −4.7% |

- **It is also a mean over lifts with errors of both signs.** At 6 million the error on the NACA 4412 goes from +5% at zero lift to −2% at a lift of 0.6, and
  on the 4415 from +6% to −3%. On the 4418 it is −4% to −8%.
- **The measured ratio is not steady either.** The smooth NACA 4418 has 11%, 16% and 12% more drag than the 4412 at 3, 6 and 9 million, over the lifts that can
  be compared. At 3 million that is from two lifts only. The computed one has 5%, 7% and 10% more. At 9 million the error of the ratio is −1.9%. So the scatter of the test may be larger than the 2% allowed for, and part of the miss may be the test's.
- **By the rule written above, the model is not to be trusted to rank sections of different thickness,** at least not up to 18% with free transition. It has the
  right order everywhere, but it gives too little drag to thickness in every one of these comparisons.
- **The tripped drag** is 22%, 23% and 24% below the rough one in the mean, and 18% to 28% by lift.
- **Two mistakes in the script** were corrected after this run. Two checks had the same name, and the figure joined points across incidences that do not
  converge. No value changed.

## After the review

One reviewer, on 30 December 2026. No scored value changed. The reviewer read the axes and the 6 million symbols again and agreed with the table.

- **What the text above leaves out: transition is nearly always at laminar separation.** That is so for 47 of the 52 transitions at 6 million, mostly at the break of the mean line at 0.4c. The critical amplification of 9
  and the transition length hardly enter.
- **The drag then depends on the number of panels,** which had not been looked at. `section_drag.py` now publishes it, without a limit. Fewer incidences converge at some counts, so gaps of up to 4° are bridged here:

  | Panels, mean over lifts of 0, 0.2 and 0.4 | 400 | 512 (default) | 600 | 700 |
  |---|---:|---:|---:|---:|
  | NACA 4412, error of the drag | −1.4% | +3.0% | +5.4% | +5.2% |
  | NACA 4418, error of the drag | −7.5% | −5.3% | −3.7% | −2.7% |
  | Error of the ratio of the two | −6.3% | −8.1% | −8.5% | −7.5% |
  | NACA 4412 at −4°: transition on the upper side, x/c | 0.57 | 0.44 | 0.40 | 0.40 |

- **So the missed level on the NACA 4418 is not a firm result,** and neither is the level that was met on the NACA 4412. With 600 or 700 panels they change places. **The missed ratio is firm.** The reviewer also found it missed with other curves through
  the symbols, with random reading errors, and with transition lengths of 0.02c and 0.05c.
- **The 3 million ratio is weak evidence** that the test scatters. It has two lifts, and two symbols of it lie 0.0002 to 0.0003 off the curves of the report.

## Later

**31 December 2026: the program changed, and with it the results.** Transition no longer feels its own switch ([switch-limits.md](switch-limits.md)). The comparison was repeated with the same limits. The tables above are those of the first run.

| 6 million | First run | Now | Limit | Met |
|---|---:|---:|---:|---|
| NACA 4412, 4415, 4418, smooth: mean error of the drag | +1.7%, 0.0%, **−6.0%** | −4.0%, **−5.2%**, **−9.3%** | 5% | only on the 4412 |
| Error of the ratio to the 4412, smooth: 4415, 4418 | −1.7%, **−7.5%** | −1.3%, **−5.5%** | 3% | not on the 4418 |
| The same, tripped against rough | −1.1%, −1.9% | −1.0%, −1.4% | 3% | yes |

The level is the same within 0.1% with 400 to 700 panels and from both starts. **The good level of the first run was partly luck.** What follows was written before this change.

The [comparison on the NACA 230-series](section-drag-230-limits.md#after-the-first-run-one-case-many-results) found, also on 30 December 2026, that the coupled layers with predicted transition have many converged states. On the NACA 4412 the drag differs by up to 9.4%
between the two starts of the program. So two statements above are too strong: that the critical amplification hardly enters, and that the number of panels alone moves the level. Much of the change with panels is a change of state: with 400 panels the NACA 4412 at −4° has transition at 0.57c and a drag of 0.00624, just as from the gentle start with 512. The missed ratio stands: 5.7% too low from the other start.
