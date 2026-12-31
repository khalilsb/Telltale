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
