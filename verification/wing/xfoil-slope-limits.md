# Limits for the section's lift slope against XFOIL

Set on 23 December 2026 for [issue #105](https://github.com/khalilsb/Telltale/issues/105), and committed before XFOIL was run with
layers on any section scored here. The developer set them, and the owner has not reviewed them.

## Why

The coupled NACA 4412, 4415 and 4418 are 4.4%, 5.3% and 5.4% steeper than the smooth lines of NACA Report 824
([section-slope-limits.md](section-slope-limits.md)). Either the model has a fault of its own, or any method of this kind gives
such a slope at these conditions, or the measurements are low. XFOIL solves the same kind of model, an integral layer with lag
coupled to a panel method, and was written by others. It shares the kind of closure with this model, so agreement does not show
that both are right. It shows that the excess is not a fault of this code alone.

## The reference

XFOIL 6.99 (M. Drela and H. Youngren), the Windows program, `xfoil.exe`, 1,002,125 bytes, SHA-256
`c17342f84ae260c2b11a74cd0e2fb8189a5f8954c6bb7a8467a0f27055c7faea`. The copy was on the developer's machine, and where it was
downloaded from is not known. The tests do not run it: its lift is stored as a table.

## What had been seen when this was written

- The model's slopes on all the sections below, and the measured ones.
- *What the model's slope reacts to,* NACA 0012 and 4412 at 6 million, trip at 0.08c. The number of panels, the shortest panel at
  the edge and the direction of the wake move it by 0.1% or less. The trip, from 0.02c to 0.30c, moves it by at most 1.2%. A wake of
  0.5 to 10 chords gives the same slope when its intervals are as long. Intervals of half the length make it 0.1% steeper. So the
  discretisation is not the cause.
- *XFOIL without layers,* on the coordinates of this model: slopes of 0.12070 on the NACA 0012 and 0.12096 on the NACA 4412, where
  the model has 0.12070 and 0.12097.
- *XFOIL with layers on the NACA 2409,* which is not scored, to find settings that converge: 0.1105 per degree with the settings
  below, against 0.1116 of the model, which is 1.0% steeper. With 160 to 240 panels XFOIL's slope moves by 0.1%, and with
  $N_{\text{crit}}=9$ it is 0.2% lower.

So a difference of about 1% is expected, and the test is not blind to that extent.

## Settings frozen before the scored runs

- **Sections.** NACA 4412, 4415 and 4418, and the NACA 0012. XFOIL gets 241 points of the shape that the model uses, with its closed
  trailing edge, and puts 200 panels of its own on it.
- **Conditions.** Reynolds number 6 million, Mach 0, trip at 0.08c on both sides. $N_{\text{crit}}=25$, so that the layer stays laminar
  up to the trip as in the model. The results with 9 are published. Up to 300 iterations.
- **Incidences.** −4° to 0° in steps of 1° on the cambered sections, −4° to 4° in steps of 2° on the NACA 0012. The slope is the
  least-squares line through the incidences at which both converge, and needs at least three.

## Limits

| Check | Limit |
|---|---|
| Slope without layers, the model against XFOIL, four sections | within 0.2% |
| Incidences at which both converge, each section | at least 3 of 5 |
| Slope with layers, the model against XFOIL, NACA 4412, 4415 and 4418 | within 2% |
| The same, NACA 0012 | within 2% |

Published without a limit: XFOIL's slope against the smooth and the rough lines of Report 824 and, on the NACA 0012, against
Ladson; the lift lost to the layers in both; the angle of zero lift in both; everything with $N_{\text{crit}}=9$.

## Basis

- **The 0.2%** allows for the four decimals of XFOIL's lift, 0.05% of a slope over 4°, and for its panels.
- **The 2%** is the limit that the sections and the wings were given against the measurements, so that the three can be read side by
  side. It is less than half of the excess that is to be explained.

## What each result would mean

- **Within 2% of XFOIL, and XFOIL more than 2% above the smooth lines** on all three sections: most of the excess is not a fault of
  this code. It belongs to the method, with its closures, or to the measurements. This comparison cannot tell these two apart.
- **More than 2% above XFOIL, and XFOIL within 2% of the smooth lines:** the fault is in this model. The next step is one incidence
  compared station by station.
- **Anything else** is a split, and is reported as one, with the share of each section's excess that XFOIL has too.

Whatever comes out, nothing in the model is changed or tuned by this piece.

## First run

On 23 December 2026, with the limits above as committed in 12b18bd. The four limits on the slope with layers are not met.

| Section | Model | XFOIL | Model over XFOIL | Limit | Met | Model over the measured slope | XFOIL over it |
|---|---:|---:|---:|---:|---|---:|---:|
| NACA 4412 | 0.1119 | 0.1094 | +2.35% | 2% | **no** | +4.4% | +2.0% |
| NACA 4415 | 0.1116 | 0.1069 | +4.46% | 2% | **no** | +5.3% | +0.8% |
| NACA 4418 | 0.1102 | 0.0995 | +10.79% | 2% | **no** | +5.4% | −4.8% |
| NACA 0012 | 0.1126 | 0.1103 | +2.06% | 2% | **no** | +4.2% | +2.1% |

The measured slopes are the faired smooth lines of Report 824, and Ladson's for the NACA 0012. Without layers the four slopes agree
within 0.01% (limit 0.2%, met). Both converge at 5, 5, 4 and 5 of 5 incidences (at least 3, met). With $N_{\text{crit}}=9$ the
differences are 2.5%, 4.6%, 10.8% and 2.1%.

- **By the rule above this is a split.** XFOIL has 0.46 and 0.15 of the model's excess on the NACA 4412 and 4415 and 0.50 on the NACA
  0012. On the NACA 4418 it lies below the measured line. The 1% expected from the NACA 2409 was wrong for these sections.
- **The layers of the model take too little lift compared with XFOIL's,** and the difference grows with the thickness: 7.5%, 9.8% and
  13.0% of the slope against 9.6%, 13.7% and 21.5%.

**Where the two differ.** A look after the result, without limits, at one incidence: the cambered sections at −2°, the NACA 0012 at 2°.
Up to 0.9c the edge speeds agree within 1.5% and the displacement thicknesses within 5%. At the edge the model's speed is 1.7% to 2.4%
higher on both sides, and its displacement thickness is 12% to 23% smaller on the upper side and 10% to 17% on the lower one. Why is not
known.
