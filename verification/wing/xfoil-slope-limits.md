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
higher on both sides, and its displacement thickness is 12% to 23% smaller on the upper side and 10% to 17% on the lower one. The next
section gives the cause.

## Why the two differ at the edge

Looked for on 23 December 2026, after the scored run. Nothing here has a limit, and the scored result above stands. The variants of
the model were first built outside the repository. The model is unchanged.

**The cause is one term of XFOIL's equation at a sharp edge.** Both codes close the panel equations by asking for no velocity along the
bisector, at a point just inside the edge. Wall vorticity, wall sources, wake sources and the free stream all drive a velocity there. The
model counts all four. XFOIL 6.99 leaves out the wake sources (`QDCALC` in `xpanel.f`, under "sharp TE gamma extrapolation also has no
source influence"), and counts the other three (`GGCALC`). It reports a sharp edge on all four sections, so this is the equation it uses.

1. *Each half agrees when it is given the other's input.* With XFOIL's displacement, the model's outer flow gives lifts of 0.2211, 0.2108,
   0.1937 and 0.1580 on the NACA 0012, 4412, 4415 and 4418, where XFOIL has 0.2209, 0.2111, 0.1935 and 0.1574. On XFOIL's edge speeds
   the model's layers give its displacement thickness at the edge within 1.5%, and within 6% on the NACA 4418.
2. *XFOIL's slope depends on its panel at the edge, and the model's hardly does.* Without layers XFOIL's slope stays within 0.07% on the
   same panels.

   | Section | XFOIL, last panel 0.009c to 0.011c | 0.005c to 0.006c (scored) | 0.0006c to 0.0008c | Model over XFOIL, scored | Model over the finest |
   |---|---:|---:|---:|---:|---:|
   | NACA 0012 | 0.1101 | 0.1103 | 0.1116 | +2.1% | +0.9% |
   | NACA 4412 | 0.1090 | 0.1094 | 0.1111 | +2.3% | +0.7% |
   | NACA 4415 | 0.1059 | 0.1069 | 0.1102 | +4.5% | +1.2% |
   | NACA 4418 | 0.0932 | 0.0995 | 0.1074 | +10.8% | +2.6% |

   From 0.0012c to 0.0007c XFOIL's slope still rises on all four. Over the last, small step it still does on the NACA 4415 and 4418 only.
   Fits to it give no reliable limit.
   At the edge of the NACA 0012 at 2° XFOIL's speed dips at one node, 0.866, 0.844, 0.866 with 200 panels, and the dip shrinks with the
   panel, to 0.860, 0.855, 0.860.
   Panels of half the length and wake intervals of a sixth move the model by about 0.2% or less on the first three. On the NACA 4418 it then
   converges at 3 of 5 incidences only.
3. *Without that term the model gives XFOIL's speed at the edge,* on all four sections. With XFOIL's displacement as input:

   | Speed at the edge node | NACA 0012 | NACA 4412 | NACA 4415 | NACA 4418 |
   |---|---:|---:|---:|---:|
   | XFOIL | 0.844 | 0.849 | 0.829 | 0.818 |
   | Model without the term | 0.851 | 0.857 | 0.837 | 0.826 |
   | Model as it is | 0.962 | 0.974 | 1.009 | 1.076 |

   The lift for a given displacement does not show it: it is the same within 0.0005 with and without the term.
4. *Coupled without that term, the model does what XFOIL does,* on the first three sections. Its slope falls to 0.5%, 0.9% and 2.1% below
   XFOIL's, from 2.1%, 2.3% and 4.5% above, and it now rises as the edge panel shrinks. At the edge its $H$ on the upper side is 1.758,
   2.004 and 2.333, where XFOIL has 1.759, 1.997 and 2.315 and the model as it is has 1.675, 1.868 and 2.070. On the NACA 4418 this
   variant converges at one incidence of five. So the term explains somewhat more than the difference, and a smaller one of the
   opposite sign is left, whose cause is not known.
5. *Which of the two leaves the flow inside the body at rest,* as the method assumes: the one with the term. In the coupled flows of the
   first three sections, the speed on the bisector from 0.0004c to 0.1c inside the edge is at most 0.005 with it. Without it, it reaches
   0.10 to 0.17 at 0.0004c and 0.05 to 0.07 at 0.002c. The converged NACA 4418 with the term has at most 0.003.

XFOIL with the term put in was not run. No committed script repeats these: the displacement thicknesses in 1, the dip in 2, the NACA 4418
on fine panels, the speeds inside the body at 0.0004c, and the doubled dissipation below. Nor, after the review, the 13.5% with 0°, the
ratios of 2.8 to 17, the transition at 0.059c and the runs with the edge of the original formula.

**What this means for the excess over the measurements.** The columns "XFOIL over it" and the shares of the excess in the first run hold
for XFOIL's panels there and not in general. Over the measured lines XFOIL has:

| Section | Scored panels | Finest panels | Model |
|---|---:|---:|---:|
| NACA 0012 | +2.1% | +3.3% | +4.2% |
| NACA 4412 | +2.0% | +3.7% | +4.4% |
| NACA 4415 | +0.8% | +4.0% | +5.3% |
| NACA 4418 (−4° to −1°) | −4.8% | +2.8% | +5.4% |

So with fine panels at the edge, most of the excess on the first three sections, and half of it on the NACA 4418, is in XFOIL too. *After
the review, below, it is all of it on all four.* This comparison does not tell the closures and the thin layer at the edge from the measurements. Without the term the model is 1.6% and 1.1%
above the measured lines and 1.3% below on the first three. That is no reason to leave it out: it is nearer because the flow inside the
body is not at rest, its slope depends on the panel, and it loses the NACA 4418.

**Another difference, which is not the cause.** XFOIL doubles the dissipation in the wake, because a wake has two halves (`xblsys.f`).
The model does not, and neither does equation 66 of the MFOIL paper, which it follows. Doubling it makes the slopes 0.06% to 0.25%
steeper and the drag 0.03% to 0.14% higher. Whether the model should do so is a separate question.

## Limits for the committed script

Set on 23 December 2026 before `section_xfoil.py` was written. The developer set them, and the owner has not reviewed them.

**Against exact flows. Not run when this was written.** The four Kármán–Trefftz sections of `verification/airfoil/edge_sources.py` have
an exact flow with blowing through the wall and sources along the wake, the wake along the bisector of the edge. It says which treatment
of the edge is right, where the comparison with XFOIL only says that they differ. The sections have 256 panels, 0.004 of a side long at
the edge, and 20 wake intervals. The speed is the mean over a panel, over the free stream's.

| Check, with the wake's sources in the edge equation | Limit |
|---|---|
| Lift against the exact one, each section | within 0.1%, the limit of `test_displaced_section.py` |
| Speed on the two panels at the edge against the exact one, each section | within 0.02 |
| The same error without the wake's sources in the equation, over the one with them, each section | at least 2 |

If the last one fails, the exact flows do not favour the model's equation, and the text above has to say so.

**A guard, set after its value had been seen** (0.005): the speed inside the body on the bisector, 0.0004c to 0.1c ahead of the edge, in
the coupled flows of the four sections at the incidences above, is at most 0.01 of the free stream. It is not a test of a prediction.

Everything else that the script publishes has no limit.

**First run of the script,** 23 December 2026, with the limits as committed in b3f17f5. All of the limits in this section are met.

| Section | Lift over the exact one | Speed at the edge, error with the wake's sources | Without them | Ratio |
|---|---:|---:|---:|---:|
| 16° edge | +0.075% | 0.0049 | 0.0191 | 3.9 |
| 16° edge, cambered | +0.003% | 0.0039 | 0.0182 | 4.6 |
| 1° edge | −0.009% | 0.0007 | 0.0141 | 20.7 |
| 6° edge, drooped 12° | −0.077% | 0.0038 | 0.0181 | 4.7 |

The largest speed inside the body is 0.0048 with the wake's sources, and 0.105, 0.113 and 0.168 without them on the three sections that
converge. The script repeats the four slopes of the first run above to every digit given there. The model without the wake's
sources, made with a changed copy of the program until now, is the option `edge_feels_wake` of `aero-verify`.

## After the review

One reviewer, on 23 December 2026. No scored number changed. Everything in this section came after the results.

- **XFOIL with its edge opened by a hair has the model's slope,** on all four sections. The reviewer found this, and `xfoil_reference.py` now
  makes the runs. XFOIL uses its equation for a sharp edge below a gap of 0.0001 chords. From there on it asks for a streamline at the last
  node instead, and no equation leaves out the wake's sources. The panel across the gap is there on both sides of that limit. The gap is opened in proportion to $x$. With layers, 200 panels, the model over XFOIL:

  | Gap at the edge | NACA 0012 | NACA 4412 | NACA 4415 | NACA 4418 |
  |---|---:|---:|---:|---:|
  | 0.00009c, sharp to XFOIL | +2.03% | +2.33% | +4.39% | +10.52% |
  | 0.00011c, blunt to XFOIL | +0.04% | −0.31% | −0.24% | +0.08% |
  | 0.0003c | −0.31% | −0.58% | −0.60% | −0.43% |
  | 0.001c | −0.96% | −1.26% | −1.33% | −1.32% |

  The jump comes where XFOIL changes its equation and the section hardly changes: without layers its slope moves by 0.02% at most at a gap of
  0.00011c. At that gap the slope also depends much less on the last panel: from about 0.01c to 0.001c it moves by 0.1% to 0.4%, where that
  of the sharp edge moves by 1.3% to 15%. (The NACA 4412 misses one incidence with the longest panel, so it has two panels of three.)
  This confirms the cause on the NACA 4418 too, where the model without the term does not converge. It takes away the whole
  equation, not the one term.
- **So XFOIL has the whole excess over the measured slopes:** 4.2%, 4.7%, 5.5% and 5.4% at a gap of 0.00011c, where the model has 4.2%,
  4.4%, 5.3% and 5.4%. The rule above for a slope within 2% of XFOIL's then says that the excess belongs to the method, with its closures,
  or to the measurements. But that is a reading after the result. The scored comparison, with the edge closed, stays a split.
- **XFOIL's own solution leaves the wake out.** The reviewer put its dumped speeds and mass defect on its own panels. Along the bisector at its point
  inside the edge the velocity is −0.002 to −0.004 without the wake's sources, and −0.12 to −0.23 with them. So the program that was
  run does what the source says. No committed script repeats this.
- **The incidences of the slope are now fixed:** −4° to −1° on the NACA 4418, where 0° did not converge in the first run, and all five on the
  others. With 0° the 10.8% would be about 13.5%, so a compiler with which 0° converges would have failed the test. A recorded slope may move by
  0.005 before the test fails, as in `section_slope.py`.
- **The speed inside the body** is now taken from 0.002c inwards. The nearest point before, 0.0004c, is the point of the edge equation
  itself, where the model's speed is zero by construction. From 0.002c to 0.1c it is at most 0.005 with the wake's sources, and 0.047, 0.050 and 0.068
  without them. The guard of 0.01 stays.
- **What the limits against the exact flows test.** The same four flows had been run before with the model's equation, for the lift and for
  the speed further than 0.02 chords from the edge (`tests/python/test_displaced_section.py`). New were the speed at the edge and the other form.
  The limit of 0.02 does not tell the two forms apart, because both meet it. Only the ratio does. On the panels next to those two the
  other form is no worse. The reviewer varied the edge panels, the wake intervals and the sources on two sections: the ratio stays between
  2.8 and 17, and without the wake's sources the error does not fall as the panels shrink.
- **At the same last panel** the model without the term is 0.6%, 1.0% and 2.6% below XFOIL. The 0.5%, 0.9% and 2.1% above compare different panels.
- **Promised above and missing in the first run:**

  | | NACA 0012 | NACA 4412 | NACA 4415 | NACA 4418 |
  |---|---:|---:|---:|---:|
  | XFOIL's slope over the rough lines of Report 824 | | +4.5% | +5.1% | +1.5% |
  | Angle of zero lift, model | 0.00° | −4.01° | −3.94° | −3.84° |
  | Angle of zero lift, XFOIL | 0.00° | −3.93° | −3.80° | −3.56° |

- **The layer is not laminar up to the trip everywhere.** On the lower side of the NACA 4412 at −4° XFOIL has transition at 0.059c, ahead of
  the trip, even with $N_{\text{crit}}=25$.

One verifier, on the same day, checked the fixes.

- **The jump is at XFOIL's limit and nowhere else.** Between gaps of 0.000099c and 0.000101c its slope rises by 2.0%, 2.6%, 4.7% and 10.4%, in the order
  of the tables, and from there to 0.0005c by 0.5% to 0.8%. Opening only the upper or only the lower side gives the same within 0.1%.
- **The shared shape is not neutral.** Both codes close the trailing edge. With that of the original four-digit formula, open by 0.0025c to
  0.0038c, XFOIL is 6.4%, 6.9%, 8.4% and 9.5% above the measured slopes. So closing the edge does not explain the excess: it makes it smaller.
  What edge the tunnel models had was not looked up.

## After the change of transition, 31 December 2026

Transition [no longer feels its own switch](switch-limits.md). The slopes of the NACA 4412 and 4415 with layers are now 2.5% and 4.6% above XFOIL's, in place of 2.3% and 4.5%. The other two are the same. Which limits are met does not change. The tables above are those of the first run.
