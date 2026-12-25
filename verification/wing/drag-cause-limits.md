# Limits for the cause of the drag error on the wing with sweep, twist and dihedral

Written on 24 December 2026, before the runs below. **Not reviewed by the owner.**

With [the better fit at the nose](nose-fit-limits.md) the drag from the pressure of the [wing on cut cells](../../docs/decisions/wing-cut-cells.md#a-better-fit-at-the-nose) with 20° of sweep, −4° of twist and 5° of dihedral is 0.00042 above its induced drag at 128 cells per chord, 23% of it. The limit was 10%.

## What was seen in stored output, before this was written

Forces over the area and the pressure of the stream, times $10^{-4}$. The wake lies along the chord line of the root, so the force along that line should be the induced drag minus the lift times $\sin 4°$, and the force across it the lift times $\cos 4°$.

| Case, new fit | Along the chord, 64 cells | 128 | Across, 64 | 128 |
|---|---:|---:|---:|---:|
| Section NACA 0012, 4° | −17.6 | −1.9 | 0.6 | −8.0 |
| Straight wing, 4° | −23.5 | −1.0 | −13.5 | −20.3 |
| Sweep, twist and dihedral | +2.3 | +4.2 | 3.9 | 1.1 |
| Turboprop-like wing | +0.7 | +3.2 | −15.0 | −11.9 |

So the error of the drag is one of the force along the chord. On the section, where the pressure is known everywhere, most of it is on the first 1% of the chord: −15 on the upper side and +2 on the lower at 64 cells, −7 and +4 at 128. With the exact speed on the same flat pieces of wall the force along the chord is still off by −10 at 64 cells and −1.2 at 128.

## Suspects

1. **One of the three angles,** by something in the method: the slanted grid, the start of the sheet, the root or the tip.
2. **The place of the nose in its cell.** Few pieces of wall make up the nose, and their errors cancel in part. On a section or a straight wing every row of cells cuts the nose in the same way. On a swept wing every row cuts it in another way. Then the small error of the straight wing is luck, and that of the swept wing is the mean.

## Tests

**A. One angle at a time:** wings of aspect ratio 6, NACA 0012, at 4°, with 20° of sweep only, −4° of twist only, 5° of dihedral only, from formulas, at 64 and 128 cells, with the settings of the wing with all three.

**B. The section at eight places in the grid,** an eighth of a finest cell apart, at 64 and 128 cells, at 4°.

$E$ is the error of the force along the chord at 128 cells.

| Question | Rule |
|---|---|
| Does an angle bring the error? | Yes, if $E$ of the wing with it alone is more than $2\times10^{-4}$ above the straight wing's $-1.0\times10^{-4}$. It is the cause by itself, if that is two thirds of the $5.2\times10^{-4}$ or more |
| Does the place in the cell matter as much as the error that is looked for? | Yes, if $E$ of the section changes by $4\times10^{-4}$ or more over the eight places |
| Does the nose explain the error of the swept wing? | Yes, if in addition the mean of $E$ over the eight places is $+2\times10^{-4}$ or more. If the mean is nearer to 0, the place only explains the straight wing's number, and the swept wing's error needs another cause |

If no rule is met, the cause stays open, and the text says so.

## Result of the first two tests

Error of the force along the chord at 128 cells, times $10^{-4}$, from `prototypes/amrex-wing/drag.py` ([table](../../prototypes/amrex-wing/drag-results.csv)): straight −1.0, dihedral −1.4, twist +1.2, sweep **+3.9**. Section at eight places: −1.9 to +1.4, mean 0.0.

By the rules, sweep is the cause by itself, twist brings a part, dihedral does not, and the place of the nose in its cell matters less than was asked for (3.3 against 4) and has a mean of 0.

That names an angle and not a reason. So the fits were tested on a flow that is known, the one around an endless swept wing, in the cells of the program's own fits (`swept_nose.py`, looked at without limits). Times $10^{-4}$, at 128 cells:

| Part of the error | Straight | 20° of sweep |
|---|---:|---:|
| Exact speed, added up over the flat pieces | −1.9 | −0.3 |
| Speed read by the fit from exact values in the cells | −1.7 | +0.9 |
| Left | +2.5 | +3.3 |
| The program | −1.0 | +3.9 |

So the straight wing has nearly the same error left, and errors at its nose hide it.

## Third test, written before its runs

**C. Twice the span:** aspect ratio 12 instead of 6, straight and with 20° of sweep, 128 cells, all else the same. An error at the root and the tip has the same force on both wings, so its part in the coefficient halves. An error along the whole span keeps its coefficient. With $E_6$ and $E_{12}$ the errors of the force along the chord,
the part of the ends at aspect ratio 6 is $2(E_6-E_{12})$ and the part along the span is $2E_{12}-E_6$.

| Question, for the swept wing | Rule |
|---|---|
| Is the error at the ends? | Yes, if their part is $2.6\times10^{-4}$ or more, two thirds of the 3.9 |
| Is it along the span? | Yes, if that part is $2.6\times10^{-4}$ or more |

**D. The section at the lift of the wing,** at 2.6° and eight places, 128 cells. Its mean error is the one that a long straight wing has along its span, whatever the place. No limit.

## Result of the third test

Error of the force along the chord at 128 cells, times $10^{-4}$:

| | Aspect ratio 6 | Aspect ratio 12 | Part of the ends | Part along the span |
|---|---:|---:|---:|---:|
| Straight | −1.0 | −1.4 | +0.7 | −1.7 |
| 20° of sweep | +3.9 | +3.9 | 0.0 | **+3.9** |

By the rules the error of the swept wing is along its span, and not at its ends.

**D.** The section at 2.6°, at eight places: −1.7 to +2.2, mean +0.7. Its exact flow is known, so here the error can be split without an assumption (`drag_parts.py`). The parts add up to the program's error within 0.16 at each place.

| Part, times $10^{-4}$ | Section, mean of eight places | 20° of sweep, from the table above |
|---|---:|---:|
| Flat pieces | −0.4 | −0.3 |
| Reading of the speed | −2.2 | +0.9 |
| Solution: the values of $r$ in the cells | **+3.5** | **+3.3** |

At 128 cells the solution seems to have the same error with and without sweep, nearly all of it on the first 3% of the chord. Without sweep the error of the reading has the other sign and hides most of it. With sweep it does not. For the swept wing the last row is what is left over, not a measurement. At 64 cells the same sum leaves 13.5 with sweep and 2.8 on the straight wing, where the section has 5.2. So the two do not agree on the coarser grid.

## Fourth test, written before its runs

**E. The section at 64 and 256 cells,** at 2.6° and eight places. At 64 cells the swept wing had 13.5 left over, 4.0 times that at 128. An error of the difference scheme falls with the square of the cell size.

| Question | Rule |
|---|---|
| Is the error of the solution one of the size of the cells at the nose? | Yes, if its mean falls by a factor of 3 to 5 from 64 to 128 cells, and again from 128 to 256 |

The slab of the section is narrower in these runs (`slab=8`, and for 256 cells `base=.125 half=128`). At 128 cells and 4°, `slab=8` gives the lift of the full width to all its digits, and the forces within $5\times10^{-8}$.

## Where the error of the solution comes from

From 64 to 128 cells the mean of the solution part falls from 5.2 to 3.5, a factor of 1.5. At 256 cells it is 2.3, again a factor of 1.5. **By the rule of test E it is not a plain error of the cell size.** The factor of 4 of the swept wing was that of a remainder, not of a measurement.

| Section at 2.6°, mean of eight places, $10^{-4}$ | 64 cells | 128 | 256 |
|---|---:|---:|---:|
| Flat pieces | −8.7 | −0.4 | 0.2 |
| Reading of the speed | −16.8 | −2.2 | −1.1 |
| Solution | 5.2 | 3.5 | 2.3 |
| The program | −20.5 | 0.7 | 1.2 |

The error of the program itself does not fall from 128 to 256 cells, because at 128 the parts cancel more.

Two ideas were tried on the section, without limits (mean of the solution part at 128 cells, $10^{-4}$):

| Idea | Result |
|---|---|
| The sheet has no load at the nose, so $r$ has to carry that part of the flow. Sheet with the load of a flat plate, in a trial copy | 5.3 to −0.3 at 64 cells, but 3.5 to 3.2 at 128, and 4.2 with the flow through each piece taken as a mean over it. **Not the cause**, dropped |
| The fit uses cut cells whose centre lies inside the wing | Without them the solution part falls from 3.5 to 0.9, and the reading part from −2.5 to +0.5 |

At 128 cells most of the error (2.7 of 3.5) comes from the stream along the chord, so from the thickness and not from the lift. At 64 cells it does not (−0.1 of 5.3). The script for this split, and the one for the seven weights below, are not kept. At a centre inside the wing there is no flow. The value of $r$ there stands for the open part of the cell, and near a round nose, less than two cells from the singularity, that is not the flow continued to the centre.

Seven weights near the wall were compared on the section at 64 and 128 cells. The plain rule, no cell with its centre inside the wing, is as good as the smoother ones at 128 cells and has no number to choose. At 64 cells its mean is better than before (−1.9 against −12.5 on the first 10% of the chord), and its spread over the places in the grid is worse (31 against 7).

## Limits for the change, written before any wing was run with it

The section was used to choose the rule, so it is no test. The wings are one. The rule applies only to the fit in square-root coordinates. `inside=1` keeps the cells, as before.

| Check | Limit |
|---|---|
| Drag from the pressure at 128 cells, against the induced drag: 20° of sweep alone, and sweep, twist and dihedral together | 10% |
| Twist alone, dihedral alone, the straight wing and the turboprop-like wing, the same | 10% |
| Every other check of `fit.py` that was met | still met |
| Lift and circulation | the same digits |
| `inside=1` | the same digits as before in everything |

These limits are not reviewed by the owner.

## Results: two limits missed, the rule is not kept

| Check, 128 cells unless given | Before | With the rule | Limit | Met |
|---|---:|---:|---:|---|
| Sweep, twist and dihedral together: drag over induced drag − 1 | 23% | 6.1% | 10% | yes |
| Sweep alone | 5.5% | −2.2% | 10% | yes |
| Twist alone | 2.8% | −0.8% | 10% | yes |
| Dihedral alone | −5.3% | −6.3% | 10% | yes |
| Straight wing | −4.6% | −6.4% | 10% | yes |
| **Turboprop-like wing** | 8.1% | **16.4%** | 10% | **no** |
| **NACA 43013 at 64 cells, new fit against the old, 15% to 50% of the chord** | 0.009 | **0.028** | 0.02 | **no** |
| All other checks of `fit.py` that were met | | | still met | yes |
| Lift and circulation: section, straight, all three, turboprop, 64 and 128 cells | | | same digits | yes |
| `inside=1`: section and all three, at 64 cells | | | same digits | yes |

The change of the drag is $+2.4\times10^{-4}$ on the turboprop-like wing and $-3.1\times10^{-4}$ on the wing with all three. It is spread along the span and not only at the tip. The outer eighth of the wing with all three has 29% of it, and the outer quarter of the turboprop-like wing almost none.

**The section at 2.6°, where the rule was chosen, did not predict the wings.** There the rule moves the mean error by only +0.4. The turboprop-like wing has nearly the same lift, and its drag moves by +2.4. With sweep alone it moves by −3.8. Why is not known.

Choosing at one angle was a mistake as well. At 4° the same section gets worse in the runs of `drag.py`: the mean error goes from 0.0 to 2.7, and the largest minus the smallest from 3.3 to 6.3 ($10^{-4}$). The stored output holds each stream on its own, so other angles need no new runs. `nose_cells.py` gives the mean error over the eight places, and in brackets the largest minus the smallest, at 128 cells:

| Cells of the fit at the nose | 0° | 2.6° | 4° | 6° |
|---|---:|---:|---:|---:|
| All, as before | 1.2 (4.8) | 0.8 (3.9) | 0.3 (3.3) | −0.8 (6.9) |
| Centre outside the wing | 0.0 (6.7) | 1.2 (6.4) | 3.0 (6.2) | 6.7 (6.2) |
| Weight rising from 0 at the wall to 1 a cell away | 0.0 (4.0) | 1.6 (3.7) | 3.8 (3.4) | 8.4 (3.0) |
| Weight rising from half a cell inside to half a cell outside | 1.3 (7.2) | 1.8 (6.2) | 2.4 (5.0) | 3.8 (4.5) |

Putting the value of a cut cell at the middle of its open part, instead of its centre, is far worse (−37 to −68). At 64 cells every rule has a mean error above 15 at some angle.

**So leaving out the cells inside the wing is not a fix, and they are not the whole cause.** They bring part of the error of the solution, but they also hold the fit at the wall. Without them the error of the section grows with the lift. On the wing with all three the shift happens to go the right way.

What is known: the error comes from the nose, along the span and not from the tip, and from sweep more than from twist or dihedral. On the section the solution has an error there, which the reading hides at 128 cells. It falls by only 1.5 when the cells are halved. That the swept wing has the same error, without the reading to hide it, fits at 128 cells but was not measured. **What makes this error of the solution is not known.** The place of the nose in the grid changes the drag of the section by 3 to $7\times10^{-4}$, depending on the angle. The $3.9\times10^{-4}$ at 2.6° is 21% of the induced drag of the wing with all three.

The program keeps the old rule. `inside=0` selects the one tried here, whose scores are in `drag-results-outside.csv`.
