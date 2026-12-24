# Limits for a wing on cut cells with sweep, twist and dihedral

Step 2 of [issue #40](https://github.com/khalilsb/Telltale/issues/40), after the [straight wing](cut-cell-wing-limits.md). Written on
23 December 2026, before the program could solve any of these wings. **Not reviewed by the owner.**

**Seen before these limits were written:** all of step 1. Nothing about these wings: neither the trial nor the reference had been run on one.

## The wings

All have the chord 1 along the stream, the NACA 0012 section, aspect ratio 6, square tips in a plane of constant $y$, and straight lines from the
root section to the tip section. The incidence is 4° at the root.

| Wing | Sweep | Tip against root, about the quarter chord | Dihedral | Rise of the trailing edge to the tip, in cells of 1/128 |
|---|---:|---:|---:|---:|
| Swept | 20° | 0° | 0° | 0 |
| Twisted | 0° | −4° | 0° | 7 |
| All three | 20° | −4° | 5° | 40 |

A regional turboprop has less sweep than this. The third wing is there because its edge leaves the grid plane the most.

## The method under test

The grid is slanted, $z'=z-Z(y)$, so that the straight trailing edge lies on one of its planes. The remainder $r$ then has small cross
terms, which are iterated. The vortex sheet is flat on each half and lies in the plane of the edge and the wake.

## The reference

The 3D panel method of `aeroflow.thick_panel`, extended to these wings, on 30 × 15, 60 × 30 and 120 × 60 panels and the limit of the three, with
its wake where the trial has it. It must pass these checks first:

| Check of the reference | Limit |
|---|---|
| Straight and tapered wings against the present function, same panels | 0.1% |
| Middle of a very long wing swept by 20°, against the 2D panel method and the theory of the infinite swept wing | 1% |
| Two finest grids, each wing: lift, section load inboard of 90% | 0.5%, 0.5% |

If the last one is missed, a finer grid is needed before the trial can be judged.

## Limits

Grids: 32, 64 and 128 cells per chord at the wing. "Finest" is 128. The first four are those of the straight wing.

| Check | Limit |
|---|---|
| Each wing, finest grid: lift from the circulation against the reference | 0.5% |
| Each wing, finest grid: section load inboard of 90% of the semispan, largest difference over the reference's largest load | 1% |
| Each wing: change of lift from 64 to 128 cells per chord | 0.5% |
| Each wing, finest grid: lift from the pressure on the wall against the lift from the circulation | 2% |
| The sheet's velocity against direct integration, with sweep and dihedral | 0.1% |
| Flow of dipoles inside the wing, known exactly, 64 cells: RMS error of the potential beside the wing on the slanted grid, over that on the straight one | 1.5 |
| The straight wing of step 1 with the new program, 64 cells: change of lift | 0.05% |
| Largest mass imbalance of a cell outside the finer grids, cross terms included | $10^{-8}$ |
| Volume of the wing on the finest grid against the exact one | 0.5% |
| Change of lift at 64 cells per chord with each of these: the grid turned by 2° about the span, leading edge at another place in its cell, two more passes of the cross terms | 0.2% each |

The load is divided by its largest value here, not by the local one, because the twisted wing carries little near its tip.

Reported without a limit: the load outboard of 90%, the drag from the pressure, what is left of the flow around the edge, passes, time and memory.

## What the result decides

- All limits met: cut cells carry the wing. Go on to step 3, a wing read from a surface mesh.
- Lift or load missed, but the error at least halves from 64 to 128 cells per chord: go on to step 3, and say what grid the limits would need.
- Lift or load missed and the error does not fall: find the cause. If it lies in the edge and cannot be removed, the 3D panel method on the
  surface mesh (#83) is the way for the wing.

Settings are not tuned after the comparison. If one has to change, the first result stays here.

## Changed before the runs on 64 and 128 cells

Two rules above did not work as written. Both were changed on 23 December 2026 before any run on these wings at 64 or 128 cells. At 32 cells per chord two of the three
had finished, with a lift 0.42% (swept) and 0.39% (twisted) below the finest panel grid. The third finished shortly after, at 0.92% below it.

- **The limit of the three panel grids.** The formula of step 1 takes the error to fall by the same factor each time. On the wing with all three
  the lift goes 0.17858, 0.17865, 0.17852, and the formula has no meaning. Now the error is taken as $ah+bh^2$ with $h$ the panel size, which always
  has a limit: $(8c-6b+a)/3$ for the values $a$, $b$, $c$ from coarse to fine. The distance from the finest grid is reported as the reference's uncertainty.
- **The dipole check** first compared only cut cells with their centre in the flow. On the straight wing the wall above the dipoles lies such that the worst
  cells were left out, and the ratio came out at 6. A wing turned by half a degree without any slant gave the same. It now compares the cells of
  the finest grid with their centre in the flow, cut or not. Open cells with their centre inside the wing are still left out. The error is 0.63% on the straight grid, around the straight wing,
  and 0.55% on the slanted one, around the wing with all three. So the ratio of 0.86 compares two different wings as well as two grids.

## The reference made again, after the review

Written on 23 December 2026 after all runs of the trial, and before the new reference was computed for any of the three wings in full. The limits above do not change.
The review found a flaw in the reference, so every comparison is made again, whatever comes out.

- **The flaw.** The panel method had an error that grows with dihedral: in the middle of a very long wing with 30° its load was 30% too high. With 5° it was 0.7% of the load.
  The part of the stream along the climbing strips was lost. `lofted_wing` now carries it, and the same wing is right to about 1% more than without dihedral.
- **The grids.** At 12 panels along the chord the lift was then followed from 24 to 192 strips. It converges only as the width of the strips, and the three grids used so far, finer in both
  directions at once, mixed that with the error along the chord. Seen in this study: lift 0.3038, 0.17585 and 0.17831 with 12 × 192 panels, which is not yet a value to compare with.

**The new rule.** The strips narrow towards the tip and the root. The value is taken from two separate series, both with the error $ah+bh^2$ of above:

$$
L=L_{12\times24}+\bigl(L_{\infty\times24}-L_{12\times24}\bigr)+\bigl(L_{12\times\infty}-L_{12\times24}\bigr),
$$

with 24, 48 and 96 panels along each side of the chord at 24 strips, and 48, 96 and 192 strips at 12 panels. The same sum without the limits predicts the grid 48 × 96, which is
solved as a check: it must agree within 0.2% in lift and within 0.3% of the peak in load inboard of 90%. How far it is off is the reference's stated uncertainty, or
the change of the limit when the coarsest grid of each series is left out, if that is larger.

### Its result: the reference fails its check

23 December 2026. The sum of the two series against the grid 48 × 96, for the swept, the twisted and the wing with all three:

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Lift, predicted against found | +0.004%, −0.186%, −0.203% | 0.2% | **no** |
| Load inboard of 90%, the same, largest | +0.02%, −0.18%, −0.21% | 0.3% | yes |
| Trial at 128 cells against this reference: lift | −0.15%, +0.26%, +0.15% | 0.5% | not judged |
| Trial at 128 cells against this reference: load inboard of 90%, largest | +0.64%, +0.53%, −0.89% | 1% | not judged |

With twist the errors along the chord and along the span do not simply add. Against the grid 48 × 96 itself the root load of the wing with all three is 1.22% too low, and lift 0.58%.
So this reference cannot decide the load of that wing, and by the rule at the top a finer one is needed.

### The third rule for the reference

Written on 23 December 2026 after the result above, and before any of the new grids was solved. All nine grids of 24, 48 and 96 panels by 24, 48 and 96 strips are solved.
For each number of panels the limit of the three strip counts is taken, and then the limit of these three values, both with the error $ah+bh^2$. That needs no sum of errors.

- **Check:** the three strip counts at 48 panels predict the grid 48 × 192, which is solved. It must agree within 0.2% in lift and 0.3% of the peak in load inboard of 90%.
- **Uncertainty:** the difference to the limit from the two finest grids each way (error $ah$), or the miss of the check, whichever is larger.
- **Verdict:** a limit of the trial counts as met or missed only if it stays so when the reference moves by its uncertainty. Otherwise the table says "not decided".
- The trial's runs stay as they are. The three wings are also run at 128 cells with pieces of the sheet of at most a quarter chord, which had helped at the root at 64 cells. That is reported beside the
  first result and does not replace it.

### Its result: the reference holds, and one limit of the trial is missed

24 December 2026. The grid 48 × 192 is predicted within 0.04% in lift and 0.03% in load for all three wings, and the uncertainty is at most 0.10% in lift and 0.08% in load.

**The wing with all three misses the limit of the load:** −1.21% at the root at 128 cells, against 1%, and −1.39% at 64. The other limits are met. The error does not halve, so by the rule above the cause had to be found.

**The cause** is the sheet at the root and not the edge. The spline that carries the load along the span is its own mirror image, so it has no slope at the root, but sweep and twist bend the load there. With pieces of 1/2, 1/4, 1/8 and 1/16 chord
the root is −1.39%, −0.88%, −0.58%, −0.38% off at 64 cells, and the lift stays the same to 0.01%.

### Second setting of the sheet

Written on 24 December 2026, before any run with it at 128 cells. The piece at the root is 1/16 chord long, and the next ones grow by the factor 1.6 up to half a chord, as at the tip. Seen before this was written: the wing with all three at 64 cells, −0.41% at the
root and −0.33% in lift. The three wings are run with it at 64 and 128 cells. **The limits stay as they are** and all of them must be met with this one setting. The runs at 128 cells with pieces of a quarter chord, planned above, are left out,
because this setting does the same with fewer solves. The first result stays in the table.

## Result

24 December 2026. Three values are the swept wing, the twisted one and the one with all three. The table comes from `prototypes/amrex-wing/sweep.py`, which also writes every row to `sweep-results.csv`.

| Check | First setting | Second setting | Limit | Met, first and second |
|---|---:|---:|---:|---|
| Lift, 128 cells | −0.13%, −0.12%, −0.16% | −0.13%, −0.12%, −0.15% | 0.5% | yes, yes |
| Load inboard of 90%, 128 cells, largest | +0.61%, −0.62%, −1.21% | −0.11%, −0.13%, −0.35% | 1% | **no**, yes |
| Change of lift from 64 to 128 cells | +0.16%, +0.01%, +0.18% | +0.16%, +0.01%, +0.18% | 0.5% | yes, yes |
| Lift from the pressure against the circulation, 128 cells | −0.11%, −0.54%, +0.10% | −0.11%, −0.54%, +0.10% | 2% | yes, yes |
| Grid turned by 2°, 64 cells (twisted, all three) | −0.06%, +0.06% | −0.06%, +0.06% | 0.2% each | yes, yes |
| Leading edge elsewhere in its cell, 64 cells (swept, all three) | 0.00%, 0.00% | 0.00%, 0.00% | 0.2% each | yes, yes |
| Two more passes, 64 cells (all three) | 0.00% | 0.00% | 0.2% | yes, yes |

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Reference: straight wing against the earlier function | 1e-06% | 0.1% | yes |
| Reference: middle of a wing of aspect ratio 200 swept by 20° | −0.61% | 1% | yes |
| Reference: two finest grids along the chord, lift | −0.16%, +0.07%, +0.32% | 0.5% | yes |
| Reference: two finest grids along the span, lift | −0.14%, −0.03%, −0.30% | 0.5% | yes |
| Reference: two finest grids along the chord, load inboard of 90%, largest | −0.21%, +0.14%, +0.30% | 0.5% | yes |
| Reference: two finest grids along the span, load inboard of 90%, largest | −0.27%, −0.04%, −0.24% | 0.5% | yes |
| Reference: grid 48 × 192 predicted, lift | −0.01%, 0.00%, −0.04% | 0.2% | yes |
| Reference: grid 48 × 192 predicted, load inboard of 90%, largest | −0.02%, 0.00%, −0.03% | 0.3% | yes |
| Volume, 128 cells | −0.022%, −0.019%, −0.022% | 0.5% | yes |
| Dipoles, error on the slanted grid over that on the straight one | 0.86 | 1.5 | yes |
| Straight wing of step 1 with the new program | −0.0012% | 0.05% | yes |
| Largest mass imbalance of a cell, without the dipole runs | 8e-09 | 1e-8 | yes |
| The slanted sheet against direct integration | 0.001% | 0.1% | yes |

By the first rule, step 3 is next. What the tables do not say:

- **One setting of the method was changed after a comparison,** the length of the sheet's pieces at the root. The limits are met with the second setting only.
- **The rule for the reference was changed three times,** twice of them after comparisons, and the panel method was corrected once. Against the first reference the first setting had met every limit: lift −0.10%, −0.09%, −0.18% and load +0.68%, −0.60%, −0.78%.
  With the rule of step 1 for three panel grids it would have missed the load there, by −2.64%.
- **The reference check on tapered wings was not made.** The extended function has no taper, so only the straight wing could be compared with the earlier one.
- **The two more passes show only that the passes had converged.** The solver had nothing left to do in them.
- **The dipole runs** leave a mass imbalance of up to 1e-7 in a cell, because their flow is much faster than that around a wing. What is left of the speed on the wall, which should be 0, is 13.5% on the straight grid and 18.0% on the slanted one.
- **The reading of the wall speed was corrected** between the runs at 64 and at 128 cells. On the wing with all three a few very small pieces of wall had a fit that was nearly undetermined, and the lift from the pressure was 3.1% off at 64 cells
  because of them. A plane is fitted there now. The circulation, the lift from it and the other two wings did not change.
- **The solver's stopping rule and its coarse grids** were changed before the runs at 64 and 128 cells, for speed. The lifts at 32 cells stayed the same to 1 part in 100,000.
- **The turned grid** turns the wing against the wake too, because the wake stays in the grid.
