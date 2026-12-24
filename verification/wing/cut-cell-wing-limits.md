# Limits for the trial of a wing on cut cells

Step 1 of [issue #40](https://github.com/khalilsb/Telltale/issues/40): a straight, untwisted NACA 0012 wing of aspect ratio 6 with
square tips, closed trailing edge and no layers, solved on nested grids of cut cells
([program](../../prototypes/amrex-wing/README.md)). Written on 23 December 2026, before any finite wing was run.
**Not reviewed by the owner.**

**Seen before these limits were written:** the sheet's velocity against direct integration, and one run of the section at 32 cells per chord:
lift 0.4818 from the circulation and 0.4774 from the pressure at 4°. It had not been compared with the exact value.

## The reference

The 3D panel method `aeroflow.thick_panel` with the grids 30 × 15, 60 × 30 and 120 × 60 and the limit of the three, as in
[thickness-limits.md](thickness-limits.md). Its two finest grids differ by 0.19% in lift and 0.20% in section load. The trial's
wake lies in the plane of the wing, so the reference is run again with its wake there too. The difference between its two wakes is reported.
Both methods are compared by circulation: far-field lift, and $2\Gamma/(U_\infty c)$ along the span.

The section is compared with the 2D panel method of `verification/wing/thickness.py`.

## Limits

Grids: 32, 64 and 128 cells per chord at the wing. Incidence 4°. "Finest" is 128.

| Check | Limit |
|---|---|
| Section, a wing across the whole box: circulation against the 2D panel method, 64 and 128 cells per chord | 0.5%, 0.3% |
| Finite wing, finest grid: lift from the circulation against the reference | 0.5% |
| Finite wing, finest grid: section load inboard of 90% of the semispan, largest difference | 1% |
| Finite wing: change of lift from 64 to 128 cells per chord | 0.5% |
| Finite wing, finest grid: lift from the pressure on the wall against the lift from the circulation | 2% |
| Finite wing at 0°: lift coefficient | $10^{-6}$ |
| Largest mass imbalance of a cell outside the finer grids | $10^{-10}$ |
| Volume of the wing on the finest grid against the exact one | 0.5% |
| Change of lift at 64 cells per chord with each of these: box half as large, 1.5 times the pieces of the sheet along the chord, 1.5 times along the span, leading edge at another place in its cell | 0.2% each |

The lattice of `aero-wing` with thickness is 1.1% low in lift and up to 3.8% off in section load on this wing, against limits of 1%
and 2%. The limits here are half of those, because this method should be better than the lattice to be worth its cost.

Reported without a limit: the load outboard of 90%, the drag from the pressure beside the induced drag, what is left of the flow
around the trailing edge after the Kutta condition, time and memory.

## What the result decides

- All limits met: go on to step 2, twist and sweep.
- Lift or load missed, but the error at least halves from 64 to 128 cells per chord: the method works and needs finer cells. Go on to step 2,
  and say what grid the limits would need.
- Lift or load missed and the error does not fall: find the cause before step 2. If it lies in the edge or the sheet
  and cannot be removed, cut cells are not the way for the wing, and the 3D panel method on the surface mesh (#83) is the fallback.

Step 1 cannot make cut cells the main route by itself. The largest known risk, an edge that leaves its grid plane, is step 2.
Settings are not tuned after the comparison. If one has to change, the first result stays here.

## First run

23 December 2026, with 12 pieces of the sheet along the half span at the sines of even angles.

| Check | 32 cells | 64 | 128 | Limit | Met |
|---|---:|---:|---:|---:|---|
| Lift against the reference | −0.64% | −0.56% | −0.89% | 0.5% | **no** |
| Load inboard of 90%, largest | −1.3% | −1.1% | −2.2% | 1% | **no** |
| Flow around the edge left after the Kutta condition | 0.2% | 4.3% | 9.3% | | |

The error did not fall, so by the third rule its cause was looked for. It is the sheet near the tip. With 18 pieces at 64 cells the lift
is 0.27% low and what is left at the edge is 0.3%. The box, the pieces along the chord and the place of the leading edge change the lift by 0.05%
at most.

## After a change of the sheet

The pieces are now graded: the last one at the tip is one finest cell long, each further in is 1.6 times longer, and the longest is half a chord. These
three numbers were chosen once, from the shape of the load at a tip, and not changed after the runs. This is no longer a blind test.

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Section, 64 and 128 cells: circulation | −0.10%, −0.06% | 0.5%, 0.3% | yes |
| Wing, 128 cells: lift | −0.12% | 0.5% | yes |
| Wing, 128 cells: load inboard of 90%, largest | −0.20% | 1% | yes |
| Change of lift from 64 to 128 cells | 0.17% | 0.5% | yes |
| Lift from the pressure against the circulation | −0.52% | 2% | yes |
| Lift coefficient at 0° | 0 | $10^{-6}$ | yes, by symmetry |
| Largest mass imbalance of a cell | $5\times10^{-11}$ | $10^{-10}$ | yes |
| Volume of the wing | −0.02% | 0.5% | yes |
| Box, pieces along the chord, pieces along the span, place of the leading edge | −0.04%, 0.00%, +0.04%, +0.04% | 0.2% each | yes |

"1.5 times the pieces along the span" is a growth of 1.35 and a longest piece of a third of a chord, with the last piece unchanged. With the last
piece half as long, a check added afterwards, the lift at 64 cells rises by 0.29%. That is more than 0.2%, and the choice of the last piece
is the largest numerical uncertainty left. So it was varied at 128 cells too: with a last piece of two cells, one cell and half a cell the lift is
0.23%, 0.12% and 0.01% low, and all three meet the limits. This is not convergence: see below.

The table comes from `prototypes/amrex-wing/measure.py`. By the first rule, step 2 is next.

## After the review

One reviewer, on the same day. All the cases above were run again with the corrected program, and the lifts are the same to every digit stored.
The mass imbalance above now also covers the cases added below.

- **A fault in the fit at the edge.** It weighs 8 faces behind the edge, and at some places of the leading edge in its cell the finest grid held only 6. The
  missing ones counted as no speed. At `offset` 0.2 and 64 cells the lift was then 0.97% low, and at 0.4 and 32 cells 1.97% low. Those two values come from the program before the correction. No case above was touched. The finest grid now
  always holds the faces, and the program stops if it does not. The two cases are now 0.28% and 0.62% low.
- **The last piece has a window, not a limit.** At 64 cells, with a last piece of 4, 2, 1, 0.5, 0.35, 0.25 and 0.125 cells, the lift is −1.9%, −0.53%, −0.30%, −0.01%, +0.60%, −0.05% and −0.44% off,
  and the load at 98% is −48%, −9.6%, −6.8%, +2.9%, +18%, +19% and +61% off. Below half a cell the program now refuses to run unless told to.
- **The reference** is 0.12% above its own finest grid in lift, and up to 0.18% in the load inboard of 90%. Agreement closer than that says little.
- **The section at 128 cells was first run with a box half as large:** 0.21% low, within the limit of 0.3%. The run in the table has the box of all the
  other cases.
- **The drag from the pressure** is wrong by 0.0014 at 0° at 128 cells, and by 0.024 at 32. It has no limit here and cannot be used yet.
