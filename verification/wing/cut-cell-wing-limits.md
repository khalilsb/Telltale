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
