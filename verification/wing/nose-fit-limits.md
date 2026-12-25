# Limits for a better fit of the wall speed at the nose

Written on 24 December 2026, before the program had the new fit. **Not reviewed by the owner.**

[The cause](nose-pressure-limits.md) of the wrong pressure at the nose of the [wing on cut cells](../../docs/decisions/wing-cut-cells.md#why-the-pressure-at-the-nose-is-wrong) is the way in which the speed is read out of the solution. The program gets another fit there:

- square-root coordinates around the focus of the nose, instead of $x$ and $z$;
- the speed and the condition at the wall are taken where the real wall is, along the normal of the flat piece, and not in the middle of that piece;
- used fully over the first 30% of the chord, and mixed smoothly with the old fit up to 50%. Cells, weights and the old fit stay as they are.

## What was used to choose it

Only the sections NACA 0012 and 0018 without circulation, at 32, 64 and 128 cells per chord, outside the program. The 30% and 50% were chosen there: the new fit was as good as the old one or better up to about half of the chord. No wing has been solved with it. For the turboprop-like wing the square-root
coordinates alone were tried on stored output, as the cause was looked for: change from 64 to 128 cells 0.055 instead of 0.23, drag from the pressure 0.0002 at 64 cells and 0.0026 at 128.

## Checks

Potential flow gives the drag without any other program. A section has none, a straight wing at 0° has none, and a lifting wing has the induced drag of its circulation. The induced drag comes from the sine series of the circulation along the span, as in `measure.py`, without regard to dihedral.

Cases: the section NACA 0012 at 4°, the straight wing at 4° and 0°, the wing with sweep, twist and dihedral at 4°, and the turboprop-like wing at 4°, each with the settings of the [three](cut-cell-wing-limits.md) [steps](cut-cell-wing-sweep-limits.md) [before](cut-cell-wing-mesh-limits.md), at 64 and 128 cells. The last two come from surface meshes.

| Check at 128 cells per chord | Before | Limit |
|---|---:|---:|
| Section: drag coefficient from the pressure, exactly 0 | not stored | 0.0005 |
| Straight wing at 0°: drag coefficient from the pressure, exactly 0 | −0.0014 | 0.0005 |
| Straight wing at 4°: drag from the pressure over the induced drag − 1 | −7% | 10% |
| Sweep, twist and dihedral: the same | far off | 10% |
| Turboprop-like wing: the same | about 0% | 10% |
| Lift from the pressure over that from the circulation − 1, each case | up to 0.6% | 1% |
| Drag at 64 cells against its exact or induced value, each case: error over that of the old fit | | 0.33 |
| Section at 4°: speed on the first 10% of the chord against the 2D panel method, error over that of the old fit, 64 and 128 cells | | 0.33 |
| Turboprop-like wing: change of the pressure coefficient from 64 to 128 cells, first 10% of the chord, inboard of 90% of the semispan, over that of the old fit | | 0.33 |
| Lift and load from the circulation, new fit against old | | same digits |
| The program with the old fit chosen, against the program before | | same digits |
| Pieces of wall without a fit, all cases | 0 | 0 |

If a limit is missed, it stays in the table as missed. A change after the first run is written down here with its reason, and the first numbers are kept.

## A mistake in the program, found at the first score

The first run met all limits but two. First numbers, kept here:

| Check | First result | Limit |
|---|---:|---:|
| Sweep, twist and dihedral, 128 cells: drag from the pressure over the induced drag − 1 | **23%** (0.00226 against 0.00184) | 10% |
| Turboprop-like wing: change of the pressure coefficient from 64 to 128 cells, new fit over old | **0.363** (0.084 against 0.231) | 0.33 |

The second had one piece of wall as its reason, right at the nose at 84.5% of the semispan with 64 cells, where the air almost stands still. The program gave it a speed of 2.23, the largest change between the grids was 4.1, and without this piece the root mean square was 0.052.
There the cells do not determine a quadratic, and the fit is a plane instead. As it was tried outside the program, that is a plane in the square-root coordinates. The program took the old fit there, on 14 pieces at the nose with 64 cells.

The change: the program now takes the plane in the square-root coordinates, as in the test before. Limits, cases and everything else stay. For the first check no reason is known, and nothing was changed for it.

## Result

All cases with the new fit were run again after the change, and so were the section and the straight wing at 64 cells with the old one, to compare them with the program before. All numbers are in [the results table](../../prototypes/amrex-wing/fit-results.csv), made by `prototypes/amrex-wing/fit.py`.

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Section, 128 cells: drag coefficient | −0.00025 | 0.0005 | yes |
| Straight wing at 0°, 128 cells: drag coefficient | 0.00005 | 0.0005 | yes |
| 128 cells: drag over the induced drag − 1: straight wing at 4° | −4.6% | 10% | yes |
| Sweep, twist and dihedral | **+22.9%** | 10% | **no** |
| Turboprop-like wing | +8.1% | 10% | yes |
| 128 cells: lift from the pressure over that from the circulation − 1, each case | −0.75% to −0.03% | 1% | yes |
| 64 cells: error of the drag, new fit over old: section, straight 0° and 4°, all three, turboprop-like | 0.27, 0.18, 0.22, 0.02, 0.003 | 0.33 | yes |
| Section at 4°: error of the speed, new fit over old, 64 and 128 cells | 0.17, 0.23 | 0.33 | yes |
| Turboprop-like wing: change from 64 to 128 cells, new fit over old | 0.233 | 0.33 | yes |
| Lift and load from the circulation, digits changed | 0 | 0 | yes |
| Old fit against the program before: section and straight wing at 64 cells, and by hand the section, the straight wing, all three and the turboprop-like wing at 32 cells | same digits | same digits | yes |
| Pieces of wall without a fit | 0 | 0 | yes |

The change between the grids leaves out the three rows of cells at the root, whose fits use mirrored cells. This had not been written down above. A review found the same ratio with them.

The drag of the wing with sweep, twist and dihedral is 0.0004 too high. That hardly changes from 64 to 128 cells (0.0003 and 0.0004), and its cause was not found. A [later search](drag-cause-limits.md) places it at the nose, but does not explain it.

## Cambered wings, written before the change and before any run with these limits

A review found a second mistake. The square root jumps across a line that starts at the focus. The program let it run along the axis of the nose. On a cambered section that line leaves the wing again, for NACA 43013 at 23% of the chord and for NACA 23012 at 34%, and behind that place neighbouring cells of one fit lie on
both sides of the jump. The review saw changes of the pressure coefficient of up to 0.06 there, at 32 cells per chord. Every case above has symmetric sections, where the line stays inside the wing, so none of them could show it.

The change: the direction of the line has no other effect on the coordinates. It now runs from the focus to the other side of the wing, down for a piece of wall on the upper side and up for one on the lower side, where no cell of the fit lies. The program no longer needs the axis of the nose, and the prepared wing no longer has it.

The check: behind the nose the old fit is good, so the two fits have to agree there. On the symmetric wings above, from 15% to 50% of the chord and inboard of 98% of the semispan, they differ by at most 0.010 in the pressure coefficient at 64 cells.

| Check at 64 cells per chord, 4° | Limit |
|---|---:|
| Straight wings of aspect ratio 6 from meshes, with NACA 3412, 23012 and 43013 sections: largest difference of the pressure coefficient between the new and the old fit, 15% to 50% of the chord, inboard of 98% of the semispan | 0.02 |
| The same with the program before the change, on NACA 43013: it has to show the mistake | above 0.02 |
| All checks above, run again | as above |

*Corrected after the limits were committed:* the 0.010 above was read only inboard of 92% of the semispan. Out to 98% it is 0.0115, on the turboprop-like wing. The limit stays. The check leaves out the first three rows of cells at the root, like the change between the grids.

What was known: the review ran NACA 43013, 23012, 3412 and 2412 at 32 cells, also with the line along the chord, where the fits agreed to about 0.015. No cambered wing was run at 64 cells.

| Check | Result | Limit | Met |
|---|---:|---:|---|
| New fit against the old, NACA 3412, 23012, 43013 | 0.004, 0.005, 0.009 | 0.02 | yes |
| The program before the change, NACA 43013 | 0.036 | above 0.02 | yes |
| All checks above, run again | the drag of the wing with sweep, twist and dihedral stays the only one missed, and no number of the table above changes | | |
