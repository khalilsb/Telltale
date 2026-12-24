# Limits for the flow around a wing on cut cells

Written on 24 December 2026, before the program could give the velocity away from the wall. **Not reviewed by the owner.**

The program of the [wing on cut cells](../../docs/decisions/wing-cut-cells.md) solves the flow everywhere, but wrote out only the speed on the wall. It now also gives
the velocity at chosen points and follows streamlines. These checks ask whether that velocity is the solution's. They do not ask again whether the solution is right.

## Cases

The turboprop-like wing from its surface mesh, as in the [step before](cut-cell-wing-mesh-limits.md): root chord 1, semispan 4.125, 4° incidence, `first=0.0625`.
Grids of 64 and 128 cells per chord.

Points: planes across the span at 25%, 50%, 75% and 90% of the semispan, from half a chord in front of the section to one chord behind it and half a chord above and below, and planes across the
stream at 0.1 and 1 chord behind the root's trailing edge. Points inside the wing are left out. Distance from the wall is measured in the plane, to the section cut from the mesh.

## Limits

| Check | Limit |
|---|---:|
| **Flow known exactly.** Dipoles inside the wing replace the wind (`dipoles=1`). Error of the velocity over the exact velocity, both as root mean squares over the points at least 2 finest cells from the wall, 128 cells | 5% |
| The same, points at least 0.1 chords from the wall, 128 cells | 1% |
| The same two errors, 64 cells against 128 | larger at 64 |
| **Circulation.** The velocity summed around a rectangle 0.25 chords outside the section, against the circulation of the sheet there, at 25%, 50%, 75% and 90%, 128 cells | 0.5% of the root's circulation |
| **Grid.** Change of the velocity from 64 to 128 cells, root mean square over the points at least 2 of the larger cells from the wall, over the flight speed | 1% |
| **Streamlines.** Lines started half a chord in front of the wing that end inside it, 128 cells | none |
| Results with and without the new output | the same digits |

Reported without a limit: the largest single errors, and everything closer to the wall than 2 cells.

## If a limit is missed

It stays in the table as missed. A change of the interpolation after the first comparison is written down here with its reason, and the first numbers are kept.
