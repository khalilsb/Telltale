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

Two rules above did not work as written. Both were changed on 23 December 2026, after the three wings had been run at 32 cells per chord (lift 0.4% to
0.6% below the finest panel grid) and before any run on them at 64 or 128 cells.

- **The limit of the three panel grids.** The formula of step 1 takes the error to fall by the same factor each time. On the wing with all three
  the lift goes 0.17858, 0.17865, 0.17852, and the formula has no meaning. Now the error is taken as $ah+bh^2$ with $h$ the panel size, which always
  has a limit: $(8c-6b+a)/3$ for the values $a$, $b$, $c$ from coarse to fine. The distance from the finest grid is reported as the reference's uncertainty.
- **The dipole check** first compared only cut cells with their centre in the flow. On the straight wing the wall above the dipoles lies such that the worst
  cells were left out, and the ratio came out at 6. A wing turned by half a degree without any slant gave the same. It now compares all open cells of
  the finest grid: 0.63% on the straight grid and 0.55% on the slanted one, so the ratio is 0.86.
