# Limits for a wing on cut cells read from a surface mesh

Step 3 of [issue #40](https://github.com/khalilsb/Telltale/issues/40), after the [swept and twisted wings](cut-cell-wing-sweep-limits.md), and the
first part of [issue #82](https://github.com/khalilsb/Telltale/issues/82). Written on 24 December 2026, before any code that reads a mesh. **Not reviewed by the owner.**

**Seen before these limits were written:** all of steps 1 and 2. Nothing with a mesh, and nothing about the turboprop-like wing below: neither the trial nor
the reference had been run on it.

## The wings

The chord of the root is 1, the sections are symmetric four-digit ones, and straight lines join the root section to the tip section. The incidence is 4° at the root.

| Wing | Aspect ratio | Taper | Thickness, root and tip | Sweep of the quarter chord | Tip against root | Dihedral |
|---|---:|---:|---:|---:|---:|---:|
| Straight | 6 | 1 | 12%, 12% | 0° | 0° | 0° |
| All three, from step 2 | 6 | 1 | 12%, 12% | 20° | −4° | 5° |
| Turboprop-like | 11 | 0.5 | 18%, 13% | 3° | −3° | 3° |

The program has no formulas for the last one, so only a mesh can bring it in. It has no camber and no kink, which a real one has.

## The method under test

The wing comes in as a file of triangles and nothing else. From them come the trailing edge (the sharp edge), the sections, the chord, the angle of the
corner, and the inside and outside of the wing. The grid, the sheet, the Kutta condition and the solver are those of step 2, with the second setting of the sheet
(`first=0.0625`). No setting is tuned.

**The meshes** are made by Telltale, written to a file and read back. The regular one has 96 cosine-spaced panels along each side of the chord, cut into triangles. The irregular
one has the same number of points or fewer on the same surface, placed at random, apart from the points on the sharp edges.

## Limits

| Check | Limit |
|---|---|
| **The same wing by formula and by mesh, same grid.** Straight at 64 cells per chord, all three at 64 and 128: change of lift | 0.1% each |
| The same: change of the load anywhere inboard of 90%, over its peak | 0.1% each |
| The same: change of the lift from the pressure | 0.5% each |
| All three, irregular mesh against formula, 64 cells: change of lift, and of the load inboard of 90% over its peak | 0.2% each |
| **Turboprop-like wing against the 3D panel method**, 128 cells: lift from the circulation | 0.5% |
| The same: section load inboard of 90% of the semispan, largest difference over the peak | 1% |
| The same: change of lift from 64 to 128 cells | 0.5% |
| The same: lift from the pressure against the lift from the circulation | 2% |
| Volume on the finest grid against that of the mesh, each wing | 0.5% |
| Largest mass imbalance of a cell outside the finer grids | $10^{-8}$ |
| Sections cut from the regular mesh against the formula: largest distance, over the chord | 0.05% |
| Each fault of issue #82 (hole, overlap, flipped normal, tiny panel, stretched panel, missing trailing edge) made in a good mesh | found, and named |
| The good meshes above | no fault reported |

**The reference** is `aeroflow.thick_panel.lofted_wing`, extended to taper and to a thickness that changes along the span, on the nine grids and with the rule of step 2: 24, 48 and 96 panels
by 24, 48 and 96 strips, the limit both ways, and the grid 48 × 192 as a check.

| Check of the reference | Limit |
|---|---|
| A tapered wing without twist or dihedral, thickness varying, against `tapered_wing`: lift from three grids each | 0.2% |
| Grid 48 × 192 predicted against found: lift, load inboard of 90% over the peak | 0.2%, 0.3% |

A limit counts as met or missed only if it stays so when the reference moves by its uncertainty, as in step 2.

Reported without a limit: coarser meshes (24 and 48 panels), the load outboard of 90%, the drag from the pressure, time and memory.

## What the result decides

- All limits met: the wing trial of #40 is complete for wings with a straight trailing edge. What to do next (production code, a bent edge, camber) is the owner's choice.
- Formula and mesh differ by more than their limits: the reading of the mesh is wrong or too coarse. Find the cause before anything else.
- Only the turboprop-like wing misses: the mesh works and the method does not carry over to taper or thickness. Say so and find which.

Settings are not tuned after the comparison. If one has to change, the first result stays here.

## Result

24 December 2026, all runs made again after the review. [The first run](#the-first-run) had the same verdicts. The table comes from `prototypes/amrex-wing/surface.py`, which also writes every row to `mesh-results.csv`.

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Mesh against formula: lift (straight 64, all three 64 and 128) | −0.003%, −0.006%, −0.004% | 0.1% each | yes |
| The same: load inboard of 90%, largest | −0.003%, −0.006%, −0.005% | 0.1% each | yes |
| The same: lift from the pressure | −0.02%, 0.00%, −0.01% | 0.5% each | yes |
| Irregular mesh against formula: lift, load inboard of 90% | −0.007%, −0.007% | 0.2% each | yes |
| Turboprop-like wing against the reference, 128 cells: lift | +0.01% | 0.5% | yes |
| The same: load inboard of 90%, largest | −0.17% | 1% | yes |
| The same: change of lift from 64 to 128 cells | +0.09% | 0.5% | yes |
| The same: lift from the pressure against the circulation | −0.57% | 2% | yes |
| Volume on the finest grid against the mesh, largest of all wings | −0.10% | 0.5% | yes |
| Largest mass imbalance of a cell | 1.3e-8 | 1e-8 | **no** |
| Sections cut from the regular meshes against the formula, largest distance | 0.007% | 0.05% | yes |
| Each fault made in a good mesh | all found | found, and named | yes |
| The good meshes | no fault | no fault | yes |
| Reference: tapered (0.5), and with a thinner tip (18% to 13%), against `tapered_wing` | under 1e-8% | 0.2% | yes |
| Reference: grid 48 × 192 predicted, lift and load | −0.006%, −0.005% | 0.2%, 0.3% | yes |

What the table does not say:

- **The missed limit** belongs to the all-three wing from 48 panels at 64 cells, a case that is only reported. The cause is where the solver stops and not the mesh: with a tolerance ten times smaller the same case has $1.1\times10^{-9}$, and its lift changes by 1 part in a million. The stored runs have the tolerance they were first made with.
- **The check of the reference was split.** `tapered_wing` lets thickness over chord vary linearly, and `lofted_wing` joins the sections by straight lines, so with taper and varying thickness together they are two different wings. Each was compared alone. This was decided before the first comparison.
- **The lift is compared over the nominal area.** The program divides by the area of the mesh's plan, which is 0.04% smaller on the wing with all three. This was found at 32 cells per chord, before the scored runs.
- **Seen before the scored runs:** the straight wing and the wing with all three at 32 cells per chord, from formulas and from meshes. They were within 0.006%. The turboprop-like wing had not been run at all.
- **The irregular mesh was made again** before its scored run: the first had more points than the regular one, and the second a sliver at the trailing edge, which the check found.
- **The finest grids are not quite the same.** With a mesh the box around the wing is tighter, 0.99 against 1.06 million cells in all at 64 cells per chord. The cells themselves lie at the same places.

### The first run

It was made before the review, at commit fde634d with the same settings. The review found seven mistakes in the reading of meshes. None of them touched these six meshes, but two corrections change what the program is given: the fit of the corner
angle (slopes by up to 0.0005), and a slack of $10^{-4}$ chords in where the sheet starts (up to 0.003 chords). So all twelve cases were run again. No verdict changed.

| Check | First run | Stored run |
|---|---:|---:|
| Mesh against formula: lift (straight 64, all three 64 and 128) | −0.003%, −0.002%, −0.001% | −0.003%, −0.006%, −0.004% |
| The same: load inboard of 90%, largest | −0.003%, −0.003%, −0.004% | −0.003%, −0.006%, −0.005% |
| Irregular mesh against formula: lift, load inboard of 90% | 0.000%, −0.005% | −0.007%, −0.007% |
| Turboprop-like wing, 32, 64 and 128 cells: lift | −0.42%, −0.10%, −0.01% | −0.39%, −0.08%, +0.01% |
| The same: load inboard of 90%, largest | −0.51%, −0.26%, −0.18% | −0.50%, −0.25%, −0.17% |
| Largest mass imbalance of a cell | 1.3e-8 | 1.3e-8 |
