# Your own airfoil

One command turns a NACA number or a coordinate file into a case.

```powershell
aero airfoil naca2412 --alpha 4 --out naca2412.json
.\build\msvc\Release\aero-solve.exe --case naca2412.json --out build/naca2412
```

![Shape and pressure of NACA 0012, 2412 and 4412 at 4°](../figures/guide/naca-sections.png)

The command prints what it found:

```text
nose radius          0.01578 c
trailing-edge angle  16.50 degrees
grid cell            0.00781 c, 2.0 cells per nose radius
Case in naca2412.json
```

Check the last number. Below about two cells per nose radius the peak suction depends on where
the grid lies. For NACA 0012 at 4° it moves by 0.027 between grid positions at one cell per
radius, and by 0.004 at two. Use more `--cells` or a smaller `--box`.

## From a coordinate file

```powershell
aero airfoil my-section.dat --alpha 2 --out my-section.json
```

```mermaid
flowchart LR
    A["Coordinate file"] --> B["One loop:<br/>tail, upper, nose, lower"]
    B --> C{"Trailing edge<br/>closed?"}
    C -- no --> D["--close<br/>removes the gap"]
    C -- yes --> E["Cubic spline"]
    D --> E
    E --> F["1024 panels, closest<br/>at nose and tail"]
    F --> G["Case file,<br/>free air, chord 1"]
```

Both common layouts work, with or without a title line:

| Layout | Order of the points |
|---|---|
| One loop | From the tail around the nose and back to the tail, in either direction |
| Two blocks | Each side from the nose to the tail, with or without the number of points first |

The section is moved and scaled to chord 1. It is not rotated, so an incidence of 0° means what
it means in the file.

| Option | Default | Meaning |
|---|---|---|
| `--alpha` | 0 | Incidence in degrees |
| `--cells` | 320 | Grid cells per side |
| `--box` | 2.5 | Box width in chords |
| `--panels` | 1024 | Wall panels |
| `--close` | off | Close an open trailing edge |

### Open trailing edges

Many published files end with a small gap, and the solver needs a sharp edge. The command stops
and reports the size of the gap. With `--close` it removes a thickness that grows evenly from zero
at the nose to the whole gap at the tail. Each side moves by at most half the distance between
the two ends.

Many cambered files lay the thickness across the mean line, so the upper end lies slightly
downstream of the lower one. Each side is then also stretched or shortened along x, by the same
rule, so that both end at the midpoint of the two ends. Moving the points in y only would leave a
hook at the tail:

![The tail of a NACA 4415 file, closed in y only and as imported](../figures/guide/closed-tail.png)

NACA 2412, 4415, 6412, 9412 and 6406 files closed this way carry the lift of the built-in
sections within 0.3%. That difference comes from where the two closings take the thickness out.

The built-in NACA sections are closed. They use −0.1036 as the last thickness coefficient instead
of the original −0.1015. At 12% thickness that moves the wall by at most 0.13% of chord, at the
tail.

## How good does the file need to be?

![Nose, pressure and errors for sampled files](../figures/coordinate-import.png)

Two sections with a known exact flow were written out as files, imported and solved at 5° on a
320 × 320 grid. Errors are the larger of the two sections:

| File | Wall position | Circulation | Pressure coefficient, 2 to 95% chord |
|---|---:|---:|---:|
| 1024 points, no rounding | – | 0.18% | 0.001 |
| 121 points, 6 decimals | 0.000001 c | 0.17% | 0.001 |
| 61 points, 4 decimals | 0.00006 c | 0.59% | 0.004 |

About 120 points with six decimals is as good as the exact shape. With four decimals the pressure
shows small waves, because rounding changes the curvature. The command does not smooth the points.

## What to expect

There is no exact flow for a general shape, so `analytic_cp` in `surface.csv` is blank. Pressure in
the last 0.3% of the chord is not accurate on a 320 × 320 grid: the true flow stops at a trailing
edge with a finite angle, within a distance smaller than a cell.

The moment is taken about the quarter chord and is positive nose down.

Move the grid before you trust a number ([how](results.md#how-much-should-i-trust-it)). For NACA
0012 that changes lift and peak pressure more than the choice of panels does.

## NACA 0012 against the panel method

The [panel method](../theory/09-verification.md#an-independent-panel-method) gives an independent
answer for any section. It was first checked on exact flows. Here both methods get the same
imported NACA 0012:

![NACA 0012 pressure, its difference and its convergence](../figures/naca0012-panel.png)

| 320 × 320, three grid positions | 4° | 8° |
|---|---:|---:|
| Lift coefficient, panel method | 0.4826 | 0.9629 |
| Lift, largest difference | 0.09% | 0.08% |
| Pressure coefficient, RMS difference, 2 to 95% chord | 0.0013 | 0.0024 |
| Lowest pressure coefficient, panel method | −1.538 | −4.266 |
| Lowest pressure coefficient, largest difference | 0.4% | 2.6% |

The suction peak is the hardest part. At 8° it lies within one nose radius of the leading edge,
which is two cells on this grid. The difference there falls at about first order: 4.5% at 160²,
0.8% at 640². Use a finer grid or a smaller box when the peak matters.

## Add boundary layers

Add this to the case file for a one-way run:

```json
"boundary_layer": {"method": "one_way_fixed_trip", "trip_s_over_c": 0.05, "station_stride": 1}
```

The Reynolds number is `density × speed × chord / dynamic_viscosity`, 4 million as written. With
this trip on the default 320 × 320 grid:

| Section | 0° | 1° | 4° |
|---|---|---|---|
| NACA 0012 | runs | runs | runs |
| NACA 2412 | runs | runs | separates |
| NACA 4412 | runs | separates | separates |

"Separates" means the turbulent layer leaves the attached model near the trailing edge, and the run
ends with `Head entrainment shape outside attached model`. Lift and pressure from that run are still
valid for the outer flow. The same cases on a 160 × 160 grid get further, so treat the limit as
approximate.

## Couple the layer and the outer flow

A one-way run has the inviscid lift. A coupled run includes what the boundary layer takes off it, about
8% for NACA 0012 at 4° and 4 million. Write the case with longer panels at the tail, then start the driver:

```powershell
aero airfoil naca0012 --alpha 4 --panels 512 --tail-panel 0.004 --out naca0012.json
python verification/joukowski/attached_feedback.py `
    build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/naca0012-coupled `
    --case naca0012.json --trip-x 0.05 --grid 320 --widths 0 --transition-length 0.01 `
    --surface-transport --wake-transport --wake-intervals 40 `
    --wall-fit focal_edges --start-fit focal_nose --anderson-depth 8 --steps 45 --require-convergence
```

[Coupled runs](coupled-runs.md#an-airfoil-with-a-sharp-trailing-edge) explains the options.

## Write the points yourself

The geometry `airfoil_points` takes the wall directly. The command writes it for you, but a script
can too.

- Start at the trailing edge, go over the upper side to the nose and back along the lower side.
- Do not repeat the trailing edge at the end.
- The trailing edge lies on $y=0$. So does one nose point, with upper points above the line and
  lower points below it.
- If the sides cross that line, as on a section with aft camber, give the index of the nose point
  instead as `nose_index`, add `"frame": "trailing_edge_bisector"`, and run the points
  counterclockwise. The solver then turns the section about its trailing edge for the solve and
  returns the surface and the loads in your frame
  ([chapter 3](../theory/03-lift.md#sides-that-cross-the-chord-line)). The wake leaves the edge along
  the bisector of the two walls, and the wake, wall-flux and `--field` files stay in the turned
  frame, whose angle and pivot `diagnostics.json` and `mesh.json` give.
- Each pair of neighbours becomes one flat panel. Use several hundred, closer together at the nose
  and the tail.
- `center` places the origin of your points in the box.
- Use `"farfield": "free_air"`. With `uniform_plus_circulation` the lift in a box of 2.5 chords is
  about 7% too low ([chapter 3](../theory/03-lift.md#outer-boundary-for-free-air)).

## Limits for now

- When the sides cross the line from nose to tail, as on NACA 6412 or NLF(1)-0416, `aero airfoil`
  takes the nose to be the point farthest from the trailing edge and writes the case in the
  trailing-edge frame. Such a case takes a one-way or a [coupled](coupled-runs.md) boundary layer,
  or a refined region, which turns with the section
  ([chapter 3](../theory/03-lift.md#a-sheet-along-the-middle-of-the-section)). A coupled layer
  still needs a uniform grid.
- Only four-digit NACA sections are built in. Use a file for others.
- NACA 0012 is the only section here compared with lift measurements ([chapter 10](../theory/10-validation.md)).
