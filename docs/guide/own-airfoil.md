# Your own airfoil

Telltale can solve the flow around any airfoil with a sharp trailing edge. You give it the
wall as a list of points.

![Section, surface pressure and lift under refinement](../figures/karman-trefftz.png)

## Order of the points

```mermaid
flowchart LR
    A["Trailing edge<br/>y = 0"] --> B["Upper side<br/>y > 0"] --> C["One nose point<br/>y = 0"] --> D["Lower side<br/>y < 0"]
    D -. "closed for you" .-> A
```

- Do not repeat the trailing edge at the end.
- All upper points lie above $y=0$ and all lower points below it. Strongly cambered airfoils
  whose lower side rises above the chord line are not supported yet.
- The trailing edge must be closed. Files with a blunt trailing edge need closing first.
- Each pair of neighbours becomes one flat panel. Use several hundred points, and place them
  closer together at the nose and the trailing edge. The solver does not smooth or add points.

## Write the case

This script changes the example case to a symmetric section 12% thick, thickest at a third of
the chord, with a pointed tail. Replace `thickness` with your own shape.

```python
import json
import math

def thickness(x):                      # half thickness at x from 0 (nose) to 1 (tail)
    return 0.15 * math.sqrt(x) * (1 - x)

n = 256                                # panels per side
x = [(1 + math.cos(math.pi * k / n)) / 2 for k in range(n + 1)]   # tail to nose
upper = [[s - 0.5, thickness(s)] for s in x]
upper[0][1] = upper[-1][1] = 0.0       # exact zeros at the tail and the nose
lower = [[a, -b] for a, b in upper[-2:0:-1]]

case = json.load(open("examples/airfoil.json"))
case["case_id"] = "my-airfoil"
case["geometry"] = {"kind": "airfoil_points", "center": [0, 0],
                    "points": upper + lower, "wall_tag": "wall"}
case["reference"].update(length=1.0, area=1.0)
case["domain"] = {"lower": [-1.25, -1.25], "upper": [1.25, 1.25], "farfield": "free_air"}
del case["boundary_layer"]             # inviscid first
json.dump(case, open("my-airfoil.json", "w"), indent=2)
```

```powershell
.\build\msvc\Release\aero-solve.exe --case my-airfoil.json --out build/my-airfoil
```

`center` places the origin of your points in the box. With points from 0 at the nose to 1 at
the tail, set it to `[-0.5, 0]` to keep the airfoil in the middle.

Use `"farfield": "free_air"`. With `uniform_plus_circulation` the lift in this box would be
about 7% too low ([chapter 3](../theory/03-lift.md#outer-boundary-for-free-air)).

## What to expect

There is no exact flow for a general shape, so `analytic_cp` in `surface.csv` is blank and
`diagnostics.json` has no error against one. On sections with a known flow and a 16° trailing
edge, at 5° in a box of 2.5 chords:

| | 160 × 160 | 320 × 320 |
|---|---:|---:|
| Lift circulation error, up to | 0.32% | 0.18% |
| Surface pressure coefficient, RMS error from 2 to 95% chord | 0.004 | 0.001 |
| False pressure drag coefficient, up to | 0.0008 | 0.0003 |

Pressure in the last 0.6% (160 × 160) or 0.3% (320 × 320) of the chord is not accurate. The
true flow stops at a trailing edge with a finite angle, within a distance smaller than a cell.

Move the grid before you trust a number ([how](results.md#how-much-should-i-trust-it)).

## Limits for now

- `boundary_layer` works in a one-way run. Coupled runs, `wall_normal_speed` and
  `wake.displacement` need the Joukowski airfoil.
- `domain.farfield` cannot be `analytic`, and `--check-reconstruction` is not available.
- Reading coordinate files directly is
  [planned](https://github.com/khalilsb/Telltale/issues/8).
