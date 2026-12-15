# Your first case

This page runs a 12% thick airfoil at 1° incidence and a Reynolds number of 4 million,
then reads and plots the result. It takes about five minutes.

```mermaid
flowchart LR
    A["examples/airfoil.json"] --> B["aero-solve"]
    B --> C["result.json<br/>loads and status"]
    B --> D["surface.csv<br/>pressure"]
    B --> E["boundary_layer.csv<br/>friction and thickness"]
    D --> F["plot_airfoil.py"]
    E --> F
```

## 1. Look at the case

Open [examples/airfoil.json](../../examples/airfoil.json). These are the parts you will
change most often:

```text
"freestream": { "speed": 1, "density": 1, "angle_of_attack_deg": 1,
                "dynamic_viscosity": 1.0083333333333333e-06, ... },
"grid":       { "cells": [320, 320], "translation_fraction": [0, 0] },
"solver":     { "wall_velocity_fit": "focal_nose", ... },
"boundary_layer": { "method": "one_way_fixed_trip", "trip_s_over_c": 0.1, ... }
```

The Reynolds number follows from the numbers in the file:

$$
Re=\frac{\rho\,U_\infty\,c}{\mu}=\frac{1\times1\times4.0333}{1.00833\times10^{-6}}=4.0\times10^6 .
$$

## 2. Run it

```powershell
.\build\msvc\Release\aero-solve.exe --case examples/airfoil.json --out build/first-airfoil
```

After two or three seconds it prints one line:

```text
"converged" CL 0.119707 Gamma 0.241115 Cp RMS 0.00153558
```

The output folder must not exist yet. Choose a new name for every run, so that a result
is never overwritten.

## 3. Read the loads

`build/first-airfoil/result.json` holds the coefficients:

| Field | Value | Meaning |
|---|---:|---|
| `lift` | 0.1197 | Lift coefficient |
| `drag_pressure` | 0.0001 | Inviscid pressure drag. The exact value is zero, so this is numerical error. |
| `drag_wake_momentum` | 0.0080 | Profile drag, estimated from the boundary layers |

**Use `drag_wake_momentum` as the drag.** It already includes friction and pressure drag.
[Results and output files](results.md) covers every other file.

## 4. Plot it

```powershell
python examples/plot_airfoil.py build/first-airfoil
```

This writes `airfoil.png` into the output folder:

![Surface pressure, skin friction and shape factor of the first case](../figures/guide/first-airfoil.png)

- **Surface pressure** matches the exact solution, shown dotted. The vertical axis is
  inverted, so suction points up.
- **Skin friction** falls along the laminar layer and jumps up at the trip, 10% of chord
  from stagnation.
- **Shape factor** drops from about 2.6 to 1.45 as the layer becomes turbulent. It rises
  slowly towards the trailing edge, where pressure increases. A turbulent layer is close
  to separation when it passes about 2.5.

## 5. Change something

Copy the case, edit one value and run it into a new folder.

| Change | Try | What to expect |
|---|---|---|
| Incidence | `angle_of_attack_deg: 2` | Lift doubles |
| Trip position | `trip_s_over_c: 0.05` | 5% more drag, because more of the surface is turbulent |
| Grid placement | `translation_fraction: [0.37, -0.23]` | Lift changes by 0.2%, which shows the grid error |
| Grid | `cells: [160, 160]` | Four times faster, with 2.4 times the pressure error |

## What this case leaves out

This is a **one-way** run: the boundary layer sees the outer flow, but the outer flow does
not see the boundary layer. Continue with [coupled runs](coupled-runs.md) to connect both
directions. The theory is in [chapter 8](../theory/08-coupling.md).
