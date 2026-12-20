# Telltale aerodynamic solver

Telltale is a two-dimensional full-potential flow solver with a coupled
integral boundary layer, working towards a TranAir-like method on an adaptive
Cartesian grid. The numerical core is C++20. Case handling, verification and
plotting are in Python.

![Speed and pressure around the airfoil](docs/figures/airfoil-flow.png)

| Start here | |
|---|---|
| [Your first case](docs/guide/first-case.md) | Run and plot an airfoil in five minutes |
| [User guide](docs/index.md) | Settings, output files, coupled runs, troubleshooting |
| [Theory manual](docs/theory/index.md) | Every equation, with figures |
| [Verification report](docs/verification.md) | Test results and accuracy numbers |
| [Developer guide](docs/guide/developer.md) | Code map and how to contribute a change |

## What works today

| Capability | State |
|---|---|
| Compressible potential flow | Manufactured solution on a square, Mach 0 and 0.4, second order |
| Flow around a body | Incompressible cylinder, Joukowski airfoil and [airfoils from a NACA number or coordinate file](docs/guide/own-airfoil.md) on cut cells |
| Lift | Wake jump with a discrete Kutta condition, for cusped and finite-angle trailing edges. NACA 0012 lift within 0.1% of a panel method |
| Outer boundary | Free air in a small box, within 4 × 10⁻⁵ of the exact boundary |
| Boundary layer | Laminar, then turbulent from a fixed trip, on both surfaces |
| Two-way coupling | Joukowski airfoil from 0° to 5°, and [NACA 0012](docs/theory/10-validation.md#naca-0012-with-displacement-feedback) from 0° to 4°, on two grid placements. Closes about two thirds of the lift gap to Ladson's data |
| Viscous wake | Energy and shear transport along a straight or flow-aligned wake |
| [Finite wing](docs/guide/wing.md) | Vortex lattice with sweep, taper, dihedral, twist and camber: span loads, induced drag, moments. Elliptic wings: span efficiency within 0.2% of lifting-line theory. Boundary layers on each strip add [profile drag](docs/theory/12-wing-strips.md), with doubtful strips flagged, and can [take off lift](docs/theory/12-wing-strips.md#strips-that-change-the-lift). Thickness can [add lift](docs/theory/12-wing-strips.md#thickness-in-the-lift) |

Current limits:

- Flow around a body is incompressible, and coupled runs need a uniform grid.
- Finite wings are an inviscid vortex lattice, separate from the field solver. Boundary layers and thickness act strip by
  strip, and change the lift only if the case asks for it.
- Inviscid pressure drag should be zero. At 320² and 1° it is 0.0002 or less, against an
  estimated viscous drag of 0.008. See
  [leading-edge reconstruction](docs/theory/05-leading-edge.md).
- Three comparisons with experiments so far (see theory chapter 10). NACA 0012 against Ladson's
  data: drag is within 7% up to 4°, and the coupled lift slope is 4% high. NLF(1)-0416 transition against
  Somers' data, on panel-method speeds: on the 11 scored held-back points, where N reaches
  N_crit first, the upper-surface onset is a median 0.035c downstream of the measured
  bracket, outside the 0.025c tolerance frozen before the run. Too few lower-surface points
  could be scored to judge. A rectangular NACA 0012 wing against Applin's pressures: at 60 psf
  the vortex lattice's section load has a median error of 6%, nearly always too high, outside
  the 5% tolerance frozen before the run. The largest error in the scored runs is 15.5%. It is
  larger at lower speed, for reasons not yet known. With boundary layers and thickness in the lift the median is 7.4%.
- Coupled runs on the Joukowski airfoil converge from 0° to 5° with a trip at 5% chord. With the trip at 10%, the 5°
  run stops with laminar separation in transition. Predicted transition
  (`one_way_transition`) works one way only: coupled runs still need a trip, and a layer that
  separates before the trip cannot be run. Earlier attempts to couple through
  laminar separation are [archived](verification/archive/exchange/README.md).

## Build

On Windows with the Visual Studio 2022 C++ Build Tools:

```powershell
python -m pip install -e ".[test,plots,coupling]"
cmake -S . -B build/msvc -G "Visual Studio 17 2022" -A x64
cmake --build build/msvc --config Release
```

[Install](docs/guide/install.md) covers requirements, Linux, other compilers and missing
JSON headers.

## Run a case

```powershell
.\build\msvc\Release\aero-solve.exe --case examples/airfoil.json --out build/my-airfoil
```

The output directory holds the loads, diagnostics and surface distribution.
[Results](docs/guide/results.md) explains each file.

## Verify and plot

```powershell
aero verify             # run both test suites and record every accuracy check
aero verify --jobs 16   # the same, up to 16 tests at once
aero report             # write docs/verification.md from those results
aero figures            # redraw every registered figure into build/figures
aero figures --publish  # the same, then replace docs/figures
aero docs               # rewrite the case-file reference from the schema
```

Without installing, set `PYTHONPATH=python` and use `python -m aeroflow.cli` in
place of `aero`. Some figures read saved campaigns from `build/`. They are
skipped where those are missing. **Do not delete `build/`:** it holds the only
copy of those campaigns.

[verification/figures.toml](verification/figures.toml) lists the command behind each figure. To run one
suite alone, use `ctest --test-dir build/msvc -C Release` or `python -m pytest`.

To look inside the flow, open the [flow explorer](docs/figures/airfoil-explorer.html)
or the [aligned-wake version](docs/figures/aligned/airfoil-explorer.html) in a browser.

## More documents

- [Changelog](CHANGELOG.md)
- Study records: [airfoil](verification/joukowski/README.md),
  [cylinder](verification/cylinder/README.md),
  [boundary layer](verification/attached/README.md)
- [Implementation plan](docs/implementation_plan.md)
- [Numerical conventions](docs/conventions.md)
- [Full numerical design](Adaptive_Cartesian_Full_Potential_Solver.md)
- [Validation roadmap](Aero_Solver_Roadmap_and_Validation_Plan.md)
