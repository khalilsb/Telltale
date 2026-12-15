# Telltale aerodynamic solver

Telltale is a two-dimensional full-potential flow solver with a coupled
integral boundary layer, working towards a TranAir-like method on an adaptive
Cartesian grid. The numerical core is C++20. Case handling, verification and
plotting are in Python.

**[Verification report](docs/verification.md)**: test results, accuracy numbers,
observed order and every current figure.

## What works today

| Capability | State |
|---|---|
| Compressible potential flow | Manufactured solution on a square, Mach 0 and 0.4, second order |
| Flow around a body | Incompressible cylinder and symmetric Joukowski airfoil on cut cells |
| Lift | Wake jump with a discrete Kutta condition |
| Boundary layer | Laminar, then turbulent from a fixed trip, on both surfaces |
| Two-way coupling | Converged at 1° incidence, Re 4 million, on two grid placements |
| Viscous wake | Energy and shear transport along a straight or flow-aligned wake |

Current limits:

- Flow around a body is incompressible, on a uniform grid, for analytic shapes only.
- Inviscid pressure drag should be zero. At 320² and 1° the default wall fit gives
  about 0.005, against an estimated viscous drag of 0.008. Most of
  it comes from the first 5% of chord. See the
  [pressure study](verification/joukowski/README.md#leading-edge-pressure-recovery).
- Coupling through laminar separation at 5° did not converge. Those runs are
  [archived](verification/archive/exchange/README.md).

## Build

You need CMake, a C++20 compiler, the nlohmann/json headers and Python 3.11 or
newer. On Windows with the Visual Studio 2022 C++ Build Tools:

```powershell
python -m pip install -e ".[test,plots]"
cmake -S . -B build/msvc -G "Visual Studio 17 2022" -A x64
cmake --build build/msvc --config Release
```

If CMake cannot find the JSON headers, add
`-DNLOHMANN_INCLUDE_DIR=<directory containing nlohmann/>`. Anaconda keeps them in
`C:/ProgramData/anaconda3/Library/include`.

With another compiler, configure with `cmake -S . -B build/native -DCMAKE_BUILD_TYPE=Release`.
For Zig 0.14.1, also add `-G Ninja --toolchain cmake/zig.cmake`, and set
`ZIG_DIR` if Zig is not on PATH.

## Run a case

```powershell
.\build\msvc\Release\aero-solve.exe --case verification/joukowski/case.json --out build/my-airfoil
```

The output directory holds the loads, diagnostics and surface distribution.
Other starting points are `verification/cylinder/case.json` and
`verification/joukowski/fixed-trip.json`.

## Verify and plot

```powershell
aero verify             # run both test suites and record every accuracy check
aero report             # write docs/verification.md from those results
aero figures            # redraw every registered figure into build/figures
aero figures --publish  # the same, then replace docs/figures
```

Without installing, set `PYTHONPATH=python` and use `python -m aeroflow.cli` in
place of `aero`. Some figures read saved campaigns from `build/`. They are
skipped where those are missing. **Do not delete `build/`:** it holds the only
copy of those campaigns.

[verification/figures.toml](verification/figures.toml) lists the command behind each figure. To run one
suite alone, use `ctest --test-dir build/msvc -C Release` or `python -m pytest`.

To look inside the flow, open the [flow explorer](docs/figures/airfoil-explorer.html)
or the [aligned-wake version](docs/figures/aligned/airfoil-explorer.html) in a browser.

## Documents

- Method and results: [airfoil](verification/joukowski/README.md),
  [cylinder](verification/cylinder/README.md),
  [boundary layer](verification/attached/README.md)
- [Implementation plan](docs/implementation_plan.md)
- [Numerical conventions](docs/conventions.md)
- [Full numerical design](Adaptive_Cartesian_Full_Potential_Solver.md)
- [Validation roadmap](Aero_Solver_Roadmap_and_Validation_Plan.md)
