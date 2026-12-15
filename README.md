# Telltale aerodynamic solver

Telltale is the beginning of a steady full-potential aerodynamic solver with
integral boundary-layer (IBL) coupling.  The intended production architecture
is a C++ numerical core with Python case, verification, and campaign tools.

The C++20 library solves the steady subsonic potential equation on a uniform
two-dimensional square grid with prescribed boundary potentials and a volume
source. It reconstructs velocities on shared faces, freezes the density for
four Gauss–Seidel passes, and checks the nonlinear mass residual after each
update. The incompressible cylinder runner adds circular cut walls, pressure
integration, and prescribed wall mass flux. The incompressible symmetric
Joukowski runner solves for a wake jump using a discrete Kutta condition and
integrates surface pressure to obtain lift. Its optional one-way laminar
calculation marches from the forward stagnation point along both surfaces
and reports momentum and displacement thickness over the attached interval.
The separate [fixed-trip benchmark](verification/attached/README.md)
combines a C++ laminar and turbulent march with a one-dimensional channel
to check conservative two-way feedback against a known solution.
The Joukowski runner supports a one-way fixed trip on both surfaces.
It writes local skin friction, thicknesses, trailing-edge defects and a
[wake drag estimate](verification/joukowski/README.md#viscous-wake-inlet).
The pressure loads remain inviscid. The [fixed-trip feedback study](verification/joukowski/README.md#fixed-trip-feedback)
reports filtered and raw residuals separately. With a prescribed finite
transition and Anderson mixing, the [attached airfoil test](verification/joukowski/README.md#unfiltered-attached-airfoil)
passes the raw wall, lift and endpoint checks on both 320² placements.
The C++ [wake transport model](verification/joukowski/README.md#transported-wake-energy-and-shear)
evolves momentum, kinetic-energy shape and turbulent shear downstream.
The optional [surface transport model](verification/joukowski/README.md#surface-to-wake-shear-matching)
passes shear from both surfaces to the wake. The changing mass deficit
feeds back into the outer solve. The prescribed
decay model remains available as a control. Drag estimates remain experimental.
The [coupling sensitivity study](verification/joukowski/README.md#coupling-sensitivity)
compares pressure and wake drag at two grid placements and checks how
the downstream sampling location affects the result.
The [pressure integration study](verification/joukowski/README.md#leading-edge-pressure-recovery)
traces the main inviscid drag error to the leading edge. The experimental
`cubic_nose` fit reduces that bias but increases sensitivity to grid position at 320².
The [constrained cubic fit](verification/joukowski/README.md#leading-edge-conditioning)
reduces placement sensitivity across six offsets. Its inviscid pressure drag
remains biased below zero, so it is opt-in.
The Joukowski solver also accepts prescribed wall-normal speeds. Python
verification campaigns use this boundary condition to iterate between the
C++ flow and attached boundary-layer solves. They track the displacement-flux
mismatch, lift and separation locations. The separate [laminar separation runs](verification/archive/exchange/README.md#local-exchanges-near-upper-separation)
reduce the mismatch on two grid placements. Neither has reached convergence.

## Build and verify the C++ core

### Inspect the mesh and flow

Open the [offline flow explorer](docs/figures/airfoil-explorer.html) in a browser.
Switch between speed, pressure, feedback ΔCₚ and vertical velocity. Zoom in
and enable **Mesh** to inspect the underlying cell samples.

[Mesh and cut cells](docs/figures/airfoil-mesh.png) ·
[Speed, streamlines and pressure](docs/figures/airfoil-flow.png) ·
[Boundary-layer feedback](docs/figures/airfoil-feedback.png) ·
[Wake projection](docs/figures/airfoil-wake.png)

The [field export workflow](verification/joukowski/README.md#mesh-and-flow-field)
recreates these figures and writes cell data for ParaView. The example
uses the converged 1° airfoil at Re = 4 million.

The [aligned wake explorer](docs/figures/aligned/airfoil-explorer.html)
shows the same case with the viscous wake following the computed flow.
See the [three-grid comparison](docs/figures/wake-alignment.png) and
[reproduction steps](verification/joukowski/README.md#streamline-aligned-viscous-wake).

### Verification plots

[Fixed-trip plate and attached channel convergence](docs/figures/attached-channel.png) ·
[Laminar pressure-gradient errors](docs/figures/falkner-skan.png) ·
[Fixed-trip airfoil and grid refinement](docs/figures/tripped-airfoil.png) ·
[Viscous wake and drag under refinement](docs/figures/viscous-wake.png) ·
[Body and downstream wake feedback](docs/figures/downstream-wake.png) ·
[Transported wake and decay sensitivity](docs/figures/wake-transport.png) ·
[Surface friction and shear matching](docs/figures/surface-match.png) ·
[Coupled lift and drag sensitivity](docs/figures/coupling-sensitivity.png) ·
[Leading-edge pressure recovery](docs/figures/pressure-budget.png) ·
[Leading-edge conditioning](docs/figures/nose-conditioning.png) ·
[Constrained fit with feedback](docs/figures/constrained-feedback.png) ·
[Fixed-trip feedback and raw mismatch](docs/figures/attached-feedback.png) ·
[Transition and displacement gradients](docs/figures/transition-response.png) ·
[Unfiltered attached airfoil convergence](docs/figures/transition-feedback.png) ·
[Airfoil pressure and leading-edge error](docs/figures/joukowski-pressure.png) ·
[Laminar thickness and separation sensitivity](docs/figures/joukowski-laminar.png) ·
[Upper-surface gradient under grid and panel refinement](docs/figures/upper-gradient-refinement.png) ·
[Wall fits and velocity across the nose](docs/figures/wall-fit-comparison.png) ·
[Attached mass defect and wall-normal velocity](docs/figures/attached-wall-flux.png) ·
[Pressure response to prescribed wall flux](docs/figures/prescribed-airfoil-flux.png) ·
[Single boundary-layer feedback update](docs/figures/archive/frozen-update.png) ·
[Relaxation, separation and lift through 40 updates](docs/figures/archive/relaxation.png) ·
[Conservative flux at a moving attached endpoint](docs/figures/moving-endpoint-flux.png) ·
[Velocity and displacement gradients at the first coupling gap](docs/figures/archive/gap-gradient.png) ·
[Filtered feedback, separation and lift](docs/figures/archive/filtered-relaxation.png) ·
[Adaptive feedback and accepted step sizes](docs/figures/archive/adaptive-relaxation.png) ·
[Residual response to the first coupling step](docs/figures/archive/residual-acceptance.png) ·
[Predicted and measured two-surface corrections](docs/figures/archive/joint-correction.png) ·
[Lower-endpoint flux and residual prediction](docs/figures/archive/endpoint-response.png) ·
[Paired wall-flux exchanges and residual history](docs/figures/archive/paired-exchange.png) ·
[Distributed upper-surface corrections at matched speed limits](docs/figures/archive/distributed-exchange.png) ·
[Branch flux, separation movement and lift history](docs/figures/archive/branch-flux.png) ·
[Local exchanges near separation and matched controls](docs/figures/archive/local-exchange.png) ·
[Exact-field reconstruction experiment](docs/figures/leading-edge-reconstruction.png) ·
[Lift and drag under refinement](docs/figures/joukowski-loads.png) ·
[Cylinder pressure and placement sensitivity](docs/figures/cylinder-pressure.png)

These snapshots use the 5° Joukowski sweep and impermeable cylinder refinement
cases. Add `--plots` to a retained sweep to keep its figures next to its case
inputs, surface CSVs and result records. Use a fresh output directory for each
solver revision. Plotting requires Matplotlib (`python -m pip install -e ".[plots]"`).

```powershell
python verification/joukowski/sweep.py build/msvc/Release/aero-solve.exe --out build/airfoil-run --plots
python verification/joukowski/laminar.py build/msvc/Release/aero-solve.exe --out build/laminar-run --plots
python verification/cylinder/sweep.py build/msvc/Release/aero-solve.exe --out build/cylinder-run --plots
```

To regenerate figures from existing data, run
`python verification/plot_sweep.py joukowski build/airfoil-run` or
`python verification/plot_sweep.py cylinder build/cylinder-run`.
Images are written under the sweep's `plots/` directory.

### Build commands

The Python verification tests use NumPy and SciPy. Install the test and
plot extras with `python -m pip install -e ".[test,plots]"` in the interpreter
used by CMake.

The native case reader requires the nlohmann/json headers. If CMake cannot
locate them, pass `-DNLOHMANN_INCLUDE_DIR=<directory containing nlohmann/>`
when configuring. This workstation has them in
`C:/ProgramData/anaconda3/Library/include`. On Windows with standalone Visual
Studio 2022 C++ Build Tools, configure an x64 Release build from the repository root:

```powershell
cmake -S . -B build/msvc -G "Visual Studio 17 2022" -A x64
cmake --build build/msvc --config Release
ctest --test-dir build/msvc -C Release --output-on-failure
```

Run these commands from the repository root with CMake and a C++20 compiler.

```sh
cmake -S . -B build/native -DCMAKE_BUILD_TYPE=Release
cmake --build build/native --config Release
ctest --test-dir build/native -C Release --output-on-failure -V
```

With Zig 0.14.1 as the C++ compiler, add `-G Ninja --toolchain cmake/zig.cmake`
to the configure command in a fresh build directory. Set `ZIG_DIR` to the
directory containing the Zig executable if it is outside PATH.

`aero-verify` solves a manufactured potential on 8, 16 and 32 intervals per
axis at freestream Mach 0 and 0.4. It reports maximum potential error,
nonlinear residual and integrated mass imbalance. The regression requires at
least order 1.8 on each refinement. The case exercises smooth Cartesian flow.
Run the embedded cylinder case and retain its surface distribution, force
coefficients and balance diagnostics in a fresh directory:

```powershell
.\build\msvc\Release\aero-solve.exe --case verification/cylinder/case.json --out build/my-cylinder
python verification/cylinder/sweep.py build/msvc/Release/aero-solve.exe --out build/my-cylinder-sweep
```

The [cylinder verification notes](verification/cylinder/README.md) give the
measured errors, discretization and current limits.

Run a lifting section with
`aero-solve --case verification/joukowski/case.json --out build/my-airfoil`.
The [lifting verification](verification/joukowski/README.md) covers incidence,
refinement, wake angle, mesh placement, tessellation and farfield sensitivity.

Maximum potential errors from the native manufactured-flow sweep:

| Intervals per axis | Mach 0 | Mach 0.4 |
| ---: | ---: | ---: |
| 8 | 7.7704e-4 | 7.7831e-4 |
| 16 | 1.9314e-4 | 1.9342e-4 |
| 32 | 4.8215e-5 | 4.8283e-5 |

Python provides the independent closure, conservative flux and Blasius
references. To cross-check the native Mach 0.4 solution, pass the built
executable path to `python verification/manufactured/check_native.py`.

## Run the current verification suite

From the repository root:

```powershell
python -m pytest
```

The source package uses a `python/` layout.  Pytest adds that directory to the
import path through `pyproject.toml`; an editable install is optional.

## Design documents

- [Implementation plan](docs/implementation_plan.md)
- [Numerical conventions](docs/conventions.md)
- [Full numerical design](Adaptive_Cartesian_Full_Potential_Solver.md)
- [Validation roadmap](Aero_Solver_Roadmap_and_Validation_Plan.md)

The first release target is a lifting 2D airfoil with converged pressure,
fixed-trip boundary-layer interaction, viscous-wake momentum drag, and explicit
failure/validity reporting.  Three-dimensional aircraft work starts only after
the 2D conservation, wake, Kutta, and coupling gates pass.
