# AMReX trial

The test program behind the [grid and solver decision](../../docs/decisions/refined-grid.md).
It is not part of Telltale. The main build, CI and `aero verify` never touch it.

| File | Purpose |
|---|---|
| `main.cpp` | Solves one case with AMReX and prints one JSON line |
| `measure.py` | Runs every case and writes `results.json` |
| `plot.py` | Draws the figure and table from `results.json`. `aero figures amrex-trial` runs it |
| `results.json` | The raw output behind the figure and tables. Timings come from two sessions, and the second was slower |

## Build

This needs AMReX 26.12 with embedded boundaries and linear solvers. On Windows, leave OpenMP
off: AMReX does not compile with it under MSVC. From the repository root:

```powershell
git clone --depth 1 --branch 26.12 https://github.com/AMReX-Codes/amrex build/amrex/src
$env:CL = "/MP"   # compile files in parallel
cmake -S build/amrex/src -B build/amrex/obj-serial -DAMReX_SPACEDIM=3 -DAMReX_EB=ON `
  -DAMReX_LINEAR_SOLVERS=ON -DAMReX_LINEAR_SOLVERS_INCFLO=OFF -DAMReX_LINEAR_SOLVERS_EM=OFF `
  -DAMReX_OMP=OFF -DAMReX_MPI=OFF -DAMReX_FORTRAN=OFF -DAMReX_PARTICLES=OFF `
  "-DCMAKE_INSTALL_PREFIX=$PWD/build/amrex/install-serial"
cmake --build build/amrex/obj-serial --config Release --target install
cmake -S prototypes/amrex-sphere -B build/amrex/sphere-serial `
  "-DCMAKE_PREFIX_PATH=$PWD/build/amrex/install-serial"
cmake --build build/amrex/sphere-serial --config Release
```

Keep the two solver switches off. With them on, one unneeded file compiled for more than an
hour without finishing.

For the parallel runs, repeat with `-DAMReX_MPI=ON`. That needs the Microsoft MPI runtime and
its development kit.

## Run one case

```powershell
build/amrex/sphere-serial/Release/amrex-sphere.exe n=64 levels=2 shift=.3 .4 .2
```

| Setting | Meaning | Default |
|---|---|---|
| `n` | Coarse cells per side | 32 |
| `levels` | 1, or 2 to refine the middle half of the box | 2 |
| `shift` | Grid position, in coarse cells | 0 0 0 |
| `geometry` | `sphere`, `cylinder` (circulation and a wake jump), `plate` or `wedge` | `sphere` |
| `thickness` | Plate thickness in finest cells, or the tangent of the wedge half-angle | 0.2 |
| `fade` | 1 fades the cylinder's wake jump out before the refined boundary | 0 |
| `span` | 0 stops the cylinder's refined box halfway along its length | 1 |
| `fit_only` | 1 gives the wall-speed fit the exact potential, to show its own error | 0 |
| `coarsen` | 0 builds the coarse geometry from the shape, not from the fine cells | 1 |
| `max_grid` | Largest block, in cells per side | 32 |
