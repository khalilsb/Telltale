# AMReX trial

The test program behind the [grid and solver decision](../../docs/theory/11-refined-grid-choice.md).
It is not part of Telltale. The main build, CI and `aero verify` never touch it.

| File | Purpose |
|---|---|
| `main.cpp` | Solves one case with AMReX and prints one JSON line |
| `measure.py` | Runs every case and writes `results.json` |
| `results.json` | The raw output behind the figures and tables |

## Build

This needs AMReX 26.12 with embedded boundaries and linear solvers. On Windows, leave OpenMP
off: AMReX does not compile with it under MSVC. From the repository root:

```powershell
git clone --depth 1 --branch 26.12 https://github.com/AMReX-Codes/amrex build/amrex/src
$env:CL = "/MP"   # compile files in parallel
cmake -S build/amrex/src -B build/amrex/obj-serial -DAMReX_SPACEDIM=3 -DAMReX_EB=ON `
  -DAMReX_LINEAR_SOLVERS=ON -DAMReX_OMP=OFF -DAMReX_MPI=OFF -DAMReX_FORTRAN=OFF `
  -DAMReX_PARTICLES=OFF "-DCMAKE_INSTALL_PREFIX=$PWD/build/amrex/install-serial"
cmake --build build/amrex/obj-serial --config Release --target install
cmake -S prototypes/amrex-sphere -B build/amrex/sphere-serial `
  "-DAMReX_DIR=$PWD/build/amrex/install-serial/lib/cmake/AMReX"
cmake --build build/amrex/sphere-serial --config Release
```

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
| `max_grid` | Largest block, in cells per side | 32 |
