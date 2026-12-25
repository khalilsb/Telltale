# Trial of a wing on cut cells

The program behind [a wing on cut cells](../../docs/decisions/wing-cut-cells.md), all three steps of
[issue #40](https://github.com/khalilsb/Telltale/issues/40). It is not part of Telltale. The main build, CI and `aero verify`
never build it.

| File | Purpose |
|---|---|
| `sheet.hpp` | Velocity of the smooth vortex sheet, in closed form |
| `sheet_test.cpp` | Its checks: direct integration, no divergence or curl, and the 2D series |
| `mesh.hpp` | A wing from triangles: distance and side of a point, and the box around a slice |
| `mesh_test.cpp` | Its checks on a prepared wing: every triangle in turn, and the solid angle |
| `field.hpp` | The velocity at any point from the solution on all grids, and streamlines |
| `main.cpp` | Solves one wing at any number of incidences and prints one JSON line |
| `measure.py` | Runs every case, scores it against the [limits](../../verification/wing/cut-cell-wing-limits.md) and stores the results |
| `sweep.py` | The same for the wings with sweep, twist and dihedral, and their [limits](../../verification/wing/cut-cell-wing-sweep-limits.md) |
| `plot_sweep.py` | Draws their figure. `aero figures wing-cut-cells-sweep` runs it |
| `sweep-reference.csv`, `sweep-results.json`, `sweep-results.csv` | Their reference, raw output and scores |
| `surface.py` | Makes the meshes, writes and reads them as STL, runs the wings from them, and scores them against their [limits](../../verification/wing/cut-cell-wing-mesh-limits.md) |
| `plot_surface.py` | Draws their figure. `aero figures wing-cut-cells-mesh` runs it |
| `mesh-reference.csv`, `mesh-results.json`, `mesh-results.csv` | Their reference, raw output and scores |
| `flow.py` | Runs a wing with points and streamlines around it, and scores the velocity against its [limits](../../verification/wing/cut-cell-wing-field-limits.md) |
| `plot_flow.py` | Draws their figure. `aero figures wing-cut-cells-flow` runs it |
| `flow-planes.csv`, `flow-lines.csv`, `flow-results.csv` | The velocity in planes, the streamlines, and the scores |
| `nose.py` | Finds why the pressure at the nose is wrong: repeats the fits of the wall speed with one thing changed at a time, against its [limits](../../verification/wing/nose-pressure-limits.md) |
| `plot_nose.py` | Draws its figure. `aero figures wing-nose-pressure` runs it |
| `nose-results.csv`, `nose-profile.csv` | Its scores, and the speed on the wall of the sections |
| `fit.py` | Scores the pressure and the drag with the old and the new fit at the nose, against its [limits](../../verification/wing/nose-fit-limits.md) |
| `plot_fit.py` | Draws its figure. `aero figures wing-nose-fit` runs it |
| `fit-results.csv`, `fit-profile.csv` | Its scores, and the speed at the nose of the section |
| `drag.py` | Drag of wings with one angle at a time, and of the section at eight places in the grid, for the [search](../../verification/wing/drag-cause-limits.md) for the error of the drag |
| `drag-results.csv`, `drag-results-outside.csv` | Its scores, with the program as it is and with `inside=0` (`drag.py --outside`) |
| `drag_parts.py`, `swept_nose.py`, `nose_cells.py` | Split the error of the section, repeat the fit on the exact flow of an endless swept wing, and compare rules for the cells of the fit, from stored output |
| `plot.py` | Draws the figure from the stored results. `aero figures wing-cut-cells` runs it |
| `reference.csv` | The 3D panel method on three grids, with its wake in the plane of the wing and along the stream |
| `results.json`, `results.csv`, `surface-pressure.csv` | Raw output, scores, and the pressure on the upper side |

## Build

This needs the 3D AMReX of the [first trial](../amrex-sphere/README.md#build), installed with `-DAMReX_MPI=ON`. From the repository
root, with `$sdk` the folder of the Microsoft MPI kit that holds `Include` and `Lib`:

```powershell
cmake -S prototypes/amrex-wing -B build/amrex/wing-mpi "-DCMAKE_PREFIX_PATH=$PWD/build/amrex/install-mpi" `
  "-DMPI_CXX_INCLUDE_DIRS=$sdk/Include" "-DMPI_CXX_HEADER_DIR=$sdk/Include" `
  "-DMPI_msmpi_LIBRARY=$sdk/Lib/x64/msmpi.lib" -DMPI_CXX_LIB_NAMES=msmpi
cmake --build build/amrex/wing-mpi --config Release
build/amrex/wing-mpi/Release/sheet-test.exe
python prototypes/amrex-wing/measure.py build/amrex/wing-mpi/Release/amrex-wing.exe
python prototypes/amrex-wing/sweep.py build/amrex/wing-mpi/Release/amrex-wing.exe
python prototypes/amrex-wing/surface.py build/amrex/wing-mpi/Release/amrex-wing.exe
python prototypes/amrex-wing/flow.py build/amrex/wing-mpi/Release/amrex-wing.exe
python prototypes/amrex-wing/nose.py build/amrex/wing-mpi/Release/amrex-wing.exe
python prototypes/amrex-wing/fit.py build/amrex/wing-mpi/Release/amrex-wing.exe
```

The program also builds against the serial AMReX and gives the same numbers. The stored results of `measure.py` come from the program of step 1. The pressures, and the lift and drag from them, that `measure.py`, `sweep.py`, `surface.py` and `flow.py` stored were made before the new fit at the nose. `fit=0` gives them, those of `measure.py` to about 0.00001. A wing prepared by an older version of `aeroflow` has to be prepared again.
The present one repeats the lift of its straight wing at 64 cells per chord to 1 part in 80,000.

## Run one case

```powershell
mpiexec -n 8 build/amrex/wing-mpi/Release/amrex-wing.exe cells=64 threads=1 alpha=4 0
```

A wing from a surface mesh has to be [prepared](../../docs/guide/surface-mesh.md) first:

```powershell
aero mesh my-wing.stl --out wing.txt
build/amrex/wing-mpi/Release/mesh-test.exe wing.txt
mpiexec -n 8 build/amrex/wing-mpi/Release/amrex-wing.exe cells=64 threads=1 first=0.0625 mesh=wing.txt
```

[`aero flow`](../../docs/guide/flow.md) does both and shows the result in 3D.

The lift coefficient then stands for the area of the mesh's plan, and lengths for a root chord of 1.

| Setting | Meaning | Default |
|---|---|---|
| `cells` | Finest cells per chord. Times `base` it must be a power of two | 32 |
| `alpha` | Incidences in degrees. More of them cost no more solves | 4 |
| `mesh` | File of a prepared wing. It replaces the settings from `aspect` to `turn`, and `section` | none |
| `aspect`, `thickness` | Aspect ratio, and thickness over chord | 6, 0.12 |
| `sweep`, `dihedral` | Of the quarter-chord line, in degrees | 0, 0 |
| `twist` | Tip section against the root section, nose up, in degrees | 0 |
| `turn` | Turns the wing and the stream nose up in the grid. The wake stays in the grid, so it turns against the wing | 0 |
| `passes`, `extra` | Most passes of the cross terms, and passes more than needed. 1 pass leaves the terms out. Otherwise the program stops if they have not settled | 30, 0 |
| `dipoles` | 1 solves the known flow of dipoles in the wing, as a check | 0 |
| `verbose` | 1 or 2 shows AMReX's solver at work | 0 |
| `section` | 1 lets the wing span the box, for the flow of a section | 0 |
| `slab` | With `section`, width of the box in its largest cells. 8 needs half the memory of 16; 4 is too few for the solver | 16 |
| `inside` | 0 leaves the cut cells whose centre lies inside the wing out of the fit at the nose. Tried and not kept | 1 |
| `base`, `half` | Largest cell in chords, and the reach of the box in such cells | 0.5, 32 |
| `pad` | Cells around the wing on every level. Below 6 the program may stop, because the finest grid can end before the fit at the edge does | 6 |
| `offset` | Place of the leading edge in the largest cells | 0.3 |
| `chordwise` | Pieces of the sheet along the chord | 16 |
| `last`, `ratio`, `most` | Pieces along the span: the last one in finest cells, the growth inwards, the longest in chords | 1, 1.6, 0.5 |
| `first` | Length of the piece at the root in chords, growing outwards by `ratio`. 0 leaves the pieces there at their longest. A wing with sweep, twist or dihedral needs 0.0625 | 0 |
| `any_last` | 1 allows `last` below 0.5, where the load at the tip goes wrong | 0 |
| `spanwise` | If not 0, that many pieces at the sines of even angles instead: the first settings | 0 |
| `threads` | Threads per process for the sheet's velocity | 4 |
| `out` | Prefix of files with the velocity on the wall, one per process | none |
| `points` | File of points, three numbers a line, in root chords. The velocity there goes to `<out>-points.csv` | none |
| `lines` | File of points where streamlines start. They go to `<out>-lines-<process>.csv` | none |
| `until` | Place along $x$ where streamlines end | 3 |
| `fit` | How the speed on the wall is read near the round nose: 1 follows the nose, 0 is the quadratic in space that is used elsewhere | 1 |
| `nose` | Part of the chord over which the cells and values of the wall's fits are written to `<out>-nose-<process>.bin`, for the first incidence, 0 for none. Needs `out`. `nose.py` uses it with `fit=0` | 0 |
