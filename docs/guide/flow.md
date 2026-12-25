# The flow around a wing in 3D

`aero flow` takes the [surface mesh of a wing](surface-mesh.md), solves the potential flow around it on
[cut cells](../decisions/wing-cut-cells.md), and writes a page that shows the result in 3D.

```powershell
aero flow my-wing.stl --out build\my-wing
```

```text
lift coefficient 0.3037 at 4 degrees, aspect ratio 11
1079808 cells, 64 per root chord at the wing
Open C:\...\build\my-wing\view.html
```

The page is one file. It opens in a browser with WebGL 2 and needs no network, so it can be copied or sent as it is.

**The solver is still a trial** and does not come with the package. Build it once, as
[its README](https://github.com/khalilsb/Telltale/blob/main/prototypes/amrex-wing/README.md#build) says. It needs AMReX and MPI. Without it the command stops and says where it looked. The command also needs scipy, which the [installation](install.md) includes.

```mermaid
flowchart LR
    A["STL file"] --> B["Checked as by<br/>aero mesh"]
    B --> C["Cut cells and<br/>one solve for each<br/>part of the flow"]
    C --> D["Pressure on<br/>the wall"]
    C --> E["Velocity in slices<br/>and behind the wing"]
    C --> F["Streamlines"]
    D --> G["view.html"]
    E --> G
    F --> G
```

## Options

| Option | Meaning | Default |
|---|---|---|
| `--out` | Folder for the results and the page. The results of an earlier run in it are replaced | required |
| `--cells` | Grid cells per root chord at the wing: 16, 32, 64 or 128 | 64 |
| `--alpha` | Incidence in degrees, against the $x$ axis of the mesh | 4 |
| `--processes` | Processes of the solver. More than the computer has cores makes it slower | 8 |
| `--solver` | The solver's program, if it is not in `build/amrex/wing-mpi` | |

Without an STL file, `aero flow --out FOLDER` writes the page again from the results in the folder.

Use 32 cells for a first look and 128 for numbers. The wing in the figure below took 3 minutes at 64 cells and 11 at 128, on 6 processes beside other work, with 3.5 and 8.8 GB of memory.

## What the page shows

![A slice, the wake and streamlines of a turboprop-like wing](../figures/wing-cut-cells-flow.png)

This figure shows the same quantities as the page. There the wing can be turned and zoomed, and these can be chosen:

- **Pressure, Mesh, Cut cells:** the wing coloured by the pressure coefficient, with its triangles, or as the pieces of wall that the solver works with, one dot each.
- **Slice:** the pressure in the air around one section. The wing is cut open there. The slider under the picture moves the section along the span.
- **Streamlines:** lines that start half a chord in front of the wing.
- **Behind the wing:** how fast the air moves up or down one chord behind the wing.
- **Both halves:** the mirror image as well.

Below the picture are the pressure around the chosen section and the load along the span.

The pressure coefficient is $c_p=1-|\mathbf u|^2/U_\infty^2$, without compressibility and without boundary layers. Lengths are in root chords, with the root's trailing edge at $x=1$, $z=0$.

## What to trust

| Quantity | How far it was checked |
|---|---|
| Lift, and load along the span | Within 0.2% of a panel method on [one turboprop-like wing](../decisions/wing-cut-cells.md#result-of-step-3) at 128 cells, inboard of 90% of the semispan |
| Velocity in the air | [About 1% error on a known flow](../decisions/wing-cut-cells.md#the-flow-around-the-wing) at 128 cells, two cells or more from the wall |
| Pressure on the wall from 10% to 95% of the chord | On the same wing, the pressure coefficient changes by at most 0.03 from 64 to 128 cells inboard of 90% of the semispan. Nearer to the tip by more, up to 0.13 in the last 2% |
| Pressure from 1% to 10% of the chord | On the same wing and inboard of 90% of the semispan, changes by at most 0.26 from 1% to 2% of the chord and 0.08 behind that, with [the better fit](../decisions/wing-cut-cells.md#a-better-fit-at-the-nose) |
| Pressure on the first 1% of the chord | **Not reliable.** It changes by up to 0.7 there, and by more near the tip |
| Drag from the pressure | On [five cases](../decisions/wing-cut-cells.md#a-better-fit-at-the-nose), within 0.0005 of the right value at 128 cells, which is up to 23% of the induced drag, and within 0.003 at 64. The page does not show it |

No measurement has been compared with these results. Do not use them for design decisions.

The mesh has to meet the [conditions of `aero mesh`](surface-mesh.md#good-meshes-that-the-solver-cannot-use): one wing with a straight, sharp trailing edge and little camber. Its semispan has to be less than 12 root chords, and shorter with strong sweep.

## Files in the folder

| File | Content |
|---|---|
| `view.html` | The page |
| `flow.json` | Lift, load along the span, and the size of the grid |
| `flow-wall-*.csv` | Place, area and velocity of every piece of wall |
| `flow-points.csv` | Velocity in the slices and behind the wing. `cell` is the size of the grid cells it comes from, 0 far away and −1 inside the wing |
| `flow-lines-*.csv` | Streamlines. `end` is 0 for a line that left the picture downstream |
| `wing.txt`, `points.txt`, `starts.txt` | Input of the solver |
