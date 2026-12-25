# A wing from a surface mesh

`aero mesh` reads the surface of a wing from an STL file, looks for faults, and says whether the
[wing on cut cells](../decisions/wing-cut-cells.md#step-3-a-wing-from-a-surface-mesh) can use it.

```powershell
aero mesh my-wing.stl
```

```text
15550 triangles, 7872 points, parts: wing
from (0, 0, -0.089999) to (1, 4.125, 0.25159)
no faults
semispan 4.125, tip chord 0.5, aspect ratio 11, with a root chord of 1
trailing edge: -2.21 degrees back, 3.27 degrees up, corner 24.59 degrees at the root and 17.89 at the tip
```

The solver for such wings is still [a trial](https://github.com/khalilsb/Telltale/blob/main/prototypes/amrex-wing/README.md) outside the installed programs. Once it is built, [`aero flow`](flow.md) runs it on the STL file and shows the result in 3D. `--out wing.txt` writes the file that it reads.

## What the file must hold

```mermaid
flowchart LR
    A["STL file"] --> B["Points that<br/>coincide are joined"]
    B --> C{"Faults?"}
    C -- yes --> D["Named, with a<br/>place for each"]
    C -- no --> E["Sharp edge =<br/>trailing edge"]
    E --> F{"Straight edge, one body,<br/>room for the sheet?"}
    F -- no --> G["Refused,<br/>with the reason"]
    F -- yes --> H["Sections, chord,<br/>corner angle"]
    H --> I["File for the<br/>solver"]
```

- **Axes:** $x$ downstream, $y$ to the right tip, $z$ up, with the plane of symmetry at $y=0$. Any size and any place along $x$ and $z$.
- **The right half,** open or closed at $y=0$, or the whole wing with edges along $y=0$.
- **Normals outwards,** which means that the corners of a triangle run counter-clockwise seen from outside.
- **A sharp trailing edge,** with less than 60° inside the wing, all the way from the root to the tip. A thin blunt edge has to be closed first.
- **At least five digits after the point** for a chord of 1 and up to about 100 panels along each side of the chord. Finer meshes need more. Points closer than $2\times10^{-7}$ of the size of the mesh become one.
- **Triangles.** Text files may hold several named solids. Their names are kept and appear in the list of faults. Binary files have no names.

## Faults

| Fault | What is reported |
|---|---|
| Hole | A side with only one triangle, away from the plane of symmetry |
| Overlap | Triangles that cut through each other or lie on each other, and sides with more than two triangles |
| Flipped normal | Triangles that point the other way than their neighbours, or a whole body turned inside out |
| Tiny panel | Longest side below $10^{-5}$ of the size of the mesh |
| Stretched panel | Longest side more than 1000 times the height on it |
| Missing trailing edge | No sharp edge, or one that does not reach from the root to the tip |

Each line names the part, the number of triangles and the place of the first one:

```text
wing: hole, 3 found, the first at (0.5073, 0.9333, 0.05255)
```

With any fault the command returns 1 and writes nothing.

## Good meshes that the solver cannot use

The command says `not for the cut-cell program`, gives the reason, and also returns 1 when

- the trailing edge is off the straight line from root to tip by more than $10^{-4}$ root chords. Below that, each section is moved with its edge;
- the mesh is more than one closed body, or the two halves of a whole wing are not mirror images;
- a flat sheet from the trailing edge along $x$ does not reach at least 0.3 root chords into every section. At 12% thickness that rules out an angle of 5° between a section and the $x$ axis, a tip chord of 0.3, and camber of 4%.
  The three add up: 3% of camber passes with the chord along $x$, and not with the section 1° nose up.

## How fine the mesh must be

The solver sees flat triangles, so the mesh decides how round the nose is. On a wing with 20° of sweep and 4° of twist, 96 panels along
each side of the chord, closer together at the nose and the tail, give the lift of the exact shape to better than 0.1%
([result](../decisions/wing-cut-cells.md#step-3-a-wing-from-a-surface-mesh)).

## From Python

```python
from aeroflow import surface_mesh

mesh = surface_mesh.read_stl("my-wing.stl")
for fault in surface_mesh.check(mesh):
    print(fault)
half = surface_mesh.right_half(mesh)
edge = surface_mesh.trailing_edge(half)          # points from the root to the tip
curve = surface_mesh.section(half, y=1.0)        # (x, z), from the tail along the upper side and back
```

`surface_mesh.wing_mesh` makes the mesh of a wing with sweep, twist, dihedral and taper, for trying this out.

## What it cannot do yet

- CGNS files and quadrilaterals. The format for meshes with names and marked edges will be chosen after looking at a real export ([issue #82](https://github.com/khalilsb/Telltale/issues/82)).
- Trailing edges with a kink or a curve. The check for faults accepts them, the solver does not.
- Camber. Some cambered wings are accepted, for example 12% thick with 3% of camber at 40% of the chord, but their lift and pressure have not been compared with another method.
- Bodies other than a wing: a fuselage has no sharp edge from the root to the tip. In Python, `check(mesh, wing=False)` leaves that fault out.
