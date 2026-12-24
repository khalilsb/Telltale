# Choosing the refined grid and solver

**Status: accepted on 15 December 2026.** Tested with AMReX 26.12 ([issue #19](https://github.com/khalilsb/Telltale/issues/19)).

The refined grid and the finite wing need three things Telltale does not have: grids of
different cell size that exchange mass exactly, a solver whose cost does not grow with the
grid, and parallel runs. [AMReX](https://amrex-codes.github.io/) is a C++ library that offers
all three. This page records what it did on problems with known answers.

## Decision

**Build the refined grid on AMReX. Keep the wake, the Kutta condition and the boundary layers
as Telltale code. Do not rewrite in Rust.**

Four conditions come with it:

1. The wake's jump in potential must not reach a refined boundary. Fading it out first
   works, but the fade tried here is still too coarse to use as it is. *Since solved without a
   fade: see [what came next](#what-came-next).*
2. The refined region must contain the whole body.
3. A sharp trailing edge must lie on a grid plane of the coarsest level, as it already must
   in Telltale.
4. The coarse geometry must be built from the shape, not derived from the fine cells.

The third condition was the largest open risk for a wing with twist, sweep or dihedral. *Since solved for a straight trailing edge, by slanting the grid:
see [the wing on cut cells](wing-cut-cells.md#step-2-sweep-twist-and-dihedral).*

```mermaid
flowchart LR
    subgraph AMReX
        G["Coarse and fine grids"]
        C["Cut-cell geometry"]
        M["Multigrid solver"]
        P["Parallel runs"]
    end
    subgraph Telltale
        W["Wake jump and fade"]
        K["Kutta condition"]
        F["Free-air outer boundary"]
        S["Wall speed and pressure"]
        B["Boundary layers and coupling"]
    end
    G --> M
    C --> M
    W -->|source term| M
    F -->|boundary values| M
    M -->|potential| S --> K --> W
    S --> B -->|wall flux| M
```

## What was measured

![Sphere accuracy, wake jump error and solver iterations](../figures/amrex-trial.png)

| Question | Result |
|---|---|
| Is the surface speed right? | Yes. RMS error falls from 0.73% to 0.07% over three grids |
| Is mass conserved between coarse and fine cells? | Yes, to $10^{-11}$ in every coarse cell |
| Does the solver slow down on finer grids? | No. It takes 7 iterations on every sphere grid |
| Can a wake cross the refined boundary? | Not directly. Fading the jump removes the stuck error but adds its own |
| Can it hold a thin trailing edge? | Yes on a grid plane. No elsewhere |
| Does it build on Windows? | Yes, in 5 to 7 minutes, with or without MPI. Not with OpenMP |

All values are in [the results table](../../prototypes/amrex-sphere/amrex-trial.csv).

### Sphere

The exact potential for a sphere of radius $R$ in a stream of unit speed is

$$
\phi = x\left(1+\frac{R^3}{2r^3}\right), \qquad |u|_{wall} = \tfrac{3}{2}\sin\theta .
$$

The box is eight radii wide. A refined region with half the cell size covers the middle half
of it. The second grid position moves the grid by 0.3, 0.4 and 0.2 coarse cells.

| Finest cell / radius | Centered: RMS speed error | Order | Shifted: RMS speed error | Order |
|---|---|---|---|---|
| 1/8 | 0.73% | | 0.81% | |
| 1/16 | 0.21% | 1.76 | 0.23% | 1.82 |
| 1/32 | 0.073% | 1.56 | 0.076% | 1.60 |

AMReX returns the potential, not the wall speed. The speed comes from a least-squares fit
written for this trial. Given the exact potential, the same fit still has RMS errors 61–80%
as large. The largest single error falls more slowly, at about first order between the last
two grids, from 0.83% to 0.46% on the centered grid.

### Mass across the refined boundary

The test replaces the coarse flux on the refined boundary by the sum of the fine fluxes, then
balances every coarse cell outside. The largest imbalance is $1.1\times10^{-11}$, where the
flow through the box is 4.

AMReX's `getFluxes` does not make that replacement. Its coarse and fine values differ by up
to $6\times10^{-4}$ per unit area on the coarsest grid. Telltale must average the fine fluxes
down itself before it reports a mass balance.

When the **body** crosses the refined boundary, conservation is lost. Nine runs with a larger
sphere, off center, left net outflows from $3\times10^{-5}$ to $1.4\times10^{-2}$.

Those runs also showed that AMReX's default geometry step can fail on a smooth body. It
derives the coarse cells from the fine ones, and three of the nine spheres could not be
built. Building the coarse geometry from the shape worked every time.

### The wake jump

A lifting wake is a surface where the potential jumps by the circulation $\Gamma$. AMReX has
no such condition, but the jump can be moved to the right-hand side. For a face between
cells $k-1$ and $k$ on the wake,

$$
F = -\frac{\phi_k-\phi_{k-1}+\Gamma}{h}.
$$

The test is circulation around a cylinder, $\phi=\Gamma\theta/2\pi$, with the jump on the
half plane $z=0$, $x>0$.

| Coarse cell / radius | One level | Two levels | One level, faded | Two levels, faded |
|---|---|---|---|---|
| 1/4 | 0.018% | 1.61% | 4.11% | 3.98% |
| 1/8 | 0.0069% | 1.61% | 1.16% | 1.12% |
| 1/16 | 0.0012% | 1.61% | 0.24% | 0.24% |

*Largest error in potential, as a percentage of $\Gamma$. The second level halves the cell
size in the middle of the box.*

On one level, with the wake on a grid plane, the method is second order. With two levels the
error stops falling. It sits in the last fine cell before the refined boundary, next to the
wake. AMReX fills the cells beyond that boundary by interpolating coarse values, and the
interpolation reaches across the jump. Mass still balances, so a mass check alone would miss
this.

**Fading the jump removes the stuck error without changing AMReX.** Solve for

$$
\psi = \phi-\Gamma\,w(x)\,H(-z),
$$

where $H$ is 1 below the wake and 0 above it, and $w$ rises smoothly from 0 to 1 inside the
refined region. The jump in $\psi$ is $\Gamma(1-w)$, which is zero at the refined boundary.
In exchange, the cells below the wake gain a smooth source $\Gamma w''(x)$. Writing it as a
difference of $w'$ on the cell faces makes it sum to zero exactly.

The faded errors are the same with one level and with two, so the refined boundary no longer
adds any. What remains is the fade's own error. It sits outside the refined region, where the
coarse cells are too large for the source. It falls at second order, but at 0.24% it is 200
times the one-level error. A fade that stays inside the refined region has not been tried.
Neither has circulation that varies along a span, which adds a second source term.

### Thin trailing edges

AMReX finds the body by asking which grid points lie inside it. A piece of the body that
passes between grid points disappears, and a cell with fluid on both sides of the body is not
allowed. The table shows a wedge whose surfaces each slope by 0.1. NACA 0012 closes
at about 0.14.

| Distance from a coarse grid plane | One level | Two levels, coarse geometry derived | Two levels, coarse geometry from the shape |
|---|---|---|---|
| 0 | Whole edge, 8 iterations | Whole edge, 9 iterations | Whole edge, 9 iterations |
| 0.3 coarse cells | Last 2 cells missing | Cannot be built | Last 3 fine cells missing |
| 0.5 coarse cells | Last 4 cells missing | Cannot be built | Whole edge, 37 iterations |

The wedge spans the whole box, so it also crosses the refined boundary. That may account for
some of the extra iterations.

**A lost edge gives no warning.** A plate 0.2 cells thick can vanish completely, and the
solver then converges to flow with no body. Telltale must check the body's size after the
geometry is built.

Telltale has the same limit today. It inserts a grid line along the chord
([chapter 2](../theory/02-cut-cells.md)).

### Speed and memory

Solve time for the centered sphere with two levels. Each entry is the fastest of five runs on
a 16-core laptop that mixes fast and slow cores. A second session was up to 3.3 times
slower, and the laptop was on battery when checked afterwards. Read these as rough sizes.

| Processes | 0.5 million cells | 4.2 million cells | Memory, 4.2 million cells |
|---|---|---|---|
| 1 | 1.03 s | 6.8 s | 1.9 GB |
| 2 | 0.58 s | 4.2 s | 2.0 GB |
| 4 | 0.38 s | 2.7 s | 2.0 GB |
| 8 | 0.39 s | 2.4 s | 2.1 GB |

Results are the same on any number of processes. The geometry step is extra, at 0.4 to 2.1 s.
Memory does not simply follow the cell count: the smaller case peaks at 1.5 GB, of which
1.3 GB is reached while building the geometry.

Telltale's conjugate-gradient solver takes 84 iterations on a 64² cylinder and 1,075 on
1,024². The second run takes 53 s for one million cells in 2D, on one core.

## What AMReX does not provide

| Missing | What Telltale would do |
|---|---|
| A potential jump across the wake | Source term and fade, shown above |
| A thin edge that lies between grid planes | Keep the edge on a plane, and check the body's size after every build |
| More than one wall piece in a cell | Refuse such a grid, as now |
| Conserved mass where a body crosses the refined boundary | Refine around the whole body |
| Wall speed and pressure | Keep Telltale's fits and extend them to 3D |
| Kutta condition, free-air outer boundary, boundary layers | Keep Telltale's code |

## Options considered

| Option | For | Against |
|---|---|---|
| **AMReX** | Everything measured above | Large dependency. The wake needs the fade |
| AMReX grids with our own solver step | Full control of the wake at the refined boundary | Rewrites part of what worked best. Needed if no fade is accurate enough |
| Our own grid and multigrid | No new dependency | Must rebuild and verify what AMReX already does, then add parallel runs |
| hypre or PETSc | Strong solvers | Solvers only. The grids and cut cells would still be ours. Not tested |
| Kratos | Already has a potential-flow module | Uses unstructured meshes. Not tested |

The [implementation plan](../implementation_plan.md) asks for a comparison with Kratos before
the refined grid. **That comparison was not made**, and this decision drops it.

### Why not Rust

The slow part is the method, not the language. Telltale needs 1,075 iterations where
multigrid needs 7, and a Rust version of the same method would still need 1,075. AMReX is
C++, so a Rust code would have to call it through a C layer or replace it. Revisit this only
if AMReX is rejected.

## What it costs

- **Build time.** A Windows build from source takes 5 to 7 minutes, as long as two sets of
  solvers that Telltale does not need are switched off. With them on, one build was stopped
  unfinished after two hours. CI today takes eight minutes in total, so it would need a stored
  build. Build time on Linux was not measured.
- **No OpenMP on Windows.** AMReX 26.12 does not compile with OpenMP under MSVC. MPI works
  and needs Microsoft's free runtime and development kit.
- **License.** AMReX uses a BSD-style license. Keep its notice with any copy.

## Other AMReX projects

| Project | Use |
|---|---|
| [amrex-tutorials](https://github.com/AMReX-Codes/amrex-tutorials) | `EB/Poisson` is close to this problem. `CustomLinOp` shows how to write a solver step |
| [amrexplorer](https://github.com/AMReX-Codes/amrexplorer) | Desktop viewer for refined-grid results |
| [pyamrex](https://github.com/AMReX-Codes/pyamrex) | Could pass grid data to the Python figures. It has no multigrid binding |

## Not tested

- The 2D build of AMReX, or any airfoil (since done, see below)
- A wake that does not lie on a grid plane, or circulation that varies along the span
- Flow through the wall, which the boundary-layer coupling needs
- Compressible flow
- Geometry from an STL file (since done, [with our own reader](wing-cut-cells.md#step-3-a-wing-from-a-surface-mesh)) or a spline
- More than eight processes, Linux, or a GPU

## What came next

[The refined grid](https://github.com/khalilsb/Telltale/issues/15) now runs in 2D with this
library. It needed neither the fade nor our own solver step. A smooth vortex sheet inside
the airfoil carries the whole jump and is known exactly, so AMReX solves only a continuous remainder.
[Chapter 3](../theory/03-lift.md#refined-region) derives it and compares lift with uniform grids.

A wing needs the same idea in 3D: a known flow whose vortex sheet has the circulation of each
span position. [The first trial of that](wing-cut-cells.md) works on a straight wing, on wings with sweep, twist and dihedral, and on wings read from a surface mesh. The fade remains the fallback.

To repeat this trial, see the
[prototype's README](https://github.com/khalilsb/Telltale/blob/main/prototypes/amrex-sphere/README.md).
