# Choosing the refined grid and solver

**Status: recommended, waiting for the maintainer's decision.** Tested in December 2026 with
AMReX 26.12 ([issue #19](https://github.com/khalilsb/Telltale/issues/19)).

The refined grid and the finite wing need three things Telltale does not have: grids of
different cell size that exchange mass exactly, a solver whose cost does not grow with the
grid, and parallel runs. [AMReX](https://amrex-codes.github.io/) is a C++ library that offers
all three. This page records what it did on problems with known answers.

## Recommendation

**Build the refined grid on AMReX. Keep the wake, the Kutta condition and the boundary layers
as Telltale code. Do not rewrite in Rust.**

Three conditions come with it:

1. The wake's jump in potential must be faded out before it reaches a refined boundary.
2. The refined region must contain the whole body.
3. A sharp trailing edge must lie on a grid plane, as it already must in Telltale.

The third condition is the largest open risk for a wing with twist, sweep or dihedral.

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
| Can a wake cross the refined boundary? | Not directly. Yes, once the jump is faded out |
| Can it hold a thin trailing edge? | Yes on a grid plane. No elsewhere |
| Does it build on Windows? | Yes with MPI. Not with OpenMP |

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
written for this trial. Given the exact potential, the same fit still has errors 61–80% as
large, so the fit is the first thing to improve.

### Mass across the refined boundary

The test replaces the coarse flux on the refined boundary by the sum of the fine fluxes, then
balances every coarse cell outside. The largest imbalance is $1.1\times10^{-11}$, where the
flow through the box is 4.

AMReX's `getFluxes` does not make that replacement. Its coarse and fine values differ by up
to $6\times10^{-4}$ per unit area on the coarsest grid. Telltale must average the fine fluxes
down itself before it reports a mass balance.

When the **body** crosses the refined boundary, conservation is lost. A larger sphere left a
net outflow of $2\times10^{-4}$, and one grid could not be built.

### The wake jump

A lifting wake is a surface where the potential jumps by the circulation $\Gamma$. AMReX has
no such condition, but the jump can be moved to the right-hand side. For a face between
cells $k-1$ and $k$ on the wake,

$$
F = -\frac{\phi_k-\phi_{k-1}+\Gamma}{h}.
$$

The test is circulation around a cylinder, $\phi=\Gamma\theta/2\pi$, with the jump on the
half plane $z=0$, $x>0$.

| Finest cell / radius | One grid level | Crosses the refined boundary | Faded out first |
|---|---|---|---|
| 1/4 | 0.018% | | |
| 1/8 | 0.0069% | 1.61% | 3.98% |
| 1/16 | 0.0012% | 1.61% | 1.12% |
| 1/32 | | 1.61% | 0.24% |

*Largest error in potential, as a percentage of $\Gamma$.*

On one level the method is second order. With two levels the error stops falling. It sits in
the last fine cell before the refined boundary, next to the wake. AMReX fills the cells
beyond that boundary by interpolating coarse values, and the interpolation reaches across the
jump. Mass still balances, so a mass check alone would miss this.

**Fading the jump fixes it without changing AMReX.** Solve for

$$
\psi = \phi-\Gamma\,w(x)\,H(-z),
$$

where $H$ is 1 below the wake and 0 above it, and $w$ rises smoothly from 0 to 1 inside the
refined region. The jump in $\psi$ is $\Gamma(1-w)$, which is zero at the refined boundary.
In exchange, the cells below the wake gain a smooth source $\Gamma w''(x)$. Writing it as a
difference of $w'$ on the cell faces makes it sum to zero exactly.

The fade is too sharp for the coarse cells on the first grid, so it starts worse. A wider
fade should help. For a wing, $\Gamma$ also varies along the span and adds a second source
term, which has not been tested.

### Thin trailing edges

AMReX finds the body by asking which grid points lie inside it. A piece of the body that
passes between grid points disappears, and a cell with fluid on both sides of the body is not
allowed. The table shows a wedge whose surfaces each slope by 0.1. NACA 0012 closes
at about 0.14.

| Distance from a grid plane | One level | Two levels | Two levels, coarse geometry built separately |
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
a 16-core laptop that mixes fast and slow cores.

| Processes | 0.5 million cells | 4.2 million cells | Memory, 4.2 million cells |
|---|---|---|---|
| 1 | 1.03 s | 6.8 s | 1.9 GB |
| 2 | 0.58 s | 4.2 s | 2.0 GB |
| 4 | 0.38 s | 2.7 s | 2.0 GB |
| 8 | 0.39 s | 2.4 s | 2.1 GB |

Results are the same on any number of processes. The gain levels off after four.

Telltale's conjugate-gradient solver takes 84 iterations on a 64² cylinder and 1,075 on
1,024². The second run takes 53 s for one million cells in 2D.

## Options considered

| Option | For | Against |
|---|---|---|
| **AMReX** | Everything measured above | Large dependency. The wake needs the fade |
| AMReX grids with our own solver step | Full control of the wake at the refined boundary | Rewrites the part that worked best. Needed only if the fade fails for a wing |
| Our own grid and multigrid | No new dependency | Must rebuild and verify what AMReX already does, then add parallel runs |
| hypre or PETSc | Strong solvers | Solvers only. The grids and cut cells would still be ours. Not tested |
| Kratos | Already has a potential-flow module | Uses unstructured meshes. Not tested |

The [implementation plan](../implementation_plan.md) asks for a comparison with Kratos before
the refined grid. **That comparison has not been made.** Accepting this recommendation means
dropping it.

### Why not Rust

The slow part is the method, not the language. Telltale needs 1,075 iterations where
multigrid needs 7, and a Rust version of the same method would still need 1,075. AMReX is
C++, so a Rust code would have to call it through a C layer or replace it. Revisit this only
if AMReX is rejected.

## What it costs

- **Build time.** One Windows build from source took more than an hour and a half, mostly on
  node-based solvers that Telltale does not need. CI today takes eight minutes in total, so
  it would need a stored build. Build time on Linux was not measured.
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

- The 2D build of AMReX, or any airfoil
- A wake that does not lie on a grid plane, or circulation that varies along the span
- Flow through the wall, which the boundary-layer coupling needs
- Compressible flow
- Geometry from an STL file or a spline
- More than eight processes, Linux, or a GPU

## If accepted

Start [the refined grid](https://github.com/khalilsb/Telltale/issues/15) with the 2D build of
AMReX and repeat a Telltale airfoil on one level. Lift and pressure should match the present
solver. Then add the refined region, with the fade, and check that lift stays within the grid
error. The present solver stays as the reference.

To repeat this trial, see the
[prototype's README](https://github.com/khalilsb/Telltale/blob/main/prototypes/amrex-sphere/README.md).
