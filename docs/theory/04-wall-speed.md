# 4. Wall speed and loads

The solve gives potentials at cell centers. Pressure, forces and the boundary layer
need the speed on the wall, which lies between cells. A local least-squares fit at each
panel recovers it.

![Samples, weights and the curvature map](../figures/theory/wall-fit.png)

## Local harmonic fit

At a panel midpoint, let $t$ and $n$ be distances along the tangent and the outward
normal, divided by $h$. The fit uses functions that satisfy Laplace's equation exactly:

$$
\phi(t,n)\approx h\,u_n\,n+a_0+a_1t+a_2\left(t^2-n^2\right)+a_3\,tn .
$$

The first term imposes the known normal speed. Minimizing

$$
\sum_i W_i\left[\phi(t_i,n_i)-\phi_i\right]^2
$$

over the cells in reach gives the coefficients, and the wall speed is $u_t=a_1/h$.

Samples lie within $3.5h$ on the fluid side. Points beyond the opposite side of the
airfoil are excluded, because the wake cut separates their potentials.

## Smooth weights

With plain weights $1/(1+r^2)$, where $r$ is distance over $h$, a cell enters or leaves
the stencil abruptly from one panel to the next. That puts small steps in the edge speed,
and boundary layers respond strongly to its gradient. Two tapers remove the steps:

$$
W=\frac{S(3.5-r)\,S(2n)}{1+r^2} .
$$

## Wall curvature

A straight-wall basis is poor where the wall bends within a few cells. The map

$$
\frac{z-z_p}{hN}=\omega+\frac{\kappa h}{2}\,\omega^2
$$

bends the straight line $\mathrm{Re}\,\omega=0$ into a parabola with the panel's
curvature $\kappa$. Here $z_p$ is the panel midpoint. Harmonic functions stay harmonic
under the map, and its slope at the panel is one, so $u_t=a_1/h$ still holds. $\kappa$
comes from the turning angle between neighboring panels.

This is accurate where the radius of curvature is many cells. At the nose it is about
two, which is the subject of [chapter 5](05-leading-edge.md).

## Available fits

Set `solver.wall_velocity_fit` in the case file, or leave it out for the default. The
verification cases name an older fit so that earlier results stay reproducible.

To compare fits, list more of them in `solver.extra_wall_velocity_fits`. One solve then
writes the wall speed of each as a column `tangential_speed_<fit>` of `surface.csv`. A fit
enters only after the solve, in how the speed is read from the potential, so each column is
the speed a solve with that fit gives, bit for bit. The circulation, the loads and the
boundary layer are those of `wall_velocity_fit`.

| Option | What it adds | Use it for |
|---|---|---|
| `original` | Curved quadratic fit, plain weights | Reproducing early results |
| `tapered` | Smooth weights | Comparison only |
| `tapered_shared_nose` | Both nose sides share cells upstream of the nose | Reproducing the coupled studies |
| `cubic_nose` | Cubic term in the first 10% of chord | Comparison only |
| `constrained_cubic_nose` | Cubic term without the mixed term | Comparison only |
| **`focal_nose`** (default) | Square-root coordinate at the nose | **New work** |
| `focal_edges` | The same, and the opened corner at a trailing edge of finite angle | Coupled runs on `airfoil_points` |

The last four use `tapered_shared_nose` behind 10% chord and blend over 5–10%.

## At a trailing edge of finite angle

The local fit assumes that the speed is smooth over its $3.5h$. At a trailing edge with a finite
angle it is not. The exact speed falls to zero like $r^{2k-1}$, which is $r^{0.05}$ for a 16° edge
([chapter 3](03-lift.md#kutta-condition-at-a-finite-angle)). The fit also assumes one blowing speed
over its reach, while the blowing of a coupled run changes from panel to panel there.

`focal_edges` uses the coordinate $\zeta$ in which the corner is a straight wall:

$$
\phi-\phi_s=c_0+\mathrm{Re}\sum_{m=2}^{4}c_m\zeta^m .
$$

- $\phi_s$ is the potential of the wall and wake sources, without its singular part.
- The power $m=1$ is left out, because the Kutta condition removes it.
- The $c_m$ are complex. The fit also asks for zero normal speed on every panel in reach, so the walls
  need not be straight.

The wall speed is the slope of the sum along the panel, plus the mean speed of $\phi_s$ over the
panel. It is used within $3h$ of the edge and fades out by $6h$.

| Largest error in wall speed, last 5% of chord, 16° edge | 160² | 320² |
|---|---:|---:|
| `focal_nose`, no sources | 0.083 | 0.053 |
| `focal_nose`, wall and wake sources | 0.052 | 0.032 |
| `focal_edges`, no sources | 0.010 | 0.010 |
| `focal_edges`, wall and wake sources | 0.010 | 0.010 |

The speeds are over the free stream, the panels are 0.4% of each side at the edge, and each entry is the largest over
three grid positions and two sections. The remaining 0.010 is on the panel at the edge. The exact
value there is the mean over the panel, and the speed in the middle of that panel is about 1% higher.

`focal_edges` is not the default, because it changes what a one-way run does. The correct speed falls
so steeply at the edge that a one-way turbulent layer on NACA 0012 separates there. With panels of
0.004 at the edge that happens from 2°, and with the default panels, which are much shorter there, already at 0°. With
`focal_nose` the same runs reach the trailing edge, because the fit smooths the fall away. The
one-way results for NACA 0012 in these chapters use `focal_nose`, and the flow at the last 2% of chord in them is
that of the fit. [Coupling](08-coupling.md#a-trailing-edge-of-finite-angle) removes the steep fall.

## Pressure and loads

Bernoulli's equation includes both speed components,

$$
C_p=1-\frac{u_t^2+u_n^2}{U_\infty^2} ,
$$

and the force sums pressure over the panels,

$$
\mathbf F=-\tfrac12\rho U_\infty^2\sum_p C_{p,p}\,\mathbf n_p\,\ell_p .
$$

Lift and drag are its components across and along the freestream. In two-dimensional
inviscid flow the exact drag is zero, so any computed value is error. This makes it a
sensitive test: drag is a small difference between a large suction force pulling the
nose forward and pressure pushing the body back.

![Accumulated pressure drag from nose to tail](../figures/pressure-budget.png)

The first 5% of chord produces 97% of the drag error with the quadratic fit.

## Flow field

Cell velocities come from the same links as the mass balance, averaged by open length:

![Speed and pressure around the airfoil](../figures/airfoil-flow.png)

## Code and checks

| Part | Location |
|---|---|
| Fits | `src/airfoil.cpp` (`surface_velocity`, `focal_velocity`, `trailing_velocity`) |
| Speed at a finite edge, with sources | `verification/airfoil/edge_sources.py` |
| Loads | end of `solve_airfoil` |
| Curved against flat fit on exact potentials | `verification/joukowski/reconstruction.py` |
| Force audit by chord position | `verification/joukowski/pressure_budget.py` |
