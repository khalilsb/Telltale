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

| Option | What it adds | Use it for |
|---|---|---|
| `original` | Curved quadratic fit, plain weights | Reproducing early results |
| `tapered` | Smooth weights | Comparison only |
| `tapered_shared_nose` | Both nose sides share cells upstream of the nose | Reproducing the coupled studies |
| `cubic_nose` | Cubic term in the first 10% of chord | Comparison only |
| `constrained_cubic_nose` | Cubic term without the mixed term | Comparison only |
| **`focal_nose`** (default) | Square-root coordinate at the nose | **New work** |

The last three use `tapered_shared_nose` behind 10% chord and blend over 5–10%.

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
| Fits | `src/joukowski.cpp` (`surface_velocity`, `focal_velocity`) |
| Loads | end of `solve_joukowski` |
| Curved against flat fit on exact potentials | `verification/joukowski/reconstruction.py` |
| Force audit by chord position | `verification/joukowski/pressure_budget.py` |
