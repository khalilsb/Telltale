# 8. Viscous coupling

The outer flow sets the edge speed, the boundary layer displaces the outer flow, and the
two must agree. The solver iterates between them until they do.

```mermaid
sequenceDiagram
    participant D as Python driver
    participant O as Outer flow (C++)
    participant B as Layers and wake (C++)
    loop until three consecutive passes
        D->>O: wall and wake normal speeds
        O->>B: edge speed on body and wake
        B->>D: thicknesses and mass defect
        D->>D: target speeds, residual, Anderson mixing
    end
```

## Displacement as wall blowing

A boundary layer carries less mass than an inviscid stream in the same space. The outer
flow sees the same effect if the wall blows fluid outward at

$$
\rho\,u_n=\frac{dm}{ds},\qquad m=\rho U_e\delta^{\ast} .
$$

This avoids moving the wall, so the grid and cut cells stay fixed during the iteration.

The solver uses the integrated form. For a wall piece from $s_i$ to $s_{i+1}$,

$$
\rho\,u_n\,(s_{i+1}-s_i)=m_{i+1}-m_i .
$$

Each piece belongs to one panel and one cell. The sum over the body therefore equals the
mass defect entering the wake, to $10^{-12}$ on any grid.

![Mass defect and wall-normal speed](../figures/attached-wall-flux.png)

## Fixed point and residual

Let $x$ hold the normal speeds applied to the body panels and wake intervals. One pass
through the outer flow and layers returns target speeds $G(x)$. A solution satisfies

$$
r(x)=G(x)-x=0 .
$$

Plain relaxation, $x\leftarrow x+\tfrac12r$, is stable on some grid placements and not on
others. Near the trailing edge the layer responds strongly to small changes in edge speed.

## Anderson mixing

Anderson mixing uses up to 16 earlier iterates. It finds the affine combination of
residuals with the smallest norm,

$$
\min_{\beta}\left\|\sum_j\beta_j\,r_j\right\|,\qquad\sum_j\beta_j=1 ,
$$

and applies the same weights to the relaxed iterates:

$$
x_{\text{new}}=\sum_j\beta_j\left(x_j+\tfrac12r_j\right) .
$$

Every pass still runs the full outer flow and layers, so mixing affects the path and not
the solution.

![Residual histories with and without mixing](../figures/transition-feedback.png)

## When is it converged?

All of these must hold for three updates in a row:

| Quantity | Limit |
|---|---:|
| Largest body residual over $U_\infty$ | $10^{-4}$ |
| Largest wake residual over $U_\infty$ | $10^{-4}$ |
| Change in lift coefficient | $10^{-5}$ |
| Movement of either layer's end point | $0.001c$ |
| Wake height correction, if aligned | $10^{-6}c$ |

Residuals are measured before any filtering. A run that passes only after filtering is
reported as `filtered_only`. An optional conservative filter spreads $u_n$ over a chosen
width, but the recommended settings do not use it.

## Closing the drag balance

Profile drag can be measured in two ways. On the surface it is pressure plus friction:

$$
C_{D,\text{surface}}=C_{D,p}+\frac{1}{U_\infty^2A_{\text{ref}}}\int C_f\,U_e^2\,\cos\beta\,ds ,
$$

with $\beta$ the angle between the wall and the freestream. In the wake it is the
momentum deficit of chapter 7.

![Surface drag against wake drag, and convergence for three fits](../figures/drag-budget.png)

| Wall fit | Placement | Pressure | Friction | Surface total | Wake | Difference |
|---|---|---:|---:|---:|---:|---:|
| Quadratic | centered | 0.00583 | 0.00673 | 0.01255 | 0.00784 | +60.1% |
| Quadratic | shifted | 0.00592 | 0.00673 | 0.01264 | 0.00784 | +61.2% |
| Constrained cubic | centered | 0.00008 | 0.00671 | 0.00679 | 0.00785 | −13.5% |
| Constrained cubic | shifted | 0.00021 | 0.00671 | 0.00692 | 0.00785 | −11.8% |
| Square root | centered | 0.00088 | 0.00671 | 0.00759 | 0.00785 | −3.3% |
| Square root | shifted | 0.00095 | 0.00671 | 0.00766 | 0.00785 | −2.4% |

With the square-root fit the two agree to about 3%. The older fits could not show this,
because their pressure error was as large as the pressure drag itself.

Two cautions apply. The surface and wake values share one boundary-layer solution, so the
agreement tests the pressure recovery and the coupling, **not the turbulence model**. The
remaining 3% has not been explained. The inviscid solution still has about 0.0001 of false
pressure drag, and removing it would widen the gap to about 4.5%.

## Sensitivity

![Sensitivity of loads to numerical settings](../figures/coupling-sensitivity.png)

With the quadratic fit, changing station spacing, domain size, wake length or tolerance
moved wake drag by less than $10^{-6}$. This study has not been repeated with the new fit.

## Code and checks

| Part | Location |
|---|---|
| Conservative transfer, smoothing | `src/transpiration.cpp`, `python/aeroflow/coupling.py` |
| Splitting the wall by cell | `python/aeroflow/wall_transfer.py` |
| Iteration and mixing | `verification/joukowski/attached_feedback.py` |
| Drag balance | `verification/joukowski/drag_budget.py` |
| One-dimensional channel with a known answer | `verification/attached/channel.py` |

Source for the mixing method: [Walker and Ni, Anderson acceleration for fixed-point iterations](https://epubs.siam.org/doi/10.1137/10078356X).
