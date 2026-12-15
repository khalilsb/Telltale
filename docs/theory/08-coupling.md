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

The surface and wake values share one boundary-layer solution, so the agreement tests the
pressure recovery and the coupling, **not the turbulence model**.

### Where the last 3% goes

The momentum integral equation links the two routes. Along each side,

$$
\frac{d}{ds}\left(U_e^2\theta\right)=\frac{C_f}{2}U_e^2-\delta^{\ast}U_e\frac{dU_e}{ds},
$$

and along the wake the same holds with $C_f=0$. Integrating from the stagnation point to the end
of the wake and adding the Squire–Young step to infinity gives

$$
C_{D,\text{wake}}=\underbrace{\oint\frac{C_f}{2}U_e^2\,ds}_{\text{friction along the wall}}
+\underbrace{\left(-\oint\delta^{\ast}U_e\,dU_e-\int_{\text{wake}}\delta^{\ast}U_e\,dU_e+\Delta_{\text{SY}}\right)}_{\text{form drag felt by the layer}}
+\,R ,
$$

in units of $\tfrac12\rho U_\infty^2A_{\text{ref}}$, where $R$ is what the discrete marches leave over. The surface
route has friction projected on the stream, $\cos\beta$ inside the integral, and the outer flow's
pressure drag. Subtracting gives every part of the difference, each measured separately:

| Grid | Placement | Difference | False inviscid pressure drag | Friction not along the stream | Outer pressure below form drag | Residuals |
|---|---|---:|---:|---:|---:|---:|
| 240² | centered | −2.2% | +1.75 | −1.56 | −1.96 | +0.04 |
| 240² | shifted | +0.3% | +3.70 | −1.55 | −1.97 | +0.04 |
| 320² | centered | −3.3% | +0.96 | −1.56 | −2.01 | +0.03 |
| 320² | shifted | −2.4% | +1.54 | −1.55 | −1.92 | +0.04 |
| 400² | centered | −3.7% | +0.48 | −1.56 | −1.86 | +0.04 |
| 400² | shifted | −2.5% | +1.53 | −1.55 | −1.95 | +0.04 |

Parts are drag coefficients × 10⁴, against a wake drag of 0.00785.

![The difference in parts on three grids, and where the projection builds up](../figures/drag-gap.png)

- **False inviscid pressure drag** is the only part that depends on the grid. It is the error of
  [chapter 5](05-leading-edge.md), and it is why the total moves between +0.3% and −3.7%.
- **Friction not along the stream** is a property of the boundary-layer equations. They carry all
  friction along the wall into the momentum deficit, while drag counts only its part along the
  stream. Two thirds of it builds up in the first 2% of chord, where the wall is steep and laminar
  friction is high. In real flow a pressure force turns that deficit round the curved nose. That
  force is a curvature term, left out of first-order thin-layer theory and therefore of the outer
  flow. The part is the same on every grid: −1.56 × 10⁻⁴, 2.0% of the drag.
- **Outer pressure below form drag**: the outer flow's pressure drag, without its false part, is
  1.9 to 2.0 × 10⁻⁴ lower than the form drag the layer feels. This part does not change with the grid,
  the grid position, the domain size or the station spacing, and halving the wake changes it by
  7%. It is a modelling difference, not a numerical error, and its cause is still open
  ([issue #24](https://github.com/khalilsb/Telltale/issues/24)).
- **Residuals** of the boundary-layer and wake marches are below 4 × 10⁻⁶.

Without the false pressure drag the two routes differ by a steady −3.5 × 10⁻⁴, or −4.4%. The
wake route is the one that includes all friction, so it is the higher estimate of drag.

## Sensitivity

![Sensitivity of loads to numerical settings](../figures/coupling-sensitivity.png)

Station spacing, domain size, wake length and the coupling tolerance were each changed on
their own, on both grid positions and for both wall fits. The largest changes:

| Change | Lift | Pressure drag | Wake drag at $0.25c$ |
|---|---:|---:|---:|
| Boundary-layer stations: every second one | $1.2\times10^{-6}$ | $5\times10^{-7}$ | $3\times10^{-7}$ |
| Domain 25% wider | $3.4\times10^{-5}$ | $5\times10^{-7}$ | $7\times10^{-7}$ |
| Coupling tolerance $10^{-4}\to10^{-6}$ | $2\times10^{-7}$ | $5\times10^{-8}$ | $6\times10^{-8}$ |
| Wake $0.5c\to0.25c$ long | $5\times10^{-6}$ | $1.0\times10^{-5}$ | $1.2\times10^{-7}$ |

These are the larger of the two fits. With the square-root fit, every change moves wake drag by
less than $10^{-6}$, about 0.01% of its value. That is at least 250 times smaller than the remaining
difference between surface and wake drag, so these settings do not explain it.

## From 0° to 5°

![Lift loss, drag and updates from 0° to 5°](../figures/incidence.png)

The runs above are all at 1°. Here, the same coupled model runs from 0° to 5° in 1° steps, on
both grid positions at 320². It uses the square-root nose fit, transported shear on the body and
in the wake, and a wake that follows the local flow. At 5° that wake rises 0.018 chords over its
0.5 chords of length, about two cells at 320².

With the trip 5% of the chord from stagnation, every run converges:

| Incidence | Lift lost to the layer | Wake drag at $0.25c$, × 10⁴ | Updates, centered / shifted |
|---:|---:|---:|---:|
| 0° | — | 82.5 | 8 / 18 |
| 1° | 1.8% | 82.8 | 10 / 19 |
| 2° | 1.9% | 83.8 | 11 / 19 |
| 3° | 1.9% | 85.4 | 11 / 20 |
| 4° | 2.0% | 87.7 | 11 / 21 |
| 5° | 2.1% | 90.8 | 12 / 30 |

The two grid positions agree on wake drag to within 0.004% at every angle. Their lift differs by
at most $1.7\times10^{-4}$, at 0°. Most of that is already in the inviscid solution on the shifted
grid, which gives $-2.8\times10^{-4}$ at 0°. The displacement of the layer takes about 2% off the
inviscid lift. The loss grows slowly with incidence, as the upper layer thickens.

With the trip at 10%, the runs from 0° to 4° converge, with drag about 5% lower than with the
5% trip. At 5° the one-way solve already stops, with:

```text
upper side, 0.157 chords from stagnation: laminar separation during transition
```

The laminar layer between the trip and the end of transition cannot hold the pressure rise there.
Coupling cannot help when the first solve has failed, so the run stops before any update and says
where. Moving the trip forward is the fix, as the 5% runs show.

At 1° and the 10% trip, these runs repeat the drag-balance runs above with the wake following the
flow. Lift changes by $3\times10^{-5}$ and wake drag by $10^{-8}$, as the
[aligned-wake study](../../verification/joukowski/README.md#streamline-aligned-viscous-wake) found.

## Code and checks

| Part | Location |
|---|---|
| Conservative transfer, smoothing | `src/transpiration.cpp`, `python/aeroflow/coupling.py` |
| Splitting the wall by cell | `python/aeroflow/wall_transfer.py` |
| Iteration and mixing | `verification/joukowski/attached_feedback.py` |
| Drag balance | `verification/joukowski/drag_budget.py`, `verification/joukowski/drag_gap.py` |
| Incidence sweep | `verification/joukowski/incidence.py` |
| One-dimensional channel with a known answer | `verification/attached/channel.py` |

Source for the mixing method: [Walker and Ni, Anderson acceleration for fixed-point iterations](https://epubs.siam.org/doi/10.1137/10078356X).
