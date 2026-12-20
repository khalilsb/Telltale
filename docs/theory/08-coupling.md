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

## A trailing edge of finite angle

The airfoil above ends in a cusp. Most airfoils end at an angle, 16° on NACA 0012, and that changes
the problem. In inviscid flow the speed falls to zero at such an edge, more and more steeply. A layer marched
through the fall thickens very fast or separates.

Real layers smooth the fall. The displacement grows along the last part of the wall and shrinks along the
wake, so the outer flow sees a body without a corner. The model has to find this balance by iteration,
and three things are needed for that:

1. **The Kutta condition must know about the sources.** Wall blowing and wake sources both end at the edge, and their flow
   there has its own singular part ([chapter 3](03-lift.md#sources-at-the-edge)).
2. **The wall speed must be right at the edge.** The fit `focal_edges` does this
   ([chapter 4](04-wall-speed.md#at-a-trailing-edge-of-finite-angle)).
3. **The first solves need a gentler speed.** Without displacement, the correct speed can make the layer separate.
   The first four solves use `focal_nose`, which smooths the fall. They do not count towards convergence, and the
   four updates after them take steps of half the usual size, because the speed at the edge changes most there.

The layer's speed at the trailing edge continues its last two stations in a straight line
([chapter 6](06-boundary-layers.md#stations)). Until issue #49 it repeated the last one, and the results below
changed when that was fixed.

![Lift loss and drag of NACA 0012, and their sensitivity](../figures/coupled-sharp-edge.png)

NACA 0012 at a Reynolds number of 6 million, trip at $x/c=0.05$, 320², mean of two grid positions:

| Incidence | Inviscid lift | Coupled lift | Lift lost | Wake drag × 10⁴ | Updates |
|---:|---:|---:|---:|---:|---:|
| 0° | −0.0004 | −0.0001 | — | 78.7 | 16 / 16 |
| 1° | 0.1205 | 0.1120 | 7.1% | 78.9 | 15 / 17 |
| 2° | 0.2414 | 0.2240 | 7.2% | 79.4 | 17 / 17 |
| 3° | 0.3621 | 0.3359 | 7.2% | 80.4 | 18 / 18 |
| 4° | 0.4828 | 0.4475 | 7.3% | 81.7 | 18 / 18 |
| 5° | 0.6033 | 0.5588 | 7.4% | 83.4 | 19 / 19 |

- **The lift hardly depends on the grid.** It moves by at most 0.0003 between positions, and by at most 0.0003 between 160² and
  320². At 160² the study stops at 4°.
- **The loss is four times that of the cusped airfoil.** The layers thicken more ahead of the 16° edge, and the
  upper one thickens more than the lower.

### What the lift loss depends on

Each row changes one setting of the 2° run at 160². The base run loses 7.34%.

| Change | Lift lost | Comment |
|---|---:|---|
| 768 panels instead of 512 | 7.35% | |
| Wake of 0.25 or 0.7 chords instead of 0.5 | 7.36% / 7.34% | |
| Box of 5 chords instead of 2.5 | 7.34% | |
| 8 starting solves instead of 4 | 7.34% | |
| Wall fit `focal_nose` throughout | 4.61% / 6.17% | The two grid positions disagree |
| Panels of 0.002 at the edge | stops | No attached solution right after the starting solves |

**The length of the panels at the edge is the one setting that matters.** A run with short panels can be
started from a finished run with longer ones (`--start-from`). Then it converges:

| Panels at the edge / length of a side | 0.006 | 0.004 | 0.003 | 0.002 | 0.0015 | 0.001 |
|---|---:|---:|---:|---:|---:|---:|
| Lift lost, 160², centered | 7.2% | 7.4% | 7.6% | 7.7% | 7.8% | 8.1% |
| Lift lost, 320², centered | 7.1% | 7.3% | 7.4% | 7.5% | 7.6% | 7.7% |

The loss still grows as the panels shrink: by 0.4 points from 0.004 to 0.001 at 320², and by 0.7 at 160². It has
not settled, so read the 7.3% as 7 to 8%. Drag moves by less than 0.03%.

With the speed at the edge held, as before issue #49, the loss grew twice as fast, from 5.9% to 7.1% at 320².
The last panel then got too little blowing and the next ones too much, in a zigzag that died out over a few
panels. Continuing the speed removes the zigzag. What remains comes from the steep fall of the wall speed
itself.

The layers explain the length that matters. At the edge their displacement thickness is 0.006 chords on the upper
side and 0.004 on the lower, so panels of 0.004 are as long as the layers are thick. Much shorter
panels resolve lengths at which a thin-layer model no longer holds, because the pressure then
changes across the layer.

### A cambered section

NACA 2412 runs with the same settings, at 320², mean of two grid positions. Its trailing edge points down, and the
direction given to the wake matters more than the grid. The bisector of the edge lies 3.8° below the chord line:

| Incidence | Lift lost, wake along the chord line | Wake along the bisector |
|---:|---:|---:|
| 0° | 11.9% | 13.6% |
| 2° | 9.8% | 10.7% |
| 4° | 9.1% | 9.8% |

Both grid positions agree to 0.1 points. Camber loads the rear of the section, where the layers are thickest, so it
loses more than NACA 0012, and most at low incidence. At 4° the first solve stops, because the upper layer separates at
the trailing edge before there is any displacement. That run starts from the converged flow at 3°, and that
one from 2°. These runs are the reference for the strips of a wing
([chapter 12](12-wing-strips.md#what-it-gives)).

### The Joukowski airfoil from points

The same driver must give the results above when the Joukowski airfoil is given as points. At 1° and 320²:

| Wall | Lift, centered / shifted | Wake drag × 10⁴ | Updates |
|---|---:|---:|---:|
| Map, `focal_nose` | 0.1175 / 0.1174 | 78.99 / 78.98 | 14 / 16 |
| Same points, `focal_nose` | 0.1174 / 0.1181 | 78.99 / 78.98 | 14 / 16 |
| 0.004 panels at the cusp, `focal_edges` | 0.1168 / 0.1170 | 79.02 / 79.02 | 8 / 8 |

Lift agrees to 0.6% and drag to 0.05%. For the same points, the difference is already in the inviscid solution, because points and
map use different fits for the Kutta condition. With panels of 0.004 at the cusp the inviscid lifts agree to 0.05% on the centered
grid, and the coupled lift is 0.6% lower there: the layer takes more off with short panels at the edge, as on NACA 0012.

### Sections turned about their trailing edge

A section whose sides cross its chord line, such as NLF(1)-0416, is solved turned about its trailing
edge. Wall and wake speeds pass into that frame unchanged, and the wake leaves along the bisector of
the edge ([chapter 3](03-lift.md#sides-that-cross-the-chord-line)). The same driver couples it:
at a Reynolds number of 6 million NLF(1)-0416 converges in 17 or 18 updates and loses 16% of its
one-way lift at 0°, and less as the Reynolds number grows
([chapter 3](03-lift.md#nlf1-0416-coupled)).

## Code and checks

| Part | Location |
|---|---|
| Conservative transfer, smoothing | `src/transpiration.cpp`, `python/aeroflow/coupling.py` |
| Splitting the wall by cell | `python/aeroflow/wall_transfer.py` |
| Iteration and mixing | `verification/joukowski/attached_feedback.py` |
| Drag balance | `verification/joukowski/drag_budget.py`, `verification/joukowski/drag_gap.py` |
| Incidence sweep | `verification/joukowski/incidence.py` |
| Sharp trailing edge, sensitivity, NACA 2412, Joukowski from points | `verification/airfoil/coupled.py`, table `coupled.csv` |
| The same coupling on the strips of a wing, with a panel method | `src/coupled_section.cpp`, [chapter 12](12-wing-strips.md#strips-that-change-the-lift) |
| NLF(1)-0416 in the turned frame | `verification/airfoil/nlf0416_coupled.py`, table `nlf0416-coupled.csv` |
| One-dimensional channel with a known answer | `verification/attached/channel.py` |

Source for the mixing method: [Walker and Ni, Anderson acceleration for fixed-point iterations](https://epubs.siam.org/doi/10.1137/10078356X).
