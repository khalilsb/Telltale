# 12. Profile drag of a wing: boundary-layer strips

The lattice of [chapter 11](11-finite-wings.md) has no thickness and no viscosity, so its drag
is induced drag only. This chapter adds the profile drag. Each strip of the lattice is
treated as a two-dimensional airfoil that carries the strip's lift. The boundary layers of
[chapter 6](06-boundary-layers.md) are marched on both sides of it, and the momentum they
lose gives the drag of [chapter 7](07-viscous-wake.md).

```mermaid
flowchart LR
    A["Lattice:<br/>circulation of<br/>each strip"] --> B["Section lift<br/>coefficient"]
    B --> C["Panel method:<br/>thick section at<br/>that lift"]
    C --> D["Edge speed,<br/>upper and lower"]
    D --> E["Laminar layer,<br/>transition,<br/>turbulent layer"]
    E --> F["Momentum defect<br/>near the trailing edge"]
    F --> G["Profile drag<br/>of the strip"]
    G --> H["Sum over<br/>the span"]
    E -. "separates" .-> X["Strip reported<br/>as failed"]
```

The coupling is one-way. The layers do not change the lift, the induced drag or the pressure.
They therefore do not explain or repair the lattice's excess lift on the semispan wing of
[chapter 10](10-validation.md#the-naca-0012-semispan-wing).

## Edge speed of a strip

A lattice without thickness gives the pressure *difference* across the wing, not the speed on
each side, and a boundary layer needs the speed. The strip takes it from a two-dimensional
flow with the same circulation. A strip of circulation $\Gamma$ and chord $c$ has the section
lift coefficient

$$
c_l=\frac{2\,\Gamma}{U_\infty\,c},
$$

and the section's angle of attack $\alpha_{2D}$ is chosen to give that $c_l$. Matching the lift
and not the angle matters: the strip's own incidence includes a downwash that a
two-dimensional flow does not have. `section_alpha` in the result is $\alpha_{2D}$.

The section is a NACA four-digit section with the lattice's mean line and the given
thickness. Its flow comes from a panel method with a vortex sheet on the wall, linear along
each of 400 panels. The stream function is the same at every node:

$$
\psi(z_i)=U_\infty\,(y_i\cos\alpha-x_i\sin\alpha)
 +\frac{1}{2\pi}\sum_k\int_k\gamma(s)\,\ln|z_i-z(s)|\,ds=\psi_0 .
$$

The flow inside the body is then at rest, and the wall speed is the sheet strength $\gamma$
itself. Two conditions close the system: equal speeds on both sides of the trailing edge
(Kutta), and no velocity at a point just inside it. The equations are linear in
$(\cos\alpha,\sin\alpha)$, so two solves give every angle, and

$$
c_l(\alpha)=A\cos\alpha+B\sin\alpha
\quad\Rightarrow\quad
\alpha_{2D}=\arcsin\frac{c_l}{\sqrt{A^2+B^2}}-\arctan\frac{A}{B} .
$$

One section therefore serves every strip.

## The layers and the drag

Each side is marched from the stagnation point with the methods of chapter 6, in units of the
strip's chord and at its own Reynolds number

$$
Re_c=Re\,\frac{c}{\bar c},
$$

where $Re$ is based on the mean chord $\bar c=S/b$. Transition is where the envelope method
predicts it, at a trip if that comes first, or at laminar separation. The last case is the
default here, because an untripped wing at moderate Reynolds number meets it on many strips.
It is flagged, since the code has no model of the bubble.

The march stops at $x/c=0.98$. The trailing edge has a finite angle, so the inviscid speed
falls to zero there, and every turbulent layer tried here but one separated within the last 0.5%
of the chord. A real layer smooths that fall away. The two layers are joined at the stopping point, and the
Squire–Young formula of chapter 7 carries them to the far wake:

$$
c_{d_p}=\frac{2\,\theta}{c}\left(\frac{U_e}{U_\infty}\right)^{(H+5)/2}.
$$

The station is a choice, and its effect is measured [below](#resolution). The wing's
profile drag is the sum over strips of chord $c_j$ and width $w_j$, the width measured along
the surface in the $y$–$z$ plane:

$$
C_{D_p}=\frac1S\sum_j c_{d_p,j}\,c_j\,w_j,\qquad C_D=C_{D_i}+C_{D_p}.
$$

Squire–Young already contains the pressure drag and the friction, so nothing else is added.

![Transition on the planform, section lift and profile drag along the span](../figures/wing-strips.png)

The wing is the cranked wing of chapter 11 with a NACA 3412 section, at 4° and a Reynolds
number of 3 million on the mean chord. On the left, the left half shows the lower side and
the right half the upper side. Towards the tip the washout and the downwash take lift off the
strips. The suction peak on the upper side fades, so the onset there moves back, while on the
lower side it moves forward. Tripping both sides at 0.05c raises the section drag by 40% to 60%.

![Edge speed and momentum thickness of one strip, and the drag polar](../figures/wing-profile-drag.png)

### The break at the top of the mean line

The small break in the edge speed at $x/c=0.4$ belongs to the section. A four-digit mean line
has a jump in curvature at its highest point, and in inviscid flow that makes the speed gradient
infinite there, though only logarithmically. On the upper side of the strips from $y=1.7$ to 2.8
the laminar layer reaches that point, separates on it, and is switched to turbulent. Further out
it gets past, and the onset jumps back to 0.5c.

More panels do not settle this. They resolve a steeper gradient, so more strips separate there:
none of the 20 on each side with 100 section panels, 8 with 400 and 10 with 1,600. A strip that
changes sides moves by up to 11% in drag, and the wing by 0.8% over that range. A real layer has
a thickness and does not feel a gradient that short. A trip ahead of the point, or a section
without camber, avoids the question.

## When a strip cannot be trusted

A strip is two-dimensional, and a wing is not. The code marks the strips where that is in
doubt. The limits are judgements, not derived values.

| Flag | Condition | Why |
|---|---|---|
| `tip` | Within 0.1 mean chords of the tip | The flow goes around the tip. In chapter 10 the lattice's load there is a third to a half too low |
| `spanwise_flow` | Half the shed vorticity, $\tfrac12\lvert d\Gamma/dy\rvert$, above $0.1\,U_\infty$ | The trailing sheet drives the two sides in opposite spanwise directions at this speed, so the wall flow turns by 6° or more |
| `sweep` | Quarter-chord line swept more than 20° | Crossflow instability and the spanwise layer of a swept wing are not modelled |
| `root`, `kink` | Within half a local chord of a place where the quarter-chord line turns by more than 5°, at $y=0$ or elsewhere | The isobars do not follow the sections there |
| `laminar_separation` | The layer separated before it was amplified enough, on either side | Transition is placed at separation, without a bubble |
| `laminar_to_drag_station` | No transition before $x/c=0.98$ on either side | The wake formula then starts from a layer that has only just been switched to turbulent |

The first five mark the geometry and the load (`tip`, `root`, `kink`, `sweep`,
`spanwise_flow`), and `doubtful_area_fraction` is the share of the area they cover. A flagged
strip still counts in the total.

**Reversed flow** is different: a layer that separates cannot be marched past the point of
separation. That strip has no drag. It reports the side, the x/c and the reason instead.
When any strip fails, `profile_drag` and `total_drag` are `null`. The sum over the strips that
did march is given separately, with the share of the area it covers, so that a partial sum
cannot be mistaken for a total.

## Checks

`verification/wing/strips.py` runs as the CTest `wing-strips`.

| Check | Result | Limit |
|---|---|---|
| Edge speed of every strip against the independent panel method in `aeroflow.panel`, cranked wing | $3\times10^{-10}$ | $10^{-9}$ |
| Strip lift against the section's own circulation | $3\times10^{-11}$ | $10^{-9}$ |
| Strip drag against the same layers replayed from the independent edge speeds, with the Squire–Young sum written again in Python | $3\times10^{-10}$ relative | $10^{-7}$ |
| Rectangular wing without lift against one section | $4\times10^{-16}$ | $10^{-12}$ |
| Elliptic wing of aspect ratio 20 at 4°, against the section drag at the wing's $C_L$ and local Reynolds number, integrated over the ellipse | $-6\times10^{-5}$ | $2\times10^{-3}$ |

The replay uses the same march as `aero-wing`, so it checks how the strips are put together
and not the layer equations. Those have their own checks in chapter 6.

The rectangular wing at 16° shows a failure. Inboard strips with $c_l\ge1.25$ separate on the
upper side near $x/c=0.97$. The strips up to $c_l=1.17$ march, and they cover 39% of the area.
No total is given.

### Resolution

Change in the profile drag of the cranked wing at 4°:

| Change | Tripped at 0.05c | Free transition |
|---|---:|---:|
| 400 section panels instead of 800 | +0.004% | −0.28% |
| 40 strips instead of 160 | +0.01% | +0.03% |
| Drag taken at $x/c=0.95$ instead of 0.98 | −2.6% | −3.3% |
| Drag taken at $x/c=0.99$ instead of 0.98 | +0.9% | +1.2% |

With free transition the change with panels does not shrink steadily, because of the
[break in the mean line](#the-break-at-the-top-of-the-mean-line). Otherwise the lattice and the
panels are not what limits the answer. The drag station is worth about 1%
either way near the trailing edge, and the physics left out is worth more.

### Section drag against measurements

![Section drag of a strip against Ladson's measurements](../figures/strip-section-drag.png)

This is one strip's section, a NACA 0012 at a Reynolds number of 6 million tripped at 0.05c,
at the lift Ladson measured. Over his 23 points up to 8.3° the drag is 3.0% low on average, with
errors from −8.0% to +1.5%. The same points were compared with the cut-cell solver in
[chapter 10](10-validation.md), so this is not a blind test. That comparison was at the
measured *angle*, where the inviscid lift is 6% to 17% too high, and six of its points stopped.
Here the lift is matched, as it is on a wing, and no point stops.

## What this does not show

- Agreement with a measured wing. The semispan wing of chapter 10 has pressures but no
  measured drag. No profile drag of a finite wing has been compared yet.
- Any effect of the layers on the lift. That needs the two-way coupling of
  [chapter 8](08-coupling.md), strip by strip.
- Crossflow, so nothing about transition on swept wings.
- Sideslip. `aero-wing` refuses a boundary layer with `beta` other than zero.
- Transition near 0.4c on a cambered four-digit section, as explained above.
- Stall. A failed strip says where the attached model ends. It does not give the lift or drag
  beyond it.
- Sections other than the NACA four-digit family, or a thickness that varies along the span.

## Code and checks

| Part | Location |
|---|---|
| Section panel method | `aero::SectionFlow`, `aero::naca_section` in `src/section.cpp` |
| Strips, flags, sum | `aero::march_strips` in `src/wing_layer.cpp` |
| Command and case file | `apps/aero_wing.cpp`, `schemas/wing.schema.json`, [Finite wings](../guide/wing.md#profile-drag) |
| Checks and figures | `verification/wing/strips.py`, `tests/python/test_wing.py` |
