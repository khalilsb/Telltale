# 12. Boundary layers on a wing: strips

The lattice of [chapter 11](11-finite-wings.md) has no thickness and no viscosity, so its drag
is induced drag only. This chapter adds the profile drag. Each strip of the lattice is
treated as a two-dimensional airfoil that carries the strip's lift. The boundary layers of
[chapter 6](06-boundary-layers.md) are marched on both sides of it, and the momentum they
lose gives the drag of [chapter 7](07-viscous-wake.md). On request, the layers also take
[their share of the lift](#strips-that-change-the-lift).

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

By default the coupling is one-way: the layers do not change the lift, the induced drag or the
pressure. Everything up to [Section drag against measurements](#section-drag-against-measurements)
is about this case.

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
falls to zero there, and the turbulent layer separates just ahead of it. A real layer smooths that
fall away. How near the edge the march can go depends on the lift, as shown
[below](#where-a-strip-fails). The two layers are joined at the stopping point, and the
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
the right half the upper side. Two things change along the span. The washout and the downwash
take lift off the strips towards the tip, and the falling chord lowers their Reynolds number to a
third. On the upper side both delay transition, and the onset moves back. On the lower side they
oppose each other: the onset first moves back and then, near the tip, forward. Tripping both sides at 0.05c raises the section drag by 40% to 60%.

![Edge speed and momentum thickness of one strip, and the drag polar](../figures/wing-profile-drag.png)

### The break at the top of the mean line

The small break in the edge speed at $x/c=0.4$ belongs to the section. A four-digit mean line
has a jump in curvature at its highest point, and in inviscid flow that makes the speed gradient
infinite there, though only logarithmically. On the upper side of the strips from $y=1.7$ to 2.8
the laminar layer reaches that point, separates on it, and is switched to turbulent. Further out
it gets past, and the onset jumps back to 0.5c.

More panels do not settle this. They resolve a steeper gradient, so more strips separate there:
none of the 20 on each side with 100 section panels, 8 with 400 and 10 with 1,600. A strip that
changes sides moves by up to 12% in drag, and the wing by 0.8% over that range. A real layer has
a thickness and does not feel a gradient that short. A trip ahead of the point, or a section
without camber, avoids the question.

## When a strip cannot be trusted

A strip is two-dimensional, and a wing is not. The code marks the strips where that is in
doubt. The limits are judgements, not derived values.

| Flag | Condition | Why |
|---|---|---|
| `tip` | The strip reaches within 0.1 mean chords of the tip. The two end strips always do | The flow goes around the tip. At the one station measured this close to a tip in chapter 10, 0.035 chords from it, the lattice's load is a third to a half too low |
| `spanwise_flow` | Half the shed vorticity, $\tfrac12\lvert d\Gamma/dy\rvert$, above $0.1\,U_\infty$ | The trailing sheet drives the two sides in opposite spanwise directions at this speed, so the wall flow turns by 6° or more |
| `sweep` | Quarter-chord line swept more than 20° | Crossflow instability and the spanwise layer of a swept wing are not modelled |
| `root`, `kink` | Within half a local chord of a place where the quarter-chord line turns by more than 5°, at $y=0$ or at another section of the wing | The isobars do not follow the sections there |
| `low_reynolds` | Reynolds number on the strip's chord below $10^5$ | The turbulent closures have not been compared with any data that low here |
| `laminar_separation` | The layer separated before it was amplified enough, on either side | Transition is placed at separation, without a bubble |
| `laminar_shape_held` | The laminar layer accelerated beyond the displacement fit | Its shape factor is [held](06-boundary-layers.md#laminar-thwaites-method) from there |
| `laminar_to_drag_station` | No transition before $x/c=0.98$ on either side | The wake formula then starts from a layer that has only just been switched to turbulent |

The first six mark the geometry, the load and the scale (`tip`, `root`, `kink`, `sweep`,
`spanwise_flow`, `low_reynolds`), and `doubtful_area_fraction` is the share of the area they cover. A flagged
strip still counts in the total.

**Reversed flow** is different: a layer that separates cannot be marched past the point of
separation. That strip has no drag. It reports the side, the x/c and the reason instead.
When any strip fails, `profile_drag` and `total_drag` are `null`. The sum over the strips that
did march is given separately, with the share of the area it covers, so that a partial sum
cannot be mistaken for a total.

### Where a strip fails

The inviscid speed falls ever more steeply towards the trailing edge, so a march that is asked to
go nearer to it fails at a lower lift. A failed strip is therefore a limit of this method at this
drag station. **It is not a prediction of stall.** For a NACA 0012 at a Reynolds number of 6 million,
tripped at 0.05c, the lowest lift coefficient that fails is:

| Drag taken at $x/c$ | 0.95 | 0.97 | 0.98 | 0.99 |
|---|---:|---:|---:|---:|
| `head` (default) | none up to 1.60 | 1.48 | 1.34 | 1.11 |
| `energy_shear_lag` | 1.17 | 1.17 | 1.17 | 1.14 |

Ladson measured a maximum lift coefficient of 1.61 to 1.63 on this section. With `energy_shear_lag` the limit
is of another kind for the first three stations: the lower layer, just behind its trip, leaves the range of that
model's shape relation at $x/c=0.055$. If a total is missing only because of strips that fail
next to the drag station, taking the drag further forward gives one, at the cost in the table
under [Resolution](#resolution).

Two other failures have nothing to do with lift near the trailing edge:

- **A trip ahead of the stagnation point.** At high lift the flow stagnates behind the nose on
  the lower side. A trip at 0.005c can then lie ahead of the point where that side's layer begins,
  and the strip fails and says so. Place the trip further back.
- **A pointed tip.** On a wing tapered to a point, the last strips have almost no chord. Their
  Reynolds number is too low for the turbulent model. With a root chord of 1.5,
  a semispan of 3, 4° and a Reynolds number of 3 million, no strip fails out of 20, 4 fail out of 40 and 18 out of
  160, always with less than 0.04% of the area. They carry the flag `low_reynolds`. The total is
  still withheld, and `marched` then holds practically the whole wing. Cutting the tip off at a chord
  with a Reynolds number of 80,000 or more let every strip march at 4°. It did not at 8°,
  where strong taper puts the highest section lift near the tip.

## Checks

`verification/wing/strips.py` runs as the CTest `wing-strips`.

| Check | Result | Limit |
|---|---|---|
| Edge speed of every strip against the independent panel method in `aeroflow.panel`, cranked wing | $3\times10^{-10}$ | $10^{-9}$ |
| Strip lift against the section's own circulation | $3\times10^{-11}$ | $10^{-9}$ |
| Strip drag against the same layers replayed from the independent edge speeds, with the Squire–Young sum written again in Python; free transition, and tripped at 0.05c with the trip's position worked out again | $3\times10^{-10}$ relative | $10^{-7}$ |
| Rectangular wing without lift against one section | $4\times10^{-16}$ | $10^{-12}$ |
| Elliptic wing of aspect ratio 20 at 4°, against the section drag at the wing's $C_L$ and local Reynolds number, integrated over the ellipse | $-6\times10^{-5}$ | $2\times10^{-3}$ |

The replay uses the same march as `aero-wing`, so it checks how the strips are put together
and not the layer equations. Those have their own checks in chapter 6. The rectangular and the
elliptic wing compare `aero-wing` with itself, so they check the sum over the span and the
local Reynolds number, not the drag of a section.

The rectangular wing at 16° shows a failure. Inboard strips with $c_l\ge1.25$ separate on the
upper side near $x/c=0.97$. The strips up to $c_l=1.17$ march, and they cover 39% of the area.
No total is given. With the drag taken at $x/c=0.95$ every strip of the same wing marches.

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
panels matter far less than the drag station, which is worth about 1% between 0.97 and 0.99.
These are changes for a wing on which every strip marches. At higher lift the station also
decides [whether there is a total](#where-a-strip-fails).

### Section drag against measurements

![Section drag of a strip against Ladson's measurements](../figures/strip-section-drag.png)

This is one strip's section, a NACA 0012 at a Reynolds number of 6 million tripped at 0.05c,
at the lift Ladson measured, over his 23 points up to 8.3°:

| Settings | Mean error | Range |
|---|---:|---:|
| Defaults: `head`, abrupt transition | −1.8% | −6.8% to +3.2% |
| Those of chapter 10: `energy_shear_lag`, transition length 0.01c (the figure) | −3.0% | −8.0% to +1.5% |

The same points were compared with the cut-cell solver in [chapter 10](10-validation.md), so this
is not a blind test. Six points stopped there and none does here. The reason is that chapter 10
stops where the laminar layer separates ahead of the trip, while a strip switches to turbulent
there. The lift differs too: chapter 10 uses the measured *angle*, where the inviscid lift is 6% to 17% too
high, and a strip uses the measured lift.

## Strips that change the lift

So far the layers took nothing off the lift. With `"coupling": "displacement"` they do. The idea is that of
[chapter 8](08-coupling.md): the outer flow must go around the layers and the wake, not
around the wall. Here it is solved strip by strip, with the panel method in place of the cut
cells.

```mermaid
flowchart TB
    L["Lattice:<br/>lift of each strip"] --> P
    subgraph S ["Each strip, at that lift"]
        P["Panel method with wall<br/>blowing and wake sources"] --> M["Layers and wake:<br/>marched on its speeds"]
        M --> D["Growth of the mass defect:<br/>new blowing and sources"]
        D -- "until they agree" --> P
    end
    S --> A["Extra incidence the<br/>strip needs for its lift"]
    A -- "taken off the strip's incidence,<br/>until the lifts stand still" --> L
```

### One section with its layers

A layer of displacement thickness $\delta^*$ under an edge speed $U_e$ lacks the flow
$m=U_e\delta^*$. The outer flow must leave room for it, which a source on the wall of strength

$$
\sigma(s)=\frac{d}{ds}\bigl(U_e\,\delta^*\bigr)
$$

does. In the wake the same holds for the defect of both layers together. The stream function of
[the section](#edge-speed-of-a-strip) gets one more term for each wall panel and each interval of the wake,

$$
\psi(z_i)=U_\infty(y_i\cos\alpha-x_i\sin\alpha)
 +\frac1{2\pi}\sum_k\int_k\gamma\,\ln|z_i-z|\,ds
 +\frac1{2\pi}\sum_k\sigma_k\int_k\theta(z_i-z)\,ds
 +\frac1{2\pi}\sum_j\sigma^w_j\int_j\theta(z_i-z)\,ds=\psi_0 ,
$$

where $\theta$ is the angle of $z_i-z$. That angle jumps by $2\pi$ somewhere around each source. The
jump is put outside the body, square to the wall or downstream along the wake. Inside, $\psi$ is then
constant as before, and the wall speed is still $\gamma$. A source carries no circulation, so the
lift is still $2\oint\gamma\,ds$; the sources change it by changing $\gamma$ through the Kutta condition.

Everything is linear in $(\cos\alpha,\sin\alpha,\sigma,\sigma^w)$. One matrix solved once therefore serves every
strip, every incidence and every pass. The mass defect $m$ is continuous, and each panel blows its
growth from one end to the other:

$$
\sigma_k=\frac{m_{k+1}-m_k}{s_{k+1}-s_k}.
$$

The section has 512 panels, none shorter than 0.004 of a side at the trailing edge, as in
[chapter 8](08-coupling.md#what-the-lift-loss-depends-on), or than 0.001 at the nose. The wake
is half a chord long in 40 intervals, along the bisector of the trailing edge.

**The iteration.** Blowing and sources are mixed with those of earlier passes (Anderson mixing, eight
passes deep, with a weight of 0.5). Two things need care:

- *The trailing edge.* Without displacement, the speed falls so steeply there that every layer
  separates. The first passes therefore continue the speed from $x/c=0.95$ in a straight line. The true speed is
  then brought in by quarters, each time the residual falls below 0.005. If a layer separates, the last
  step is halved. The converged answer uses the true speed only.
- *The nose.* Evenly graded panels are far shorter at the nose than the layer is thick. The
  blowing then zigzags from panel to panel near stagnation, hence the shortest panel there.

A strip has converged when, three passes in a row, blowing and sources change by less than $10^{-4}$ of
the free stream and the lift by less than $10^{-5}$.

### The wing around them

At the lift $c_l$ that the lattice gives it, a strip needs the incidence $\alpha_{\text{layers}}(c_l)$ with
its layers and $\alpha_{\text{bare}}(c_l)$ without them. The difference

$$
\Delta\alpha_j=\alpha_{\text{layers}}(c_{l,j},Re_j)-\alpha_{\text{bare}}(c_{l,j})
$$

is what the layers cost it. The lattice is solved again with the strip's incidence lowered by
$\Delta\alpha_j$ (`incidence_lowered`), which gives new lifts, and so on until no lift
changes by more than $10^{-5}$. Four or five passes are usual. The lattice matrix does not change, so it is also
solved only once.

A strip that cannot be coupled takes $\Delta\alpha$ from its coupled neighbours, by a straight line in $y$
or, at a tip, the value of the last one. It is still reported as failed, and the profile drag is withheld.

Now the layers run to the trailing edge, so there is no drag station. The two layers join there, and
Squire–Young carries them from the edge to the far wake. Only `energy_shear_lag` is
allowed, because the wake needs the shear stress the layers bring with them.

### What it gives

![Lift lost by strips and by the cut-cell solver, sensitivity, span and Reynolds number](../figures/wing-coupled.png)

The limits were agreed and committed before the first coupled strip was run
([`coupled-limits.md`](../../verification/wing/coupled-limits.md)). `verification/wing/coupled_wing.py`
checks them, and runs as the CTest `wing-coupled` with one Reynolds number instead of four.

| Check | Result | Limit |
|---|---|---|
| No displacement gives the one-way wing (`test-wing`) | $2\times10^{-17}$ | $10^{-12}$ |
| NACA 0012, 1° to 5°: part of the lift lost, against the cut-cell solver | within 0.27 points | 1 point |
| NACA 2412, 0°, 2° and 4°: the same, wake along the bisector | within 0.34 points | 1 point |
| The same, wake along the chord line | within 0.74 points | 1 point |
| Profile drag of all of these against the cut-cell solver | within 0.67% | 5% |
| Elliptic wing, aspect ratio 20, 4°: part of the lift lost, against the lifting line | within 0.08 points | 0.3 points |
| The same wing at 3, 6, 12 and 24 million | 6.37%, 5.75%, 5.22%, 4.77% | falls at every step |

The section checks compare two outer flows, a panel method and cut cells, that share the layer
equations. They check the coupling, not the boundary-layer model. The lifting line uses the coupled
section's own lift curve, so it checks the loop around the strips.

**The wake's direction counts.** On NACA 2412 the bisector of the trailing edge points 3.8° below the chord
line. At 0°, turning the wake from the chord line to the bisector raises the lift lost by 1.6 points in the cut-cell solver
and by 0.6 in the strips. Both move the same way, but not equally far, and the reason is not known. It is why the strips lose
slightly too much with one wake and slightly too little with the other. A real wake leaves near the bisector and then bends
towards the stream, so the direction is an uncertainty of the model itself.

**What the strip's own settings do.** Shorter or longer panels at the ends, or 768 panels, move the lift lost by
at most 0.1 points, and a wake twice as long by less than that. The number of wake intervals matters more: 7.2%, 7.0% and 6.9% with 20, 40 and 80 on NACA 0012; 13.7%, 13.3% and 13.1% with 20, 40 and 80 on NACA 2412.
The number is as settled as that of chapter 8: good to a few tenths of a point, not better.

### What thickness would add

The strips feed back what the *layers* change, and nothing else. The lattice is a thin wing with the thin-section
slope of $2\pi$ per radian. Thickness raises that slope, and the layers lower it, by nearly the same amount.
For a tripped NACA 0012 at a Reynolds number of 6 million, per degree:

| Section | Lift slope |
|---|---:|
| Thin section: the one-way lattice strip | 0.1097 |
| Thick, without layers | 0.1206 |
| Thick, with layers | 0.1121 |
| Thin, with layers: the coupled lattice strip | 0.1026 |
| Measured by Ladson | 0.108 to 0.109 |

The one-way strip is closest to the measured slope, because two omissions cancel. The coupled strip
leaves out one effect instead of two, and lies about 5% below the measurement. **A coupled wing
is therefore better physics but not necessarily a better prediction.** On the one wing compared
with a measurement it did come out much closer
([chapter 10](10-validation.md#with-strips-that-change-the-lift)), which this table does not explain. Adding the thickness
to the strips is the natural next step.

## What this does not show

- Agreement with a measured wing. The semispan wing of chapter 10 has pressures but no
  measured drag. No profile drag of a finite wing has been compared yet.
- The effect of thickness on the lift, [as explained above](#what-thickness-would-add).
- The pressure along the chord with the layers in place. The lattice only sees a strip at a lower
  incidence, which takes load off the front, while a real layer takes it off mostly near the trailing edge.
- Crossflow, so nothing about transition on swept wings.
- Sideslip. `aero-wing` refuses a boundary layer with `beta` other than zero.
- Transition near 0.4c on a cambered four-digit section, as explained above.
- Stall. A failed strip says where this march ends, which depends on the
  [drag station](#where-a-strip-fails). It says nothing about the maximum lift.
- Sections other than the NACA four-digit family, or a thickness that varies along the span.

## Code and checks

| Part | Location |
|---|---|
| Section panel method | `aero::SectionFlow`, `aero::naca_section` in `src/section.cpp` |
| Strips, flags, sum | `aero::march_strips` in `src/wing_layer.cpp` |
| Section with blowing and a wake | `aero::DisplacedSection` in `src/section.cpp` |
| Section and layers coupled | `aero::couple_section` in `src/coupled_section.cpp` |
| Lattice and strips coupled | `aero::couple_wing` in `src/coupled_wing.cpp`, `aero::StripResponse` in `src/wing.cpp` |
| Command and case file | `apps/aero_wing.cpp`, `schemas/wing.schema.json`, [Finite wings](../guide/wing.md#profile-drag) |
| Checks and figures | `verification/wing/strips.py`, `verification/wing/coupled_wing.py`, `tests/python/test_wing.py`, `tests/python/test_displaced_section.py` |
