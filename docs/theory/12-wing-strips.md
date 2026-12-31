# 12. Boundary layers on a wing: strips

The lattice of [chapter 11](11-finite-wings.md) has no thickness and no viscosity, so its drag
is induced drag only. This chapter adds the profile drag. Each strip of the lattice is
treated as a two-dimensional airfoil that carries the strip's lift. The boundary layers of
[chapter 6](06-boundary-layers.md) are marched on both sides of it, and the momentum they
lose gives the drag of [chapter 7](07-viscous-wake.md). On request, the layers also take
[their share of the lift](#strips-that-change-the-lift), and the thickness [adds its own](#thickness-in-the-lift).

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

One section therefore serves every strip, unless the sections [vary along the span](#sections-that-vary-along-the-span).

## The layers and the drag

Each side is marched from the stagnation point with the methods of chapter 6, in units of the
strip's chord and at its own Reynolds number

$$
Re_c=Re\,\frac{c}{\bar c},
$$

where $Re$ is based on the mean chord $\bar c=S/b$. Transition is where the envelope method
predicts it, at a trip if that comes first, or at laminar separation. The last case is the
default here, because an untripped wing at moderate Reynolds number meets it on many strips.
It is flagged, since the code has no model of the bubble. With coupled layers there is no such case:
[the amplification alone decides](#transition-that-does-not-feel-its-own-switch).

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
oppose each other: the onset first moves back and then, near the tip, forward. Tripping both sides at 0.05c raises the section drag by 41% to 66%.

![Edge speed and momentum thickness of one strip, and the drag polar](../figures/wing-profile-drag.png)

### The break at the top of the mean line

The small break in the edge speed at $x/c=0.4$ belongs to the section. A four-digit mean line
has a jump in curvature at its highest point, and in inviscid flow that makes the speed gradient
infinite there, though only logarithmically. On the upper side of the strips from $y=2.0$ to 2.8
the laminar layer reaches that point, separates on it, and is switched to turbulent. Further out
it gets past, and the onset jumps back to 0.5c.

More panels do not settle this. They resolve a steeper gradient, so more strips separate there:
6 of the 20 on each side with 100 section panels, 7 with 400 and 9 with 1,600. A strip that
changes sides moves by up to 11% in drag, and the wing by 0.2% over that range. A real layer has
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
| `laminar_separation` | The layer separated before it was amplified enough, on either side | Transition is placed at separation, without a bubble. With coupled layers only with `finite_difference` |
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
| Strip drag against the same layers replayed from the independent edge speeds, with the Squire–Young sum written again in Python; free transition, and tripped at 0.05c with the trip's position worked out again | $2\times10^{-10}$ relative | $10^{-7}$ |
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
| 400 section panels instead of 800 | +0.004% | +0.03% |
| 40 strips instead of 160 | +0.02% | −0.06% |
| Drag taken at $x/c=0.95$ instead of 0.98 | −2.6% | −3.4% |
| Drag taken at $x/c=0.99$ instead of 0.98 | +0.8% | +1.2% |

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

**The equation at the edge.** The first and the last node are both the trailing edge, so their two equations are the same, and one is
replaced by the condition of no flow just inside the edge ([above](#edge-speed-of-a-strip)). With sources it has four parts:

$$
\mathbf e_b\cdot\left(\mathbf U_\infty+\mathbf u_\gamma+\mathbf u_\sigma+\mathbf u_{\sigma^w}\right)(z_b)=0 ,
$$

with $z_b$ on the bisector $\mathbf e_b$ of the edge, a tenth of the shorter edge panel inside it, and $\mathbf u$ the velocity that
the sheet strength $\gamma$, the blowing $\sigma$ and the wake's sources $\sigma^w$ drive there. The wall blows most, and the wake takes
back most, right at the edge. A source sheet drives a velocity that grows like $\tfrac{\sigma}{2\pi}\ln\tfrac1r$ towards its end, so
at $z_b$ the wake's part is not small. Without it the flow in the corner is not at rest, the speed at the edge depends on the length of
the last panel, and through that speed so do the layers and the lift. XFOIL leaves it out, and
[chapter 10](10-validation.md#the-section-beside-xfoil) shows what that does.

The section has 512 panels, none shorter than 0.004 of a side at the trailing edge, as in
[chapter 8](08-coupling.md#what-the-lift-loss-depends-on), or than 0.001 at the nose. The wake
is half a chord long in 40 intervals, along the bisector of the trailing edge.

**The iteration.** Blowing and sources are mixed with those of earlier passes (Anderson mixing, eight
passes deep, with a weight of 0.5, or 0.05 [where transition is predicted](#transition-that-does-not-feel-its-own-switch)). Two things need care:

- *The trailing edge.* Without displacement, the speed falls so steeply there that every layer
  separates. The first passes therefore run on a gentler speed: from a station ahead of the edge they continue the speed
  in a straight line. The true speed is then brought in by quarters, each time the residual falls below 0.005. If a
  layer separates, the last step is halved. The converged answer uses the true speed only. There are two such starts;
  [the next section](#how-far-the-start-reaches) says why and how far they reach.
- *The nose.* Evenly graded panels are far shorter at the nose than the layer is thick. The
  blowing then zigzags from panel to panel near stagnation, hence the shortest panel there.

A strip has converged when, three passes in a row, blowing and sources change by less than $10^{-4}$ of
the free stream and the lift by less than $10^{-5}$.

### Transition that does not feel its own switch

Where the layer turns turbulent its displacement thickness drops, within the transition length. The source strength $\sigma$ is strongly
negative there, like suction. The outer flow speeds up ahead of the drop and slows down steeply behind it. A laminar layer marched on that
speed separates at the place where the switch already is, or its amplification jumps there. So transition stayed wherever the iteration had once put it, and one
case had [many converged states](10-validation.md#one-case-many-converged-states), with up to 14% between their drags.

The remedy is to leave the switch's own suction out of the prediction. Almost everywhere else the displacement grows, so the suction is the negative part of $\sigma$. (On the NACA 4412 at 3° the break of the mean line has some, too, a tenth of the switch's at most.) On each pass the flow is solved
twice,

$$
U_e=\gamma(\sigma,\sigma^w),\qquad U_e^{+}=\gamma\bigl(\max(\sigma,0),\sigma^w\bigr),
$$

both with the one matrix that is already there. The laminar layer and the amplification are marched on $U_e^{+}$. The turbulent layer, the drag and
the lift use $U_e$. At transition the turbulent layer takes over at $U_e^{+}$ and reaches $U_e$ at the next station; the two differ by 0.3% to 0.6% there in five cases that were looked at. In the transition length the two layers are blended, and the laminar part keeps $U_e^{+}$. $U_e^{+}$ is not the flow
without transition: the growth of the turbulent layer behind the switch is still in it. Only the pull of the drop is left out.

Four more things had to change with it:

- **Laminar separation is no longer a cause of transition.** Thwaites' method stops at $\lambda=-0.09$. Here its momentum integral goes on with $\lambda$ held in the shape
  factor at that value, $H=3.55$. The amplification grows fast there, with the growth rate of [chapter 6](06-boundary-layers.md#growth-rate), whose own shape factor has a limit of 4.03. Transition is where $N=N_{\text{crit}}$, as in XFOIL.
- **The shape factor does not jump at the stations.** The speed is linear between stations, so its gradient $g$ has a jump at each of them, and so has $\lambda=\theta^2g/\nu$. With transition between two stations that jump keeps the iteration
  from settling. For the displacement, the friction and the start of the turbulent layer, the gradient at a station is now that of the interval ahead of it, and linear in between. The amplification keeps the gradient of each interval, because it is an integral:

  $$
  g(s)=g_{k-1}+(g_k-g_{k-1})\,\frac{s-s_{k-1}}{s_k-s_{k-1}},\qquad s_{k-1}\le s\le s_k,\quad g_k=\frac{U_k-U_{k-1}}{s_k-s_{k-1}} .
  $$

  A gradient centred on the station was tried first. It lets the blowing of a panel act on the layer ahead of it, and fewer cases converged.
- **The turbulent layer starts with the energy of the laminar one.** A laminar shape factor of 3.55 is more than the turbulent closure of
  [chapter 6](06-boundary-layers.md#turbulent-energy-and-shear-lag) allows. The energy thickness does not jump in a short transition, so what is
  handed over is the laminar energy shape factor, in the form that XFOIL uses,

  $$
  H^{\ast}(H)=\frac{0.0111\,(H-4.35)^2-0.0278\,(H-4.35)^3}{H+1}+1.528-0.0002\,(H-4.35)^2H^2,\qquad H<4.35,
  $$

  and the turbulent $H$ follows from $H^{\ast}$. The first shear stress is worked out from the laminar $H$.
- **The mixing weight is 0.05,** for both starts. Near separation a small change of the speed changes the displacement much. More weight makes some cases circle.

This holds for coupled sections and wings where transition is not at a trip. **With a trip** the section is solved as before. If both sides turn turbulent at the trip,
that is the answer. If a side turns turbulent ahead of it, or did so when the run failed, the section is solved again in the new way from the same start. That is then the answer, or the failure, with one exception: where the old way failed and the new one
ends with both sides at the trip, the run counts as failed. Only then is the second start tried, in the same order. So a trip behind transition gives what the section gives without a trip. It also means that results at neighbouring incidences come from the one way and the other where transition passes the trip, and there they jump a little. On the NACA 4415 with a trip at 0.08c at 6 million the
drag rises by 0.5% between −3.2° and −3.1°. Just there the two starts can also end in different ways: 0.3% apart in drag on the NACA 0012 at 0.6° with a trip at 0.3c. These are single runs from the review and not kept as a check. With `finite_difference` everything is as before, because that layer cannot be marched past separation. With `at_laminar_separation: fail` a strip whose laminar layer
separates on $U_e^{+}$ ahead of transition fails, as it did.

[Chapter 10](10-validation.md#one-case-one-answer) has the checks: one answer from any start, no effect of the number of panels, and more cases that converge.
Transition comes out about 0.06c ahead of XFOIL's, and the drag 4% to 9% below measurements on six sections.

### How far the start reaches

Until [issue #100](https://github.com/khalilsb/Telltale/issues/100) there was one start, and a section whose first pass failed was reported as failed. On sections of 18%
and more, and on thinner ones at a few degrees, that happened although an attached solution exists: a run continued in small
steps from a converged neighbour finds it. Two things stopped the first pass.

- **The line began too late.** It began at $x/c=0.95$. On a thick section the speed is already falling steeply there, and the
  line keeps that fall to the edge.
- **Only the wall was gentle.** Without displacement the wake's speed dips just behind the edge, and the wake of the first pass
  took that dip. In two runs made while looking for the cause, which are not kept as a check, the dip was 5% of the speed at the
  edge on a NACA 4412 at 2° and 10% on a NACA 0021 at 0°.

So there are now two starts:

| | Standard start | Gentle start |
|---|---|---|
| The wall speed continues in a straight line from | 0.95c | 0.85c |
| The wake's speed | the true one from the first pass | brought in with the wall's, from the speed at the edge |
| Weight of the mixing (where transition is predicted: 0.05) | 0.5 | 0.25 |
| Times it may go back after a pass that separates | 20 | 100 |
| Updates at most | 80 | 400 |
| Gives up when going back leaves a step in which no speed changes by | not used | 0.001 of the free stream or more |

The last row saves time. The gentle start brings in a part $p$ of the true speed $u$, and the straight line $u_{\text{line}}$
gives the rest: $(1-p)\,u_{\text{line}}+p\,u$. When a layer separates and $p$ has not just been raised, the blowing and the
sources go back half way to those of the last pass that stayed attached. On a section that the start cannot find, it did this
again and again at the same $p$, in ever smaller steps. So it now stops when $p<1$ and

$$
\max_k\left|x_k-x_k^{\text{attached}}\right|<0.001,
$$

where $x_k$ are the blowing speeds and source strengths after going back, as shares of the free stream. In the two sets of cases
below, the smallest step to which a run that converges went back was about 0.003, and the value was chosen on them
([issue #103](https://github.com/khalilsb/Telltale/issues/103)).

The standard start is tried first, and the gentle one only when it fails. A section that the standard start finds is therefore
found exactly as before. By construction, no result moves in which every strip couples with the standard start on every pass
of the wing; that was checked on three coupled wings, whose output is the same byte for byte. A wing with a strip that failed
before does move: that is the purpose. A strip that starts from the displacement of its last pass keeps the weight and
the counts of the standard start, whichever start found it.

```{figure} ../figures/wing-coupled-start.png
:alt: Which NACA sections each start of the coupled section finds, by thickness, camber and incidence, and the shape factor at the trailing edge

Three maps: each case is found by the standard start, only by the gentle one, or by neither. Reynolds number 4 million, trip at
0.08c. Bottom right: the shape factor at the trailing edge of the cases with 4% camber. Circles are the standard start's and
squares the gentle one's.
```

On the 105 cases of the figure the standard start finds 35 and the two together 65 (64 before the change [above](#transition-that-does-not-feel-its-own-switch)). The gentle start was chosen on these cases,
so they do not test it. The test is a second set of eight families that had not been run when the limits were committed
([`coupled-start-limits.md`](../../verification/wing/coupled-start-limits.md)), each at −4° to 8° in steps of 1°. It was not
wholly unseen: the wings of chapter 10 with the first four of these roots had been run at −2° with the new start, so it was
roughly known whether such sections couple at low lift. `verification/wing/coupled_start.py` runs both sets, as the CTest
`wing-coupled-start`:

| Family | Found by the standard start | Found with both allowed | Largest shape factor found |
|---|---:|---:|---:|
| NACA 4414.7 | 5 of 13 | 9 | 2.59 |
| NACA 4418.4 | 0 | 4 | 2.59 |
| NACA 4420 | 0 | 3 | 2.73 |
| NACA 4422.1 | 0 | 1 | 2.78 |
| 3% camber at 0.3c, 17% thick | 4 | 9 | 2.71 |
| NACA 6414 | 2 | 5 | 2.53 |
| NACA 4415 at a Reynolds number of 1 million | 1 | 6 | 2.58 |
| NACA 0018 at 10 million | 10 | 13 | 2.38 |

The first four are roots of four of the wings of [chapter 10](10-validation.md#seven-tapered-wings).

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Cases that the standard start finds whose lift or updates change when the gentle one is allowed behind it, both sets | none | none | yes |
| First set: cases found | 65 of 105 | at least 60 | yes |
| Second set: incidences that fail between two that converge | one | none | **no** |
| Second set: largest shape factor found, in each family | 2.38 to 2.78 | at least 2.3 | yes |
| Lift with the gentle start alone, less with the standard start, 57 cases | up to 0.0011 | 0.002 | yes |
| Lift from the gentle start, less continued from 1° lower, 9 of 24 cases | up to 0.00034 | 0.002 | yes |
| Incidence found for the lift of a converged case, 12 of 13 cases | within 0.0080° | 0.02° | yes |

The last three rows were 0.00095, 0.00067 and 0.0053° before the change of the [section above](#transition-that-does-not-feel-its-own-switch), which acts on the cases with
transition ahead of the trip. What is said below about 0.00095, about continued runs and about runs of other programs is from before it.

Three of these say less than they seem to.

- **The first row guards the fallback, not the standard start.** Both of its sides come from the new program, so a change to
  the standard start itself would move both. That the standard start gives what the program gave before the change was
  checked once, against the program built from `main`: the same lift, updates and shape factor at the printed precision on
  the first set, and the same output byte for byte on three coupled wings. After that it rests on the stored results of the
  other coupled checks. `aero compare` shows them unchanged but for seven rows without a limit of the first two wings of
  chapter 10, with the linear reading and with the tangent tip, which move in the eighth digit. On 2.5-8-44,16 the same strips
  fail in the end with both programs, and the lift at −3° differs by $2\times10^{-9}$. That is what a strip gives that fails
  the standard start on a pass in between; the strip was not traced.
- **Only 8 of 24 continued runs converged, 9 now.** A case that only the gentle start finds was continued from its converged neighbour
  1° lower, with the standard start's weight and counts. 16 of the 24 failed. The 8 that converged had shape factors up to 2.37,
  so the agreement is not tested nearer the edge, where the roots of the thicker wings lie.
- **One of the 13 cases does not converge when solved for its lift:** the 3% mean line at 5°.

**What stops the start.** A rough measure is the shape factor $H$ at the trailing edge. The largest that the standard start
finds is 2.25 on the first set and 2.26 on the second, and the largest that the gentle one finds is 2.73 and 2.78. The order
is not strict: the standard start fails on a NACA 0021 at 0° that the gentle one finds at 2.06, and the gentle one finds
nothing beyond 2.24 on that section. The closure of [chapter 6](06-boundary-layers.md#turbulent-energy-and-shear-lag) finds
$H$ from the energy shape factor $H^{\ast}$, and its attached branch ends where $H^{\ast}$ has its minimum, at
$H_0=3+400/Re_\theta$. With $Re_\theta$ of 1 to 2 times $10^4$, which is an estimate for these trailing edges at 4 million,
$H_0$ is about 3.03:

$$
H^{\ast}-H^{\ast}_{\min}=\frac{1.5\,(2-H^{\ast}_{\min})}{H+0.5}\left(\frac{H_0-H}{H_0-1}\right)^2,
\qquad H^{\ast}_{\min}=1.5+\frac{4}{Re_\theta} .
$$

At $H=2.5$ that margin is 0.017. By the energy equation of chapter 6, a fall of the edge speed by 1% takes
$H^{\ast}(H-1)\times 1\%=0.023$ from $H^{\ast}$, before dissipation and friction give some of it back. So near $H_0$ a pass
whose edge speed is off by a percent near the trailing edge can separate there, and the nearer the layer is to $H_0$, the
smaller the step the iteration can take. This is an estimate and was not tested: the table does not record where and why a
failed run stopped.

What the runs show:

- **The gentle start does not find every attached solution.** Continued in steps of 0.05° from a converged neighbour, NACA 4412,
  4418, 4421, 4424 and 0018 go on to shape factors of 2.6 to 2.8, a little beyond where the gentle start stops. Those runs were
  made while the start was chosen and are not kept as a check.
- **Near its edge the start can fail by chance.** In the second set the 3% mean line fails at 4°, between 3° and 5°, which
  converge. That limit is recorded as not met. On a wing such a strip takes its change of incidence from its neighbours, as
  [below](#the-wing-around-them).
- **What the start leaves out.** With 4% camber it leaves out NACA 4418 from 2°, NACA 4420 from −1° and NACA 4424 at every
  incidence that was run, −4° to 8°.
  Whether the model still has an attached solution in each of those cases is not shown. Past $H_0$ it has none: the closure
  has no separated branch, and a march on a given edge speed cannot pass separation
  ([issue #102](https://github.com/khalilsb/Telltale/issues/102)).
- **Whether a real section is still attached there is not tested.** The second set says where the start finds an answer, not
  whether that answer is right.
- **In some cases the converged lift is fixed only to about 0.001.** Of the 57 cases that each start finds alone, 45 agree
  within $10^{-5}$ and 12 differ by 0.0001 to 0.00095, two of them a NACA 0012 at ±4°, far from the edge. The cause is not
  known. One converged run changes by less than $10^{-5}$ between passes
  ([issue #86](https://github.com/khalilsb/Telltale/issues/86)).
- **Free transition is not addressed by the second start.** There the failures were at the onset, and [the section above](#transition-that-does-not-feel-its-own-switch) treats those.
- **A strip that fails still costs time, on every pass of the wing.** A strip that has not converged starts afresh on each pass
  and tries both starts. When the gentle start was added, one
  incidence of the wing 2.5-12-44,24 of chapter 10 at −2°, where 28 of the 80 strips fail, took 232 s in place of 23 s
  ([issue #103](https://github.com/khalilsb/Telltale/issues/103)). A trace of that wing gave two reasons. The runs that
  failed took 83% of the updates, most of them going back at the same $p$. And one strip on each half coupled for the first time on the
  third pass, which halved $s$ for good and drew the wing out to 13 passes. The last row of the table above and the rule for $s$
  [below](#the-wing-around-them) answer these. The wing then took 6 passes and 14,466 updates of a section in place of 52,938,
  and no strip's lift coefficient moves by more than $4\times10^{-6}$. On one laptop with nothing else running, that is 57 s and
  62 s in place of 152 s and 158 s.

  The rules were found on that wing. On seven other cases, which took 4 passes before and after, the updates fall to 0.71 of what
  they were, against a limit of 0.5: recorded as **not met**
  ([`coupled-start-limits.md`](../../verification/wing/coupled-start-limits.md)). The strips that fail in the end fall to 0.46, but the strips
  that couple took nearly half of the updates, and theirs hardly change. The same strips couple in the end, and no lift
  coefficient moved by more than $10^{-8}$. On the way there, one strip on each half of one wing lost its first pass: its gentle
  start used to converge after going back 58 times, and now gives up. It couples on the next pass. Near the edge of what the
  start finds, this can also leave a strip failed that coupled before. On 287 single sections, the 157 that were found are found with the same numbers, and on the 78 of them that were
  new the failures take 0.34 of the updates. These comparisons of two programs were made once. The output gives the `updates` of
  each strip, and `gentle_start` says whether it needed the second start.

On a wing the gain is the area that couples. On the five thicker wings of chapter 10 at −2° it rises from 25% and 30% to
99.97% and 99.98% with roots of 20% and 18.4%, and from 10% to 13% to 40% to 52% with roots of 22.1% and 24%.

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

Each pass $n$ moves a strip by a share $s$ of the way to what its layers ask for, with the part of the
[thickness](#thickness-in-the-lift) added when that is given:

$$
\Delta\alpha_j^{(n+1)}=\Delta\alpha_j^{(n)}+s\left(\Delta\alpha_{\text{layers},j}^{(n)}-\Delta\alpha_j^{(n)}\right).
$$

$s$ starts at 1. It is halved, but not below 0.1, after a pass whose largest change is more than 0.7 of the one before, because
near its highest lift a section answers a small change of lift with a large one of incidence. A strip that couples for the first
time after the first pass also makes one large change, since it had its neighbours' incidence until then. That says nothing about
convergence, so $s$ is not halved on such a pass. Each strip can do this once.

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

## Thickness in the lift

The lattice is a thin wing, and its strips have the thin-section slope of $2\pi$ per radian. Thickness
raises that slope, and the layers lower it, by nearly the same amount. With `thickness` in the case file the
thickness acts on the lift too, with or without layers.

### The method

A lift coefficient $c_l$ needs the incidence $\alpha_{\text{thick}}(c_l)$ on the thick section and
$\alpha_{\text{lattice}}(c_l)$ on the thin section that the lattice stands for. The strip meets the lattice at an
incidence lowered by the difference,

$$
\Delta\alpha_j=\alpha_{\text{thick}}(c_{l,j})-\alpha_{\text{lattice}}(c_{l,j})
\;+\;\underbrace{\alpha_{\text{layers}}(c_{l,j},Re_j)-\alpha_{\text{thick}}(c_{l,j})}_{\text{with layers, as above}} ,
$$

and the two are repeated as [above](#the-wing-around-them) until no lift changes by more than $10^{-5}$. The thick
section needs less incidence for the same lift, so without layers $\Delta\alpha_j$ is usually negative and the wing gains lift.

Without layers the flow about either section is linear in $(\cos\alpha,\sin\alpha)$, so its lift at 0° and at 90°
gives it at every incidence:

$$
c_l(\alpha)=c_0\cos\alpha+c_{90}\sin\alpha,\qquad
\alpha(c_l)=\arcsin\frac{c_l}{\sqrt{c_0^2+c_{90}^2}}-\arctan\frac{c_0}{c_{90}} .
$$

The **thin section is the lattice's own**: the same mean line, cut into the same even panels, with a vortex at each
quarter chord and a control point at each three-quarter chord, in two-dimensional flow. A comparison with an exact thin
section would count the lattice's own error as thickness. With few panels on a cambered wing
[some error is left](11-finite-wings.md#camber-and-the-panels-along-the-chord).

The forces are those of the new circulation in the true stream. The strip's lower incidence is a device to get the
circulation right. It does not tilt the lift.

### What it gives with thickness

![Strips with thickness against a 3D panel method, towards the tip, to zero thickness, with camber, and section slopes](../figures/wing-thickness.png)

The limits were agreed and committed before the first run
([`thickness-limits.md`](../../verification/wing/thickness-limits.md)). `verification/wing/thickness.py` checks all but
the first and the last, and runs as the CTest `wing-thickness`.

| Check | Result | Limit | Met |
|---|---|---|---|
| Without `thickness`: output of `aero-wing`, 11 cases | identical | identical | yes |
| Thickness to zero, no camber: change of lift | $6\times10^{-6}$ | 0.1% | yes |
| Elliptic wing, aspect ratio 20, 4°: lift gained, and by the lifting line | 8.99% and 9.13% | 0.3 points | yes |
| Rectangular NACA 0012 wing, aspect ratio 6, 4°, against a 3D panel method: lift | −1.12% | 1% | **no** |
| The same: section load inboard of 90% of the semispan, largest | −3.8% | 2% | **no** |
| Lift slope of the section with layers, against Ladson | +3.6% | 5% | yes |
| NACA 0012 semispan wing: median and largest load error | 7.4% and 17.4% | 5% and 10% | **no** |

The last row is in [chapter 10](10-validation.md#with-thickness-as-well).

**The 3D panel method** (`aeroflow.thick_panel`) covers the real surface, tips included, with constant source and
doublet panels (Morino's method). It shares nothing with the strips or the lattice. With $\phi$ the disturbance
potential, $\mathbf n$ out of the body, $\Delta\phi$ its jump across the wake and $P$ just inside the surface at a distance $r$,

$$
0=\int_{\text{body}}\left[\phi\,\frac{\partial}{\partial n}\frac1r+\frac{\mathbf U_\infty\cdot\mathbf n}{r}\right]dS
+\int_{\text{wake}}\Delta\phi\,\frac{\partial}{\partial n}\frac1r\,dS .
$$

It is checked by itself first. On a sphere, and on a spheroid a tenth as thick, the error is at most 0.9% with 32 rings
and is at least 3.4 times smaller than with 16. In the middle of a wing of aspect ratio 200 it has the lift of the two-dimensional
section within 0.02%, extrapolated from three grids. On the rectangular wing its two finest grids differ by 0.19% in
lift. The reference is the value extrapolated from three grids (`thick-panel.csv`).

**The miss belongs to the tip.** The strips get most of the gain: the thin lattice has 7.5% too little lift, and the
thick strips 1.1%. At the root the load is 0.4% low. The error grows towards the tip, to 2.2% at 0.6 chords from it and
8% at 0.06. On a wing twice as long it is nearly the same at the same distance *in chords*. With a section half as
thick it is about two thirds as large near the tip, and 0.2% at the root. A lattice twice as fine in both directions does not change it. So it comes from the thick tip,
and not from the span or the panels: the flow passes around a blunt tip and not around a sharp edge, and
a section knows nothing of that. This was looked into after the first comparison, so it has no limits. The panel
method's flow stays attached around the square tip. A real one separates at its edges, so close to the tip this
reference is not a measurement either.

The error reaches the same number of chords inboard on both rectangular wings, so the tip counts less at larger aspect ratio.

**The gain is smaller on short wings,** because the downwash takes part of it back. On elliptic wings the strips gain 8.99%,
7.98% and 6.86% at aspect ratios of 20, 10 and 6. The lifting line, which overestimates short wings and knows nothing of a
thick tip, falls in the same way: 9.13%, 8.31% and 7.41%. These wings were not compared with the 3D panel method.

**The section slopes.** For a NACA 0012 at a Reynolds number of 6 million, tripped at 0.05c, per degree, fitted from 1° to 5°:

| Section | Lift slope |
|---|---:|
| Thin: the one-way lattice strip | 0.1095 |
| Thick, without layers | 0.1205 |
| Thin, with layers: `displacement` coupling alone | 0.1024 |
| Thick, with layers | 0.1119 |
| Measured by Ladson, −4° to 4° | 0.1080 |

The thin strip without layers is closest to the measured slope, because two omissions cancel. With both effects the
slope is 3.6% too high, and with the layers alone about 5% too low. **More physics does not give a better prediction
here**, and the remaining 3.6% is unexplained. NACA 44-series sections are 4.6% to 5.5% too steep in the same way, about as much
as the excess of four measured wings calls for ([chapter 10](10-validation.md#the-sections-behind-these-wings)). XFOIL has the
same excess, once its equation at a sharp edge is out of the way ([chapter 10](10-validation.md#the-section-beside-xfoil),
[issue #105](https://github.com/khalilsb/Telltale/issues/105)).

**The section above 4.5°.** On this section the coupled layers do not settle on one answer to better than about 0.1% in lift
there: solved for an incidence or for a lift, the same section differs by up to $6\times10^{-4}$ in $c_l$, and by a few
$10^{-6}$ below. The scatter is in the coupled section itself and not in the thickness. Its cause is not known
([issue #86](https://github.com/khalilsb/Telltale/issues/86)). A check of a very long wing against its section, at first from 1° to 5° with a
limit of $10^{-4}$, missed at 5° for this reason. That limit was not one of those agreed beforehand. It now ends at 4°, and the
difference at 5° is recorded without one.

## Sections that vary along the span

A wing is thicker at the root, where it carries the bending, than at the tip. With `thickness` or `camber` inside `sections` each strip has
a section of its own. Between two given sections, at the fraction $f$ of the way from the first to the second, both the thickness and the height of the
mean line are mixed linearly as parts of the chord:

$$
t=(1-f)\,t_1+f\,t_2,\qquad \zeta(\xi)=(1-f)\,\zeta_1(\xi)+f\,\zeta_2(\xi).
$$

The section is built on the mixed line as on any other, with the thickness laid off square to it. A strip takes the section at its middle.
Everything above then holds strip by strip: the lift curves of the thick and the thin section in the [thickness](#the-method), the speed
at the edge of the layers, and the section the layers are coupled to. At a [Mach number](11-finite-wings.md#mach-number) the camber of every section is multiplied
by $b$, as before.

![Strips with their own sections on a very long wing, without and with layers, on an elliptic and on a tapered wing](../figures/wing-varying.png)

The limits were set by the developer and committed before the change was written
([`varying-limits.md`](../../verification/wing/varying-limits.md)). `verification/wing/varying.py` checks all but the first, as the CTest
`wing-varying`. The first needs the program from before the change and was checked by hand. All were met in the first run, and again after
the [panel normals](11-finite-wings.md#camber-and-the-panels-along-the-chord) were corrected.

| Check | Result | Limit |
|---|---|---|
| No `camber` or `thickness` inside `sections`: output of `aero-wing`, 17 cases | identical | identical |
| The same section at every station, against one for the wing: every load | identical | $10^{-12}$ |
| Cranked wing with a varying mean line, against the independent lattice | $2\times10^{-15}$ | $10^{-10}$ |
| Very long wing, 18% thick without camber to 12% with 2%, against the 2D panel method for each strip's section | 0.007% | 0.2% |
| The same with layers, against each strip's coupled section, 1° to 4° | $4\times10^{-6}$ | $10^{-4}$ |
| Elliptic wing, aspect ratio 20, camber from 0 to 2%: lift, against the lifting line | −1.1% | 2% |
| The same: induced drag | −2.6% | 3% |
| Tapered wing, aspect ratio 6, 18% to 12% thick, 4°, against the 3D panel method: lift | −0.31% | 2% |

Halfway between two mean lines with their tops at different places the line is no four-digit one. The cranked wing of the third row has such
strips. The lift of a strip between a line with its top at 40% of the chord and one at 15% was checked as well, without a limit: it is within $10^{-4}$ of the
2D panel method on the mixed section.

The elliptic wing without camber is already 1.3% below the lifting line in lift, so varying camber adds nothing to that. The induced drag goes with the
square of the lift: the span efficiencies are 0.977 and 0.973.

**The tapered wing** has a chord of 1 at the root and 0.5 at the tip. For it the 3D panel method was extended to tapered wings, whose panels are twisted
when the thickness varies. Each is cut into two flat triangles there. The two finest of its three grids differ by 0.03% in lift.
For the [wing on cut cells](../decisions/wing-cut-cells.md#step-2-sweep-twist-and-dihedral) it was also extended to sweep, twist and dihedral (`lofted_wing`), and for [its wing from a surface mesh](../decisions/wing-cut-cells.md#step-3-a-wing-from-a-surface-mesh) to
taper and a thickness that changes along the span, where straight lines join the root section to the tip section. Without sweep, twist and dihedral it gives the lift of `tapered_wing` to 10 digits, once with a taper of 0.5 and once with a thinner tip. With dihedral the stream has a part along the climbing strips, which a panel's single value of the potential loses. The unknown is
therefore $\psi=\phi+F$, where $F=U_z\cos\delta\,(z\cos\delta-|y|\sin\delta)$ is the part of the stream square to the plane of each half and $\delta$ the dihedral. $F$ does not change along the span. Its slope turns at $y=0$,
and Green's identity then has known sources over the root section. In the middle of a very long wing with 15° of dihedral the load is 0.6% below that of an endless wing, the same as without.

| Load of the strips against the 3D panel method | Root | 50% | 80% | 90% | 98% of the semispan | Lift |
|---|---:|---:|---:|---:|---:|---:|
| Thickness from 18% to 12% | 0.0% | −0.1% | −0.8% | −1.8% | −5.2% | −0.31% |
| The mean thickness of 15.3% everywhere | −0.6% | −0.1% | −0.2% | −1.1% | −4.6% | −0.39% |
| Thin | −8.6% | −8.3% | −7.9% | −8.2% | −10.5% | −8.42% |

With its own sections the load is right over the inner half of the wing. Towards the tip the [miss of the thick tip](#what-it-gives-with-thickness) is still there,
but smaller than on the rectangular wing. The shorter tip chord explains about half of that, and less close to the tip: at the same distance from the tip in
chords the rectangular wing still misses more. The rest is not explained. The mean thickness looks better near the tip, but only because a tip that is
taken too thick makes up for part of the miss.

The limit on the lift of this wing does not show that each strip has its own section: with the two thicknesses swapped between root and tip the lift
is 0.8% off and would pass too. The load at the root then misses by 1.6% instead of 0.0%. The long wing above is the check of each strip's section.

At 98% of the semispan the three grids of the 3D panel method do not converge steadily. They differ by 0.1% there, which is small against the miss.

## What this does not show

- Agreement with a measured wing. The semispan wing of chapter 10 has pressures but no
  measured drag. No profile drag of a finite wing has been compared yet.
- Thickness near a tip. The strips have too little load there, by 2% at 0.6 chords from a square tip and more
  closer to it, [as explained above](#what-it-gives-with-thickness).
- Thickness on a swept wing. The sections are compared as if unswept, while a strip swept by $\Lambda$ answers a change of
  incidence with a slope of only $2\pi\cos\Lambda$. The gain is then too small. On an infinite NACA 0012 wing it is 10.1%
  without sweep, 9.4% at 20° and 8.1% at 35°, where simple sweep theory gives at least 10.1% throughout. The lift is about 1%
  low at 20° and 2 to 4% low at 35°. At the few degrees of a regional turboprop it does not matter.
- The pressure jumps of a thick strip. Those in `panels` stay those of a thin one with the same lift.
- The pressure along the chord with the layers in place. The lattice only sees a strip at a lower
  incidence, which takes load off the front, while a real layer takes it off mostly near the trailing edge.
- Crossflow, so nothing about transition on swept wings.
- Sideslip. `aero-wing` refuses a boundary layer with `beta` other than zero.
- Transition near 0.4c on a cambered four-digit section, as explained above.
- Stall. A failed strip says where this march ends, which depends on the
  [drag station](#where-a-strip-fails). It says nothing about the maximum lift.
- Sections other than the NACA four-digit family and mixes of them.

## Code and checks

| Part | Location |
|---|---|
| Section panel method | `aero::SectionFlow`, `aero::naca_section` in `src/section.cpp` |
| Strips, flags, sum | `aero::march_strips` in `src/wing_layer.cpp` |
| Section with blowing and a wake | `aero::DisplacedSection` in `src/section.cpp` |
| Section and layers coupled | `aero::couple_section` in `src/coupled_section.cpp` |
| Lattice and strips coupled | `aero::couple_wing` in `src/coupled_wing.cpp`, `aero::StripResponse` in `src/wing.cpp` |
| Thickness in the lift | `aero::lattice_section`, `aero::thicken_wing` in `src/wing.cpp` |
| 3D panel method, as a reference | `python/aeroflow/thick_panel.py` |
| Command and case file | `apps/aero_wing.cpp`, `schemas/wing.schema.json`, [Finite wings](../guide/wing.md#profile-drag) |
| Checks and figures | `verification/wing/strips.py`, `verification/wing/coupled_wing.py`, `verification/wing/coupled_start.py`, `verification/wing/thickness.py`, `verification/wing/varying.py`, `verification/wing/section_xfoil.py`, `tests/python/test_wing.py`, `tests/python/test_displaced_section.py` |
