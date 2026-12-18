# 3. Lift and the Kutta condition

A single-valued potential has no circulation and therefore no lift. Lift enters as a
jump in $\phi$ across a cut behind the airfoil, and the Kutta condition sets its size.

![Conformal map, potential jump and Kutta condition](../figures/theory/circulation.png)

## The test airfoil and its exact flow

The symmetric Joukowski airfoil is the image of a circle. With scale $b$ and offset $d$,

$$
z=b\left(\zeta+\frac1\zeta\right),\qquad \zeta=w-d,\qquad |w|=R=1+d .
$$

The circle passes through the critical point $\zeta=1$, which becomes the cusped
trailing edge at $x=2b$. With $d=0.1$ the section is about 12% thick. The exact
potential is

$$
\phi=\mathrm{Re}\left[U_\infty b\left(we^{-i\alpha}+\frac{R^2e^{i\alpha}}{w}\right)\right]
+\Gamma\left(\frac12-\frac{\arg w}{2\pi}\right),\qquad 0\le\arg w<2\pi .
$$

Finite speed at the trailing edge requires

$$
\Gamma=4\pi U_\infty b\,(1+d)\sin\alpha,\qquad C_L=\frac{2\Gamma}{U_\infty c} .
$$

This solution provides the far-field data and the reference for the Joukowski tests. A second
exact family, with a finite trailing-edge angle and camber, checks airfoils given by points
([below](#check-against-exact-sections)).

## Airfoils given by points

With `"kind": "airfoil_points"` the wall is a closed polygon. It starts at the trailing edge,
runs over the upper side to the nose and returns along the lower side. The trailing edge and
the nose lie on $y=0$, so that line divides the two sides inside the body and carries the cut
behind it. A section whose sides cross that line is given its nose by index instead and solved
[turned about its trailing edge](#sides-that-cross-the-chord-line).

Three things that the Joukowski map supplies are then missing. Each needs a replacement.

| Missing | Replacement |
|---|---|
| Exact flow on the outer boundary | [Free-air boundary](#outer-boundary-for-free-air) |
| A cusp at the trailing edge | [Kutta condition at a finite angle](#kutta-condition-at-a-finite-angle) |
| Exact pressure to compare with | [Kármán–Trefftz sections](#check-against-exact-sections) |

### From a coordinate file to a wall

A file gives tens of points, and the solver needs about a thousand. `aero airfoil` joins the
points with a cubic spline in the distance $s$ along the chords between them:

$$
x(s),\ y(s)\ \text{cubic on each interval, with continuous}\ x'',\ y'' .
$$

At the two ends of the loop the third derivative is made continuous at the neighbouring point, so
no slope has to be assumed at the tail. The nose is the point where the curve crosses $y=0$, or,
if the curve crosses that line more than once, the point farthest from the trailing edge. On a
side of length $\ell$ the panel ends sit at

$$
s_j=\frac{\ell}{2}\left(1-\cos\frac{\pi j}{n}\right),\qquad j=0,\dots,n ,
$$

which places them closest together at the nose and the tail.

The NACA four-digit thickness, for a thickness ratio $t$, is

$$
\frac{y_t}{c}=5t\left(0.2969\sqrt{\xi}-0.1260\,\xi-0.3516\,\xi^2+0.2843\,\xi^3-0.1036\,\xi^4\right),
\qquad \xi=\frac xc .
$$

The coefficients add up to zero, so the trailing edge is closed. The nose radius follows from the
first term: $r/c=\tfrac12(5t\cdot0.2969)^2$, or 0.0159 at 12% thickness. The spline reproduces it to
0.2%.

[Your own airfoil](../guide/own-airfoil.md) shows how the error depends on the points in the file.

### Sides that cross the chord line

The line $y=0$ is a line of the grid. It carries the cut behind the trailing edge, and the vertical
faces of the cells end on it. Near the trailing edge the two walls are closer together than a cell.
There $y=0$ must run between them, so that each face crosses one wall. If both walls cross the same
face, the face holds two pieces of fluid, one above the body and one below, and a cell has one
unknown for both.

A section with aft camber breaks this. On NLF(1)-0416 the lower side rises above the chord line
from 80% chord to the trailing edge, so both walls leave the edge above $y=0$ (middle panel below).
Such points are refused: the sides cannot be told apart by the sign of $y$, and the seam, the
cut and the Kutta fit all take $y=0$ just ahead of the edge to lie inside the body.

![NLF(1)-0416 as given and turned about its trailing edge](../figures/theory/turned-frame.png)

**The turn.** With `"frame": "trailing_edge_bisector"` the solver turns the section about its
trailing edge $z_{te}$ until the bisector of the edge angle lies along $-x$. With $\mathbf t_u$ and
$\mathbf t_l$ the unit vectors from the edge along the first and the last panel,

$$
\delta=-\arg\!\big(-(\mathbf t_u+\mathbf t_l)\big),\qquad
z'=z_{te}+(z-z_{te})\,e^{i\delta},\qquad \alpha'=\alpha+\delta .
$$

The flow is turned with the section, so nothing changes in the problem itself. The solve then runs as
before on $z'$ and $\alpha'$. Speeds, $C_p$, $\Gamma$, $c_l$ and $c_d$ do not depend on the frame,
and the moment is taken about the given origin turned with the section. Surface positions are turned
back by $-\delta$ before they are written. `diagnostics.json` reports $\delta$ as `frame_angle_deg`;
it is 12.84° for NLF(1)-0416. A turn larger than 45° is refused.

On the bisector the edge angle is split evenly about $y=0$, so the two walls leave the edge on
opposite sides of the line. [The Kutta fit](#kutta-condition-at-a-finite-angle) measures angles
from the upper wall, with the branch of the angle on $-x$ from the edge. In this frame that branch
runs along the bisector, inside the body, just as it does for a section whose chord is its
bisector. The fit needs no change.

**The nose by index.** After the turn the nose of a cambered section lies well off $y=0$: at
$y=-0.22c$ for NLF(1)-0416. The sides are then no longer told apart by the sign of $y$. The case
gives the nose by its index instead (`nose_index`): points $0$ to $n$ run over the upper side from
the trailing edge to the nose, and the rest return along the lower side. The points must run
counterclockwise. In the frame of the solve, within 6.5 cells of the edge, the upper side must lie
above $y=0$ and the lower side below it: the Kutta fit reads the cells within 5.5 cells of the
edge and puts those below $y=0$ on the lower side, as the seam and the cut do. A section that
breaks this is refused, wherever the grid falls. The turned frame meets it unless the grid is
very coarse; on NLF(1)-0416 the upper side first dips below $y=0$ at 82% chord, so it needs
more than about 36 cells per chord. `aero airfoil` takes the nose to be the point farthest from the trailing edge when
the contour crosses the line through the trailing edge more than once.

Two further changes follow from the nose being off the line.

- A second horizontal grid line runs through the leftmost point. Without it, a horizontal face near
  the tip of the nose could cross the wall twice.
- [The wall speed](04-wall-speed.md) is fitted from fluid cells near the wall point, leaving out
  cells beyond the opposite side of the airfoil. That side used to be the sign of $y$. With sides by
  index, a cell counts only if the straight path from its center to the wall point crosses neither
  the cut behind the edge nor any wall panel within $4h$.

**Wall and wake speeds.** A coupled boundary layer acts through two lists of speeds
([chapter 8](08-coupling.md)): one per panel through the wall (`wall_normal_speed`) and one per
interval along the wake (`wake.displacement.normal_speed`). Each is a speed normal to its own panel
or interval, positive into the fluid, and the turn keeps the panels in their order. So both pass
into the turned solve unchanged:

$$
v_n'=v_n ,\qquad m_k'=m_k .
$$

The wake starts at the trailing edge, which the turn leaves in place, and runs along $+x$ of the
solve. In the frame of the case that is the extension of the bisector, which is where the dividing
streamline leaves an edge of finite angle. Its intervals have the same lengths in either frame. A
wake given by its heights (`y_over_c`, the aligned wake of
[chapter 8](08-coupling.md)) has them measured from that line, and its path comes back in the same
frame, so the loop that aligns it needs no change. Three files are written in the frame of the
solve, because they belong to its cells: `wake_path.csv` and `wake_deposits.csv` (positions,
velocities and rows of the wake) and `prescribed_wall_flux.csv` (the cell of each piece of wall).
`diagnostics.json` gives the angle as `frame_angle_deg` and the point turned about, the trailing
edge, as `frame_pivot` $z_p$. A station of `wake_path.csv`, at `x_aft_over_c` $=\xi$ and `y_over_c`
$=\eta$ in chords from the trailing edge, lies at $z=z_p+c\,(\xi+i\eta)\,e^{-i\delta}$ in the frame
of the case, and its velocity is $(u+iv)\,e^{-i\delta}$.
The coupled loop checks each piece of wall against the cells it was given to, and does this in the
frame of the solve too (`aeroflow.airfoil.solve_frame`).

Two checks show the speeds arrive where they should. The same section, turned beforehand and solved
in the chord frame at $\alpha+\delta$, gives the same loads, wall pieces, wake path and wake drag to
the solver's tolerance (`tests/python/test_airfoil_points.py`). And
[the exact flow with sources](#sources-at-the-edge) on the drooped Kármán–Trefftz section, solved
turned, keeps its circulation within 0.18%, with the exact wake laid along the bisector. Laid along
the chord instead, its tilted wake would move the exact circulation by 2.4%.

**The field.** `--field` writes the potential, velocity and $C_p$ of every cell
([results](../guide/results.md)). The cells are those of the turned grid, whose faces are lines
of constant $x'$ and $y'$; turned back they would no longer be. So the field stays in the turned
frame, the body in `mesh.json` with it, and `mesh.json` adds `frame_angle_deg` and `frame_pivot`.
A point $z'$ and a velocity $w'$ of the field are, in the frame of the case,

$$
z=z_p+(z'-z_p)\,e^{-i\delta},\qquad w=w'\,e^{-i\delta} .
$$

$C_p$ needs no turn. The potential has the same gradient, but its cut runs along the bisector
behind the edge and its free-stream part is taken at $\alpha'$, so it differs from a solve in the
frame of the case by $\Gamma$ between the two cuts and by a constant. In the turned frame the field
is that of the section turned beforehand and solved in the chord frame at $\alpha+\delta$, to the
solver's tolerance (`tests/python/test_airfoil_points.py`).

![The field of NLF(1)-0416 as written, and turned back with the turn in mesh.json](../figures/theory/turned-field.png)

**A refined region.** It is given in the frame of the case and turns with the section, about the
same point; its vortex sheet runs along the middle of the section
([below](#a-sheet-along-the-middle-of-the-section)).

**What the frame refuses.** `check_reconstruction` needs the exact flow of the Joukowski airfoil, so
it never applies to points.

The one-way boundary layer works in the frame: it splits the sides at stagnation and reads positions
after they are turned back. On NLF(1)-0416 at $c_l$ = 0 and 0.8, the onset of `one_way_transition`
matches the replay of the same edge speeds through `aero-verify` to $10^{-4}$ chord, with the same
cause, on both sides (`nlf0416_surface.py`).

The turn helps only where $y=0$ ends up between the walls. A grid line that meets the wall four
times, as on a section whose lower side curls back, or two walls closer than a cell with $y=0$
outside them, still needs cells split into pieces with one unknown each
([issue #55](https://github.com/khalilsb/Telltale/issues/55)).

## Jump across the cut

Upper minus lower potential equals $\Gamma$ along the whole cut. Velocity is
continuous there, so the cut carries no force. A cell link that crosses the cut sees

$$
F=g\left(\phi_{\text{upper}}-\phi_{\text{lower}}-\Gamma\right).
$$

The correction $g\Gamma$ goes to the right-hand side of both cells with opposite signs,
so mass is still conserved. The cut may point in any downstream direction. Between two
cut directions the potential changes by exactly $\Gamma$, and the solver applies that
shift as an integer number of jumps. Turning the cut by ±20° changes the reported loads
by less than $10^{-6}$.

## Two solves instead of an iteration

The equation is linear, so the solution splits into

$$
\phi=\phi_0+\Gamma\,\phi_1 .
$$

$\phi_0$ has no jump. $\phi_1$ is the response to a unit jump with zero freestream. Both
use the same matrix. One scalar equation then gives $\Gamma$.

```mermaid
flowchart LR
    M["Cut-cell matrix"] --> A["Solve φ₀<br/>freestream, wall and wake flux"]
    M --> B["Solve φ₁<br/>unit jump"]
    A --> K["Kutta condition<br/>Γ = −A₀ / A₁"]
    B --> K
    K --> P["φ = φ₀ + Γφ₁"]
    P --> Q["Check: circulation around<br/>a closed grid contour"]
```

## Kutta condition at a cusp

Let $s$ be the distance behind the cusp. If $\Gamma$ is wrong, the vertical velocity
there behaves like

$$
v(s)=\frac{A}{\sqrt s}+B\sqrt s+\dots
\quad\Longrightarrow\quad
\sqrt s\,v=A+Bs+\dots
$$

The Kutta condition is $A=0$. Two samples at $s_1$ and $s_2$ eliminate $B$:

$$
A=\frac{s_2\sqrt{s_1}\,v(s_1)-s_1\sqrt{s_2}\,v(s_2)}{s_2-s_1} .
$$

$A$ is linear in $\phi$, so evaluating it on both solutions gives $\Gamma=-A_0/A_1$. The
right-hand plot above shows $\sqrt s\,v$ for three circulations. Only the correct one
passes through zero.

When the wake carries a displacement source, $v$ jumps across the cut. The condition
then applies to the mean of the two sides ([chapter 7](07-viscous-wake.md)).

## Kutta condition at a finite angle

Most airfoils have a trailing edge with a finite angle $\tau$. The fluid there fills a corner
of angle $2\pi-\tau$. Let $r$ be the distance from the edge and $a$ the angle measured from
the upper wall through the fluid. Potentials with no flow through either wall are

$$
\phi=\phi_e+\sum_{m=1}^{\infty}C_m\,r^{mk}\cos(mka),\qquad k=\frac{\pi}{2\pi-\tau} .
$$

The speed of mode $m$ behaves like $r^{mk-1}$. For $\tau<\pi$ only $m=1$ is infinite at the
edge: it is the flow that turns around it. The Kutta condition is therefore $C_1=0$.

![The first two flows at a trailing edge and their speed](../figures/theory/trailing-edge.png)

The solver finds $C_1$ with a weighted least-squares fit of $\phi_e$ and the first six modes
to the cells within $5.5h$ of the edge. Before the fit it adds the jump to the cells below
the cut, so the potential is continuous through the fluid. The weight is

$$
w=\frac{S(5.5-r/h)}{1+(r/h)^2},
$$

where $S$ is a smooth step from 0 to 1. It removes cells gradually, so the result does not
change suddenly when the grid moves. The fit is linear in $\phi$, so
$\Gamma=-C_1(\phi_0)/C_1(\phi_1)$ as before.

In a trial on the cambered 16° section below, the cusp rule gave a circulation 6 to 13% too low.

At a finite angle the flow stops at the edge, so the exact pressure coefficient there is 1.
Near it the speed falls only as $r^{2k-1}$, which is $r^{0.05}$ for 16°, so most of the fall
happens inside the last cell. The computed pressure misses it
([results](#check-against-exact-sections)).

### Sources at the edge

A boundary layer acts on the outer flow as blowing through the wall and as sources along the wake
([chapter 8](08-coupling.md)). Both are strongest near the trailing edge. The modes above have no
sources in them, so fitting them alone would mistake part of the blowing for flow around the edge.

The coordinate

$$
\zeta=\left(\frac rh\right)^{k}e^{ika}
$$

opens the corner to a half plane with both walls on its real axis. There a source of strength $m$ at
$\zeta_0$, and its mirror image, have the potential

$$
\phi_s=\frac m{2\pi}\Bigl(\ln|\zeta-\zeta_0|+\ln|\zeta-\overline{\zeta_0}|\Bigr)
$$

with no flow through the walls. A panel or a wake interval is a row of such sources, and its
potential is a closed formula. Near the edge

$$
\phi_s=\text{const}+S\,\mathrm{Re}\,\zeta+\dots,\qquad S=-\frac m\pi\,\mathrm{Re}\frac1{\zeta_0} ,
$$

so the sources have a singular part of their own. The solver subtracts $\phi_s$ of every panel and
interval within $30h$, fits the modes to what is left, and sets the sum to zero:

$$
C_1(\phi-\phi_s)+\frac S{h^k}=0 .
$$

The flow about a Kármán–Trefftz section with such sources is known exactly, because a source beside a
circle has an image too. `verification/airfoil/edge_sources.py` blows up to 5.5% of the free-stream speed
through the last part of the wall, and draws fluid in along the wake, as a coupled run does:

| Largest error in circulation, three grid positions | 160² | 320² |
|---|---:|---:|
| Without sources | 0.27% | 0.15% |
| Sources on the wall, with or without the wake, corrected as above | 0.22% | 0.12% |
| The same without the correction, in a build with it switched off | 3.2% | 2.5% |
| Tilted wake alone, corrected | 0.39% | 0.24% |

The sections have edges of 16°, with and without camber, and of 1°, and one of 6° drooped by 12%
camber, solved [turned about its trailing edge](#sides-that-cross-the-chord-line). The sources change the
circulation by far more than these errors. A straight wake hardly changes it, so the last row uses a wake that
rises by a fifth of its length, with sources of a tenth of the free-stream speed.

![Wall speed and circulation with sources at the trailing edge](../figures/edge-sources.png)

The first two plots belong to [chapter 4](04-wall-speed.md#at-a-trailing-edge-of-finite-angle).

## Outer boundary for free air

The grid ends a few chords from the airfoil. The potential on its edge must be that of an
airfoil in open air. Far from the body, with $L$ the chord,

$$
\phi=U_\infty\,(x\cos\alpha+y\sin\alpha)+\Gamma\left(\frac12-\frac{\arg z}{2\pi}\right)
+\frac{q}{2\pi}\ln\frac{|z|}{L}
+\mathrm{Re}\sum_{n=1}^{6}c_n\left(\frac Lz\right)^n .
$$

Here $z$ is measured from mid-chord on the chord line, for any origin of the points. $q$ is
the net volume flux leaving the wall and wake. It is zero unless wall or wake speeds
are prescribed. The option `uniform_plus_circulation` keeps only the first two terms. It
leaves out the displacement of the body itself, which is the $n=1$ term.

The coefficients come from the solution. Let $\varphi$ be the potential without the uniform
flow and the vortex. Green's identity with the harmonic function $(z/L)^n$ on a closed contour
around the body gives

$$
c_n=\frac{1}{2\pi n}\oint\left[\varphi\,\frac{\partial}{\partial\nu}\left(\frac zL\right)^{n}
-\left(\frac zL\right)^{n}\frac{\partial\varphi}{\partial\nu}\right]ds ,
$$

with $\nu$ the outward normal. Terms that grow with distance do not contribute, so the
measurement ignores most of the error of the current boundary values. The solver evaluates
the integral on grid links two cells inside the boundary and repeats:

```mermaid
flowchart LR
    A["Boundary: uniform flow,<br/>vortex, source"] --> B["Solve φ₀,<br/>then Γ from Kutta"]
    B --> C["Measure c₁ … c₆<br/>on a contour"]
    C --> D["Update the<br/>boundary"]
    D --> E{"Change below<br/>the limit?"}
    E -- no --> B
    E -- yes --> F["Done"]
```

Each pass reduces the change about tenfold. The unit-jump solution $\phi_1$ does not depend
on $c_n$ and is solved once. The loop stops when the largest change in boundary potential is
below $10^{-8}U_\infty L$. It also stops below $10^{-6}U_\infty L$ if the change no longer
halves, because the linear solver's own tolerance then sets the limit.

![Circulation error against box size, and surface pressure in a small box](../figures/theory/outer-boundary.png)

On the Joukowski airfoil at 5° the plain vortex loses 10% of the circulation in a box 2 chords
wide, and still 0.6% at 9 chords. The free-air boundary stays within $4\times10^{-5}$ of the
exact boundary in every box.

## Refined region

Small cells matter near the airfoil and are wasted far from it. With `grid.refined_region`
the box keeps its large cells, and one rectangle around the airfoil gets cells of half the
size. [AMReX](../decisions/refined-grid.md) stores both grids and solves them together.

Two things can go wrong at the edge of the region: mass can leak, and the wake must cross it.

### Mass at the edge

One large face on the edge touches two small faces. If each side computes its own flux, the two
differ and mass is lost. So the large cell uses the sum of the small fluxes:

$$
F_{\text{large}}=F_{\text{small},1}+F_{\text{small},2} .
$$

After each solve the code sums the fluxes of every large cell outside the region. The largest
sum of the base solution, plus $|\Gamma|$ times that of the unit solution, bounds the largest sum
of the combined flow. It is reported as `interface_mass_imbalance`, and the run counts as converged only if it is
below `mass_balance_tolerance`. It is about $10^{-12}$. Without the replacement it is
$10^{-5}$, so the check does detect a leak.

### A wake without a jump

The [AMReX trial](../decisions/refined-grid.md) showed that a jump in potential must not reach
the edge of the region: the error there never shrinks. The wake has to cross it, so the jump
is taken out of the problem. Split the unit-jump solution into a vortex sheet and a remainder:

$$
\phi_1=\phi_v+r .
$$

The sheet lies on the chord line inside the airfoil, from just behind the nose ($q=-1$) to the
trailing edge ($q=1$). Its strength is proportional to $(1-q^2)^{5/2}$ and its total circulation
is one. With $z$ scaled to $q$ and $q=\tfrac12(w+1/w)$, $|w|\ge1$, its flow is a short series:

$$
L(w)=\ln w+\frac{3}{4w^2}-\frac{3}{20w^4}+\frac{1}{60w^6},\qquad
\phi_v=\frac12-\frac{\mathrm{Im}\,L}{2\pi},\qquad \psi_v=\frac{\mathrm{Re}\,L}{2\pi} .
$$

The sheet carries the whole jump and is known everywhere, so only $r$ is solved on the grids.
$r$ is continuous across the wake.

![Unit circulation split into a vortex sheet and a continuous remainder](../figures/theory/refined-split.png)

The sheet alone blows through the wall, and $r$ must cancel that:

$$
\nabla^2r=0,\qquad \frac{\partial r}{\partial n}=-\frac{\partial\phi_v}{\partial n}\ \text{on the wall},
\qquad r=\phi_1-\phi_v\ \text{on the box} .
$$

The stream function gives the wall flux without an integral along the wall. The flow of the
sheet through any piece of a face is the difference of $\psi_v$ between its two ends. What
leaves a cut cell through its open faces must have come in through its wall, so

$$
\int_{\text{wall}}\frac{\partial\phi_v}{\partial n}\,ds=\sum_{\text{open faces}}\Delta\psi_v .
$$

The base solution $\phi_0$ has no jump and needs no split.

### Why the sheet has this strength

Two requirements pull in opposite directions.

- **Smooth at the trailing edge.** The Kutta condition divides the edge strength of $\phi_0$ by that
  of $\phi_1$. The grid gets both wrong near the edge by nearly the same factor, and the factor
  cancels. It cancels only if the grid computes both edge singularities, so the known flow must
  not contain one.
- **Not concentrated near a wall.** A thin airfoil leaves little room. A point vortex is
  perfectly smooth at the edge, but the remainder then varies quickly at the wall beside it.

Four versions were tried. The circulation errors are for the Joukowski airfoil with the airfoil on
a grid line. The wall errors are the largest from 35 to 65% chord on a 4% thick section, a quarter
of a large cell off a grid line. The first three versions were measured on earlier commits and are
not options in the code:

| Known flow | Circulation error, 160² | 320² | $C_p$ error at mid-chord, thin section, 320² |
|---|---:|---:|---:|
| Constant potential on the chord, speed $\sim s^{-1/2}$ at the edge | about +30% | about +30% | not measured |
| Strength $(1-q^2)^{1/2}$ | +0.30% | +0.15% | not measured |
| Point vortex at mid-chord | −0.10% | −0.05% | 0.0081 |
| **Strength $(1-q^2)^{5/2}$** | −0.09% | −0.05% | 0.0001 |

$s$ is the distance from the edge, and each size counts the small cells along the box. The
uniform grid has a $C_p$ error of 0.0003 in the last column. The power $3/2$ gives the same
pressure as $5/2$, and circulation within 0.03%.

Lift alone did not reveal the fault of the point vortex. A picture of the flow did, so the
checks now include wall pressure and a thin section.

### A sheet along the middle of the section

When the sides are given by index, $y=0$ from the nose to the trailing edge need not lie inside the
body: on a cambered or turned section it leaves through a wall, and the sheet's jump would lie in the
fluid. The sheet then runs along the middle of the section, as a chain of straight pieces from the
trailing edge $z_0$ to the front $z_m$:

$$
z_k=x_k+\tfrac{i}{2}\left(y_-(x_k)+y_+(x_k)\right),\qquad
x_k=x_\text{te}-(x_\text{te}-x_\text{front})\,\frac{k}{8},\quad k=1\ldots8,
$$

where $y_\pm(x)$ are the highest and lowest points where the vertical line through $x$ meets the
wall, and $z_0$ is the trailing edge. A piece that crosses a wall is halved, at the middle of the
slice halfway along it, until no piece does. Near a cusped trailing edge that adds a piece or two.

Each piece $j$ carries the part of the unit circulation that one straight sheet of the same length
would give that part of its length. With $s$ the distance along the chain from the trailing edge,
$S$ its length and $Q=1-2s/S$,

$$
\Gamma_j=\frac{\displaystyle\int_{Q_j}^{Q_{j-1}}(1-Q^2)^{5/2}\,dQ}{\displaystyle\int_{-1}^{1}(1-Q^2)^{5/2}\,dQ},
\qquad \sum_j\Gamma_j=1 .
$$

With $Q=\sin\theta$ the integrand is $\cos^6\theta$, which integrates in closed form. Along the piece
the strength has the same shape $(1-q^2)^{5/2}$ in the piece's own coordinate $q$, so the series $L$
above gives its potential $\phi_j$ and stream function $\psi_j$.

A piece's own jump continues beyond its downstream end, along its line, through the fluid. It has to
be moved onto the path the cut should take: back along the chain inside the body to the trailing
edge, then along the wake. Let $R_j$ be the polygon between the piece's line beyond its end and that
path, and $n_j(z)$ its winding number about $z$. Then

$$
\phi_v=\sum_j\Gamma_j\left[\phi_j(z)-n_j(z)\right],\qquad \psi_v=\sum_j\Gamma_j\,\psi_j(z) .
$$

Crossing the piece's line beyond its end from its left to its right, $\phi_j$ drops by one, and so
does $n_j$, since that line is an edge of $R_j$. So $\phi_v$ is continuous there, and inside $R_j$ the
potential is shifted by one jump, which puts the jump of piece $j$ on the path. Where the line runs
along the path, as through earlier pieces on the same line, $R_j$ has no area there and shifts
nothing. The shifts are constants, so the velocity and $\psi_v$, and with them the wall flux above,
are unchanged. The single straight sheet is the chain with one piece; it is still used when the
sides are not given by index, as in the table above.

On a section whose middle line bends, as on an aft-loaded one, the line beyond an aft piece can cross
the wake behind the trailing edge. Between the line and the wake $R_j$ winds once clockwise,
$n_j=-1$; beyond the crossing it lies on the other side of the line and winds the other way,
$n_j=+1$, so the shift $-n_j$ changes sign there, as it must. The parity of crossings, tried first,
gives the same shift on both sides of the crossing and leaves a jump in the fluid: on the cambered
section of the table above with 8 pieces, lift up to 0.20% from the uniform grid's and a wall $C_p$ error up to three times as large.
A second version set the sign by looking beside the end of each piece, and dropped the shift where the
piece's line runs back over earlier pieces, as on a plate with straight walls. A cut in the wrong
place leaves the velocity alone and only changes the values the sheet gives the box; on a plate
tilted 3° about its trailing edge that moved the circulation by 0.06%
(`tests/python/test_refined_region.py` now separates the two).

![The sheet as a chain along the middle of NLF(1)-0416, its potential, and each piece's share](../figures/theory/refined-chain.png)

The figure's potential is computed apart from the solver, in `refined_grid.py`, from the same nose
focus, stations, halving and shares. There it is compared across the line of every piece beyond its
end, 2×10⁻⁸ chord apart, in the fluid, and must not jump by more than 10⁻⁵; across the wake it must
jump by one. The NLF(1)-0416 chain and the tilted plate pass. The sections given by points in the
table above, given their noses by index, get the chain of 8 pieces, and it meets every limit there
against the same uniform grids; `refined_grid.py` checks both ways. The Joukowski airfoil is mapped,
not given by points, so it always has the straight sheet. Given the index, a uniform grid adds a line through the
leftmost vertex, which on the cambered section lies two vertices from the nose, off $y=0$, and
moves its circulation by up to 0.19% at 160: more than its own spread, so it is not the reference.
The refined grids add no such line.

| Section given by points, nose by index, 5° | Small cells along the box | Circulation, largest difference | Limit | Lift, largest difference | Limit | Largest $C_p$ error, 20–80% chord, refined | Uniform |
|---|---:|---:|---:|---:|---:|---:|---:|
| 16° edge, symmetric | 160 | 0.015% | 0.025% | 0.046% | 0.096% | 0.0038 | 0.0037 |
| 16° edge, symmetric | 320 | 0.005% | 0.009% | 0.019% | 0.029% | 0.0010 | 0.0013 |
| 16° edge, cambered | 160 | 0.014% | 0.036% | 0.025% | 0.033% | 0.0036 | 0.0040 |
| 16° edge, cambered | 320 | 0.007% | 0.021% | 0.006% | 0.029% | 0.0013 | 0.0017 |
| 4° edge, 4% thick | 160 | 0.073% | 0.186% | 0.054% | 0.097% | 0.0013 | 0.0023 |
| 4° edge, 4% thick | 320 | 0.035% | 0.072% | 0.030% | 0.053% | 0.0005 | 0.0008 |

The symmetric section at 160 has a $C_p$ error 2% above the uniform grid's, as with the straight
sheet, inside the limit of 1.2 times.

**Turned about the trailing edge.** The region is given in the frame of the case. In the
[trailing-edge bisector frame](#sides-that-cross-the-chord-line) its four corners $z_c$ turn with
the section, about the same point $z_p$:

$$
z_c'=z_p+(z_c-z_p)\,e^{i\delta},
$$

and the solve takes the smallest box on lines of the large grid that holds them. That box, in the
solve frame, is `refined_region_solved` in `diagnostics.json`. Solved so, a turned section gives the
loads of the same section turned beforehand and solved in the chord frame with that box, to the
solver's tolerance (`tests/python/test_refined_region.py`).

### Result

The reference is a uniform grid that is fine everywhere. Both grids place the airfoil alike on
their small cells, at three positions. The limit is the uniform grid's own error, taken as the
change when the airfoil moves across a cell. Wall pressure is compared with the exact flow.

![Circulation error, effect of the edge the wake crosses, and run time](../figures/refined-grid.png)

The flow itself shows where the two grids differ. Velocity changes by more than 0.1% of the
freestream speed in 30 of the 4,024 cells, all within seven small cells of the nose. Elsewhere the
largest change is 0.09%. Nothing marks the edge of the region or the wake leaving it.

![Speed and streamlines in the refined region, and the change from a uniform grid](../figures/refined-flow.png)

| Airfoil, 5° | Small cells along the box | Circulation, largest difference | Limit | Lift, largest difference | Limit | Largest $C_p$ error, 20–80% chord, refined | Uniform |
|---|---:|---:|---:|---:|---:|---:|---:|
| Joukowski | 160 | 0.040% | 0.117% | 0.078% | 0.120% | 0.0041 | 0.0047 |
| Joukowski | 320 | 0.020% | 0.046% | 0.053% | 0.102% | 0.0010 | 0.0012 |
| Joukowski | 640 | 0.012% | 0.025% | 0.023% | 0.038% | 0.0002 | 0.0004 |
| 16° edge, symmetric | 160 | 0.019% | 0.025% | 0.040% | 0.096% | 0.0038 | 0.0037 |
| 16° edge, symmetric | 320 | 0.006% | 0.009% | 0.017% | 0.029% | 0.0010 | 0.0013 |
| 16° edge, cambered | 160 | 0.019% | 0.036% | 0.025% | 0.033% | 0.0037 | 0.0040 |
| 16° edge, cambered | 320 | 0.008% | 0.021% | 0.007% | 0.029% | 0.0013 | 0.0017 |
| 4° edge, 4% thick | 160 | 0.080% | 0.186% | 0.061% | 0.097% | 0.0013 | 0.0023 |
| 4° edge, 4% thick | 320 | 0.037% | 0.072% | 0.032% | 0.053% | 0.0003 | 0.0008 |

Moving the downstream edge of the region from $x=2.6$ to $x=4.5$, with the trailing edge at
$x=2$, changes circulation by about 0.0001%. The wake crossing the edge has no visible
effect on lift. The difference from the uniform grid is the same when the region
covers nearly the whole box, so the edge of the region does not cause it. Most likely it comes
from the cut cells, which AMReX treats differently. AMReX may also drop part of the last cell at a
sharp trailing edge.

At 640 small cells per side the refined case takes about 1.1 s and the uniform one about 25 s.
It is also faster at 160: 0.15 s against 0.4 s. Each time is the best of three runs on one laptop
and varies between runs. The gain comes from 2.6 times fewer cells and from a different solver:
multigrid needs about 30 iterations on every grid, conjugate gradients 1,470 at 640. Building the
cut cells once took most of the time, until the distance to the wall was computed only near the
body.

Limits for now:

- One region with one halving. It must hold the whole airfoil with five small cells to spare.
- The chord line must lie on a line of the large grid, and the cell counts must be even.
- AMReX's cut cells hold one piece of wall per face. Where a thin trailing edge meets a face more than
  twice, the run is refused: on NLF(1)-0416 at 64 small cells per chord, though not at 128.
- With a very blunt nose the sheet starts at 2% chord instead of the nose's focus.
- No displacement flux, so coupled boundary-layer runs need a uniform grid. One-way boundary
  layers work.
- `--field` writes the cells of the refined region only.
- `wake.angle_deg` has no effect, because no cut has to be placed on the grid.

### NLF(1)-0416 turned, with a refined region

NLF(1)-0416 needs both pieces above: it is solved turned about its trailing edge, and its sheet runs
along its middle, in 9 pieces after one halving at the cusped tail. Each refined case is compared
with a uniform grid of the same small cells at the same placement, at three placements a quarter
and 0.37 of a large cell apart, at 0° and −2°, with the one-way layer tripped at $x/c$ = 0.05 at a
Reynolds number of 6 million, as in [the coupled runs](#nlf1-0416-coupled). The limits were approved
before the runs, from exploratory runs at 128 cells per chord:

1. every run keeps the mass imbalance of a cell around the region below $10^{-10}$;
2. at 128 and 256 small cells per chord, circulation, lift, drag from the wake's momentum and each
   side's momentum thickness at the trailing edge differ from the uniform grid's by less than the
   uniform grid's own spread over the placements;
3. at 128 per chord, the largest $C_p$ error from 20 to 80% chord, against a uniform grid with twice
   the cells, is at most 1.2 times the uniform grid's. At 256 the change from the uniform grid is
   reported without a limit.

All are met:

| α | Small cells per chord | Lift, largest change | Limit | Circulation | Limit | Wake drag | Limit | $\theta$ upper | Limit | $\theta$ lower | Limit | $C_p$ error, refined | Uniform |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0° | 128 | 0.049% | 0.089% | 0.046% | 0.085% | 0.012% | 0.230% | 0.027% | 0.465% | 0.031% | 0.192% | 0.0027 | 0.0030 |
| 0° | 256 | 0.025% | 0.032% | 0.026% | 0.038% | 0.009% | 0.251% | 0.022% | 0.480% | 0.015% | 0.333% | change 0.0004 | |
| −2° | 128 | 0.077% | 0.209% | 0.077% | 0.139% | 0.005% | 0.021% | 0.026% | 0.397% | 0.026% | 0.201% | 0.0029 | 0.0031 |
| −2° | 256 | 0.0425% | 0.0430% | 0.044% | 0.065% | 0.001% | 0.023% | 0.017% | 0.412% | 0.013% | 0.339% | change 0.0003 | |

![NLF(1)-0416 turned: lift and wake drag, refined against uniform, and run time](../figures/nlf0416-refined.png)

The change from the uniform grid roughly halves from 128 to 256 cells per chord for lift and
circulation. At −2° and 256 the lift meets its limit by 1% of it. The limit is the uniform lift's
spread, 0.043%, which the placement on a grid line sets; at the other two placements, which agree
with each other to five digits, the refined lift lies 0.041% and 0.043% below the uniform one. At
256 per chord the
refined $C_p$ is closer to the uniform grid at the same placement (0.0004) than the uniform grid at
one placement is to another (up to 0.0007). The layer sees the same edge speeds on both grids:
the momentum thicknesses differ by 0.03% or less, far inside their spread. The refined case takes
5 s against 40 s at 128 per chord, and 18 s against 180 s at 256, the medians of six runs each on
one laptop with the layer included. At 64 per chord AMReX refuses the tail (above). CTest runs the
128-per-chord half (`nlf0416-refined`, with AMReX only).

## Results for the Joukowski airfoil

At 5° and 320 × 320 cells, $\Gamma$ is 1.2041 against an exact 1.2048. The solver also
integrates velocity around a closed contour and compares the result with the imposed
jump. The two must agree to $10^{-10}$ of the reference circulation $U_\infty c$.

![Airfoil pressure against the exact solution](../figures/joukowski-pressure.png)

![Lift, circulation and drag under refinement](../figures/joukowski-loads.png)

## Check against exact sections

A Kármán–Trefftz map turns a circle into a section with a trailing-edge angle $\tau$:

$$
z=n\,\frac{(\zeta+1)^n+(\zeta-1)^n}{(\zeta+1)^n-(\zeta-1)^n},\qquad n=2-\frac\tau\pi .
$$

$n=2$ is the Joukowski map. Moving the circle's center off the axis adds camber. The flow is
exact for both, with

$$
\Gamma=4\pi U_\infty R\,\sin(\alpha+\beta),
$$

where $R$ is the circle's radius in the scaled plane and $\beta$ the angle set by the camber.

The solver receives 1024 points of each section and no other information. Both sections have
$\tau=16°$, close to that of a 12% thick NACA section.

![Section, surface pressure and lift under refinement](../figures/karman-trefftz.png)

| At 5° | 160 × 160 | 320 × 320 |
|---|---:|---:|
| Circulation error, largest | 0.32% | 0.18% |
| RMS error in $C_p$, 2 to 95% chord | 0.0040 | 0.0011 |
| Chord at the trailing edge with $C_p$ error above 0.05 | 0.6% | 0.3% |
| Pressure drag coefficient (exact value 0) | 0.0008 | 0.0003 |

Each entry is the largest over both sections and two grid positions.

Pressure converges at about second order. Circulation converges more slowly, at about first
order, and its error depends on where the airfoil sits on the grid. In one of the six series
in the figure it stops falling near $5\times10^{-4}$. A symmetric section on a centered grid
looks better than it should, because the grid then shares the symmetry. Quote the error of a
shifted grid.

A third section checks [the turned frame](#sides-that-cross-the-chord-line): $\tau=6°$ with 12%
camber, so that both walls leave the edge above the chord line. The solver turns it by 12.03°.
In the chord frame it is refused.

| Drooped section, at 5° | 160 × 160 | 320 × 320 |
|---|---:|---:|
| Circulation error, largest | 0.15% | 0.06% |
| RMS error in $C_p$, 2 to 95% chord | 0.0052 | 0.0014 |
| Chord at the trailing edge with $C_p$ error above 0.05 | 0.5% | 0.2% |
| Pressure drag coefficient (exact value 0) | 0.0008 | 0.0001 |

The limits are those of the two 16° sections, and all are met. The $C_p$ error on the shifted
grid falls at order 1.8.

## NLF(1)-0416 in the cut-cell solver

NLF(1)-0416 is the section of the [transition comparison](10-validation.md#nlf1-0416-transition).
Its lower side rises above the chord line aft of 80% chord, so it runs
[turned about its trailing edge](#sides-that-cross-the-chord-line), by 12.84°. With no exact flow
for it, the reference is the panel method of chapter 10 with 1,600 panels. Each run is at the
incidence where the panel method gives $c_l$ = 0, 0.4, 0.8 or 1.2, so both solve the same
inviscid problem. The cut-cell solver receives the 1,024 points of `aero airfoil`. The panel method
on those same points gives the reference lift to within $4\times10^{-6}$, so the two share the
geometry.

![NLF(1)-0416 pressure in the cut-cell solver against the panel method](../figures/nlf0416-surface.png)

| Cells per chord | 128 | 256 | 512 |
|---|---:|---:|---:|
| RMS error in $C_p$, 2 to 95% chord, largest over sides | 0.0024 | 0.0010 | 0.0004 |
| $c_l$ less the panel method's | −0.0026 to −0.0030 | −0.0014 to −0.0016 | −0.0006 |
| Limit on $C_p$ RMS, frozen before the first run | 0.003, met | 0.0015, met | |
| Limit on circulation, relative, frozen before the first run | 0.3%, met at $c_l$ = 1.2 only | 0.15%, met at $c_l$ = 1.2 only | |

The 128 and 256 columns cover four lifts and two grid positions. The 512 column covers $c_l$ = 0 and
0.8 at one position (`--finer`, about 15 minutes, not part of `aero verify`).

Pressure agrees on both sides, and its RMS error falls by more than half with each halving of the
cell. Outside the compared band the difference is larger: up to 0.01 on the upper side at 97% chord,
and more within 2% of the nose and at the edge itself, where the speed changes fastest. Lift is
low by a nearly constant amount at every incidence: a shift of the zero-lift angle by 0.023° at 128
cells per chord and 0.012° at 256. It keeps falling, to 0.005° at 512. This is consistent with the
first-order circulation error on the [exact sections](#check-against-exact-sections), though those
were checked only at 5°, where the same offset is a small part of the lift. The circulation limit was
frozen as a relative error, and a constant offset in $c_l$ is a large relative error at low lift.
It is not met at $c_l$ = 0, 0.4 and 0.8. Those twelve values are recorded as not met, and the
check fails if one moves or comes within its limit. At $c_l$ = 0 the relative error is undefined, so
there the limit was held to the allowance at $c_l$ = 0.4.

The edge speeds also feed the [transition onset](09-verification.md#predicted-transition-on-cut-cell-wall-speeds)
at a Reynolds number of 1 to 4 million, with no limit set. Over the 16 runs, two sides and four
Reynolds numbers, transition comes from the same cause on both sets of speeds every time
(amplification or laminar separation). The onset moves by at most 0.006 chord, except on the lower
side at $c_l$ = 0, where it moves by up to 0.039 chord at 128 cells per chord and 0.021 at 256. The transition comparison in chapter 10 still uses the panel method's
speeds.

## NLF(1)-0416 coupled

The same section, turned about its trailing edge, runs with its boundary layer fed back on the wall
and along the wake ([chapter 8](08-coupling.md)), as NACA 0012 does in
[A trailing edge of finite angle](08-coupling.md#a-trailing-edge-of-finite-angle): trip at
$x/c=0.05$, 512 panels with 0.004 of a side at the edge, `focal_edges` after four starting solves
with `focal_nose`, a wake of half a chord. The coupled lift has no exact value to meet. What it must
do is come back to the one-way lift as the layer thins. A turbulent layer's displacement thickness
goes about as $Re^{-1/5}$, and so should the part of the lift it takes away:

$$
1-\frac{c_l}{c_{l,\text{one-way}}}\;\propto\;Re^{\,n},\qquad n\approx-\tfrac15 .
$$

The limits were frozen before the first run of the check: every run converges; the lift moves by
less than 0.003 between two grid positions, as for NACA 0012; the part lost falls at each fourfold
rise of the Reynolds number; and the fitted exponent lies between −0.3 and −0.1.

![NLF(1)-0416 coupled: the lift lost against Reynolds number and grid](../figures/nlf0416-coupled.png)

At a Reynolds number of 6 million, mean of two grid positions:

| Incidence | Cells | One-way lift | Coupled lift | Lift lost | Wake drag × 10⁴ | Updates |
|---:|---:|---:|---:|---:|---:|---:|
| 0° | 160² | 0.5576 | 0.4673 | 16.2% | 87.9 | 18 / 18 |
| 0° | 320² | 0.5553 | 0.4639 | 16.5% | 88.0 | 18 / 17 |
| −2° | 160² | 0.3122 | 0.2323 | 25.6% | 86.0 | 18 / 18 |
| −2° | 320² | 0.3105 | 0.2298 | 26.0% | 86.1 | 17 / 17 |

The lift moves by at most 0.0009 between positions. From 160² to 320² it falls by 0.0034 at 0° and
0.0024 at −2°, mostly because the one-way lift falls by 0.002.

| Reynolds number | 6 million | 24 million | 96 million | Exponent |
|---|---:|---:|---:|---:|
| Lift lost, 0°, 160² | 16.2% | 12.8% | 10.3% | −0.166 |
| Lift lost, −2°, 160² | 25.7% | 20.1% | 16.0% | −0.171 |

All twelve runs converge, in 15 to 18 updates. The coupled lift returns towards the one-way lift as
expected, a little more slowly than $Re^{-1/5}$.

The layer takes away nearly the same lift at both incidences, 0.090 and 0.080, about twice what it
takes from NACA 0012 (0.04 at 5°). It acts mostly as a loss of camber, and NLF(1)-0416 carries much of
its camber near the trailing edge, where the layers are thickest. With free transition the laminar
layers would be thinner and the loss smaller; that needs transition that moves with the coupled
solution ([issue #34](https://github.com/khalilsb/Telltale/issues/34)). Nothing here is compared with
measurements.

## Code and checks

| Part | Location |
|---|---|
| Exact flow | `src/airfoil.cpp` (`potential_basis`), `verification/joukowski/focal_nose.py` (`Airfoil`) |
| Jump bookkeeping and Kutta condition | `src/airfoil.cpp` (`branch_offset`, `solve_airfoil`) |
| Polygon checks, finite-angle Kutta fit | `src/airfoil.cpp` (`point_section`, `edge_singularity`) |
| Sources at a finite-angle edge | `src/airfoil.cpp` (`EdgeSources`), `verification/airfoil/edge_sources.py` |
| Free-air boundary | `src/airfoil.cpp` (`Multipoles`, `measure` in `solve_airfoil`) |
| Refined region | `src/airfoil.cpp` (`refined_case`, `Carrier`, `mid_line_carrier`), `src/nested_grid_amrex.cpp` |
| Refined against uniform grids | `verification/airfoil/refined_grid.py` |
| NLF(1)-0416 turned, refined against uniform | `verification/airfoil/nlf0416_refined.py` |
| Refined region in the turned frame | `tests/python/test_refined_region.py` |
| Kármán–Trefftz sections, outer boundary | `verification/airfoil/karman_trefftz.py` |
| Coordinate files, spline, NACA sections | `python/aeroflow/coordinates.py`, `verification/airfoil/coordinate_import.py` |
| Turned frame, nose by index, sight lines | `src/airfoil.cpp` (`solve_airfoil`, `point_section`, `SightLine`, `grid`) |
| Drooped exact section in the turned frame | `verification/airfoil/karman_trefftz.py` (`drooped`) |
| NLF(1)-0416 against the panel method | `verification/airfoil/nlf0416_surface.py` |
| Field export in the turned frame | `src/airfoil.cpp` (`solve_airfoil`), `apps/aero_solve.cpp` (`write_field`), `verification/airfoil/theory_figures.py` (`turned_field`) |
| Wall and wake speeds in the turned frame | `src/airfoil.cpp` (`solve_airfoil`), `python/aeroflow/airfoil.py` (`solve_frame`), `tests/python/test_airfoil_points.py` |
| NLF(1)-0416 coupled | `verification/airfoil/nlf0416_coupled.py`, table `nlf0416-coupled.csv` |
| Refinement, cut rotation, symmetry, domain size | `verification/joukowski/sweep.py` |
