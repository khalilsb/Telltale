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
behind it.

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
no slope has to be assumed at the tail. The nose is the point where the curve crosses $y=0$. On a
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

## Code and checks

| Part | Location |
|---|---|
| Exact flow | `src/airfoil.cpp` (`potential_basis`), `verification/joukowski/focal_nose.py` (`Airfoil`) |
| Jump bookkeeping and Kutta condition | `src/airfoil.cpp` (`branch_offset`, `solve_airfoil`) |
| Polygon checks, finite-angle Kutta fit | `src/airfoil.cpp` (`point_section`, `edge_singularity`) |
| Free-air boundary | `src/airfoil.cpp` (`Multipoles`, `measure` in `solve_airfoil`) |
| Kármán–Trefftz sections, outer boundary | `verification/airfoil/karman_trefftz.py` |
| Coordinate files, spline, NACA sections | `python/aeroflow/coordinates.py`, `verification/airfoil/coordinate_import.py` |
| Refinement, cut rotation, symmetry, domain size | `verification/joukowski/sweep.py` |
