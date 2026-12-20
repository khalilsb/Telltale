# 11. Finite wings: the vortex lattice

Chapters 1 to 10 work per unit span. A wing of finite span also sheds vorticity into its
wake along the whole span, not only at the trailing edge. That trailing vorticity induces
a downwash over the wing, which reduces the lift and tilts it backwards into an induced
drag. Telltale models this with a **vortex lattice**: a zero-thickness lifting surface
covered with horseshoe vortices, as in Katz and Plotkin, *Low-Speed Aerodynamics*
(2nd ed., 2001), chapter 12. It gives span loads, induced drag and root bending, and it is
the known vortex sheet that a three-dimensional field solver will need
([decision on the refined grid](../decisions/refined-grid.md#what-came-next)).

The model is inviscid, and the wing has no thickness. [Chapter 12](12-wing-strips.md) adds both, strip by strip. The wake is straight along the free
stream, so it turns with the incidence and sideslip, and the boundary condition uses
$\sin\alpha$, not $\alpha$. Lift is therefore linear in incidence only to first order.

```mermaid
flowchart LR
    A["Sections:<br/>chord, sweep, dihedral,<br/>twist, camber"] --> B["Lattice:<br/>panels, bound vortices,<br/>control points"]
    B --> C["Dense solve:<br/>no flow through<br/>any control point"]
    C --> D["Circulation<br/>of every panel"]
    D --> E["Near field:<br/>Kutta–Joukowski on<br/>every vortex segment<br/>on the wing"]
    D --> F["Far field:<br/>Trefftz plane"]
    E --> G["Pressure jump,<br/>moments, root bending"]
    F --> H["Lift, induced drag,<br/>side force"]
```

## Geometry

Axes are those of the rest of the code: $x$ downstream, $y$ to the right tip, $z$ up. The
wing is given as sections of its right half, from the root at $y=0$ to the tip at $y=b/2$,
and the left half is their mirror image. Between sections the leading edge
$(x_{\text{le}}, z_{\text{le}})$, the chord $c$ and the twist $\tau$ vary linearly with $y$.
Sweep comes from $x_{\text{le}}$ moving downstream, dihedral from $z_{\text{le}}$ rising.

A point at chord fraction $\xi$ lies on the mean line $\zeta(\xi)$, here the NACA four-digit
line with maximum camber $m$ at $p$,

$$
\zeta(\xi)=\begin{cases}\dfrac{m}{p^2}\left(2p\xi-\xi^2\right), & \xi<p\\[2mm]
\dfrac{m}{(1-p)^2}\left(1-2p+2p\xi-\xi^2\right), & \xi\ge p,\end{cases}
$$

rotated nose up by the twist about the leading edge. If the sections have their own mean lines, the height $\zeta$ at a given $\xi$
also varies linearly between them, $\zeta=(1-f)\,\zeta_1+f\,\zeta_2$ at the fraction $f$ of the way from one to the next. A mix of two
four-digit lines with different $p$ is not itself a four-digit line.

$$
\mathbf x(\xi, y)=\begin{pmatrix}x_{\text{le}}+c\,\xi\cos\tau+c\,\zeta\sin\tau\\ y\\
z_{\text{le}}-c\,\xi\sin\tau+c\,\zeta\cos\tau\end{pmatrix}.
$$

The surface is cut into $n_c$ even rows along the chord and $n_s$ strips across the span.
With **cosine spacing** the strip edges and the control points are

$$
y_k=-\frac b2\cos\frac{\pi k}{n_s},\quad k=0,\dots,n_s,\qquad
\bar y_j=-\frac b2\cos\frac{\pi(j+\tfrac12)}{n_s},
$$

so the strips are narrow at the tips, where the load changes fastest. With **sections
spacing** the strip edges are the given sections and their mirror images, one strip between
each pair, and the control points sit at strip midpoints. The `spanwise` count is then
ignored: to refine the span, add intermediate sections.

Each panel, with corners $A, B$ on its front edge and $D, C$ behind them, carries a **bound
vortex** on its quarter-chord line, from the left edge to the right, and a **control point**
on its three-quarter-chord line at $\bar y_j$. Its unit normal is

$$
\mathbf n=\frac{(C-A)\times(B-D)}{\lvert (C-A)\times(B-D)\rvert}.
$$

With camber this normal is then turned to the slope of the mean line
([below](#camber-and-the-panels-along-the-chord)), for the flow condition and for the pressure jump. The area stays that of the flat panel.

In two dimensions a vortex at the quarter chord with the flow condition at the three-quarter
chord gives the exact lift of a flat plate. That is why each panel uses these two lines.

## Horseshoe vortices

A straight vortex segment from $\mathbf a$ to $\mathbf b$ with unit circulation induces, at
$\mathbf p$, with $\mathbf r_1=\mathbf p-\mathbf a$, $\mathbf r_2=\mathbf p-\mathbf b$ and
$\mathbf r_0=\mathbf b-\mathbf a$ (Biot–Savart),

$$
\mathbf v=\frac{\mathbf r_1\times\mathbf r_2}{4\pi\lvert\mathbf r_1\times\mathbf r_2\rvert^2}\,
\mathbf r_0\cdot\left(\frac{\mathbf r_1}{\lvert\mathbf r_1\rvert}-\frac{\mathbf r_2}{\lvert\mathbf r_2\rvert}\right).
$$

A semi-infinite segment from $\mathbf a$ along the unit vector $\mathbf t$ induces

$$
\mathbf v=\frac{\mathbf t\times\mathbf r}{4\pi\lvert\mathbf t\times\mathbf r\rvert^2}
\left(1+\frac{\mathbf t\cdot\mathbf r}{\lvert\mathbf r\rvert}\right),\qquad \mathbf r=\mathbf p-\mathbf a .
$$

Both are zero on the segment's own line. The code returns zero within a relative distance
of $10^{-10}$ of it.

Each panel's **horseshoe** is its bound vortex plus two legs. The legs run along the panel's
side edges to the trailing edge, and from there to infinity along the free stream

$$
\mathbf t=(\cos\alpha\cos\beta,\ -\sin\beta,\ \sin\alpha\cos\beta).
$$

The legs stay on the surface over the chord, so camber and twist are seen by every row, and
the wake leaves the trailing edge in the direction the flow carries it. The sum of the
horseshoes of a strip, row by row, is the same vortex system as closed rings with a
horseshoe wake. The independent check below uses that form.

With $\Gamma_q$ the circulation of horseshoe $q$ and $\mathbf v_q$ its velocity per unit
circulation, no flow may cross any control point:

$$
\sum_q \Gamma_q\,\mathbf v_q(\mathbf x_p)\cdot\mathbf n_p=-U_\infty\,\mathbf t\cdot\mathbf n_p,
\qquad p=1,\dots,n_c n_s .
$$

This is a dense linear system, solved by LU decomposition with partial pivoting. Because the
wake direction depends on $\alpha$ and $\beta$, the matrix is built again at each incidence.

## Forces in the near field

Each straight piece of the vortex system on the wing carries a net circulation $\gamma_s$.
A bound vortex carries its own $\Gamma_q$. The piece of a strip edge behind row $i$ carries
the sum, over the rows ahead of it, of the circulation of the strip on its left minus that
of the strip on its right. The Kutta–Joukowski theorem gives the force on each piece,

$$
\mathbf F=\rho\sum_s\gamma_s\,\bigl(U_\infty\mathbf t+\mathbf v(\mathbf x_s)\bigr)\times\boldsymbol\ell_s ,
$$

with $\mathbf x_s$ the midpoint of the piece, $\boldsymbol\ell_s$ its vector and
$\mathbf v$ the velocity induced there by the whole system. Lift, drag and side force are
the components along

$$
\mathbf e_D=\mathbf t,\qquad \mathbf e_L=\frac{\mathbf t\times\hat{\mathbf y}}{\lvert\mathbf t\times\hat{\mathbf y}\rvert},\qquad
\mathbf e_Y=\mathbf e_L\times\mathbf t .
$$

The component of the force on a panel's bound vortex along the panel normal, divided by
$\tfrac12\rho U_\infty^2$ times the panel area, is the **pressure jump**
$\Delta C_p=C_{p,\text{lower}}-C_{p,\text{upper}}$. Moments about a reference point sum
$(\mathbf x_s-\mathbf x_{\text{ref}})\times\mathbf F_s$, in the geometry axes by the
right-hand rule: rolling moment positive with the right wing up, pitching moment positive
nose up, yawing moment positive nose left. The rolling and yawing signs are opposite to the
usual body axes, whose $y$ points right but whose $z$ points down. The **root bending
moment** sums, over the right half, the moment of each force about the $x$ axis through the
root, positive tip up. A force on an edge between two strips is shared equally between them;
a force on a tip edge goes to its one strip, so the strip loads sum to the wing's.

## Forces in the far field

Far downstream, in a plane normal to $\mathbf t$ (the **Trefftz plane**), the wake is a row of
straight vortices. The trailing vortex from strip edge $k$ carries the drop in strip
circulation across it, $g_k=G_{k-1}-G_k$, where $G_j$ is the total circulation of strip $j$
and $G_{-1}=G_{n_s}=0$. Each induces the two-dimensional velocity

$$
\mathbf w(\mathbf p)=\sum_k\frac{g_k}{2\pi}\,\frac{\mathbf t\times\mathbf r_{\perp}}{\lvert\mathbf r_{\perp}\rvert^2},
$$

where $\mathbf r_\perp$ is $\mathbf p$ minus the edge's trailing-edge point, projected on
the plane. With $\Delta\mathbf s_j$ the projected span of strip $j$, momentum gives

$$
\mathbf F_{\text{far}}=\rho U_\infty\sum_j G_j\,\mathbf t\times\Delta\mathbf s_j,\qquad
D_i=-\frac\rho2\sum_j G_j\,\mathbf w(\bar{\mathbf p}_j)\cdot(\mathbf t\times\Delta\mathbf s_j).
$$

**Where the normal wash is taken.** $\bar{\mathbf p}_j$ lies across strip $j$ at the same
fraction as its control points, at the cosine midpoint $\bar y_j$, not at the strip's middle.
At these points the discrete downwash of an exactly elliptic load,
$G_j\propto\sin\bigl(\pi(j+\tfrac12)/n_s\bigr)$, is exactly uniform. So the Trefftz plane
gives $e=1$ to round-off for any $n_s$. At the strip middles it gives $e=1.003$ with 400
strips, above the theoretical maximum. The unit test `vortex-lattice` checks both.

Coefficients divide forces by $\tfrac12\rho U_\infty^2 S$, with $S$ the area projected on
$z=0$. The pitching moment is divided further by the mean chord $\bar c=S/b$, the rolling and
yawing moments and the root bending by $b$. The span efficiency and the aspect ratio are

$$
e=\frac{C_L^2}{\pi\,A\,C_{D_i}},\qquad A=\frac{b^2}{S}.
$$

## The lifting-line reference

Prandtl's lifting line treats each section as a two-dimensional airfoil in the downwash of
the trailing vortices. With $y=-\tfrac b2\cos\theta$ and
$\Gamma(\theta)=2bU_\infty\sum_n A_n\sin n\theta$, Glauert's method requires at $N$ points
$\theta_m=m\pi/(N+1)$

$$
\sum_{n=1}^{N}A_n\sin n\theta_m\left(\frac{4b}{a_0\,c(\theta_m)}+\frac{n}{\sin\theta_m}\right)
=\alpha+\tau(\theta_m)-\alpha_{L0},
$$

and then

$$
C_L=\pi A\,A_1,\qquad C_{D_i}=\pi A\sum_n n A_n^2 .
$$

For an elliptic planform without twist only $A_1$ is non-zero, so

$$
e=1,\qquad \frac{dC_L}{d\alpha}=\frac{2\pi A}{A+2}\quad(a_0=2\pi).
$$

The lifting line is a theory for large aspect ratio. A lifting surface of small aspect ratio
has a lower lift slope. Helmbold's estimate, $2\pi A/\bigl(2+\sqrt{A^2+4}\bigr)$, is drawn
below for orientation only. It is not exact and is not used as a check.

## Results

`verification/wing/lifting_line.py` runs every check. `aeroflow.wing` holds the independent
references. It has its own Glauert solution, and its own lattice built from closed vortex
rings and a horseshoe wake, with its own Biot–Savart sums and Trefftz plane. On a wing with a
crank, sweep, taper, dihedral, twist and camber, at 5° and 4° of sideslip, that lattice
reproduces the native circulation within $2\times10^{-15}$ of its largest value, and every
force within $3\times10^{-14}$, with cosine spacing and with sections spacing.

![The lattice and wake of a cranked wing](../figures/wing-lattice.png)

**Elliptic wings.** Each test wing has a straight quarter-chord line, and its sections are at
the lattice's cosine edges, so the chords are exact there.

![Elliptic wings: span loading, span efficiency, near against far field](../figures/wing-elliptic.png)

| Aspect ratio | Panels | $e$ | Limit |
|---:|---|---:|---|
| 4 | 160 × 8 | 0.9981 | 0.995 to 1 |
| 8 | 160 × 8 | 0.9987 | 0.995 to 1 |
| 20 | 160 × 8 | 0.9996 | 0.995 to 1 |

At aspect ratio 8, going from 160 to 320 spanwise panels changes $e$ by $5\times10^{-5}$.
So the induced drag is within 0.13% of the lifting line's $C_L^2/(\pi A)$, and the gap is not
a lattice error. A lifting surface with an elliptic planform does not carry an exactly
elliptic load. Its load is up to 2% above the ellipse near the root and falls below it
towards the tips, more so at small aspect ratio (left). The strip at each tip is a triangle,
because the chord is zero at its outer edge. At aspect ratios 4 and 20 it lies off the trend
of the strips inside it. With an exactly elliptic load prescribed instead, the root bending
moment is $C_L/(3\pi)$ within 0.05%. The solved load gives 0.990 of it at aspect ratio 8.

![Lift slope of elliptic wings against aspect ratio](../figures/wing-lift-slope.png)

**Lift slope.** The slope is a central difference at ±0.5°, so the wake's turn with
incidence and the $\sin\alpha$ of the boundary condition enter it only at about $10^{-5}$.
The lattice lies below the lifting line, by 20% at aspect ratio 2, 4.7% at 8, 1.2% at 20,
$2.7\times10^{-4}$ at 200 and $7\times10^{-5}$ at 1,000. The check requires less than
$2\times10^{-4}$ at 1,000. Taken from the lift at 2° instead, the gap stops shrinking at
about $2.6\times10^{-4}$, most of it the factor $\sin\alpha/\alpha$ at 2°
($1-2\times10^{-4}$) and not a lattice error. From aspect ratio 2 to 20 the lattice is 0.8
to 4% below Helmbold's estimate.

**A swept wing from a textbook.** Bertin and Cummings (*Aerodynamics for Engineers*, 5th ed.,
2009) work a 45° swept wing of span 1 and chord 0.2 with four horseshoes across each half
and one along the chord, and find a lift slope of 3.443 per radian. That value is quoted here
from the pySailingVLM validation pages (Table 4), not from the book, which was not seen, so
the panel layout is assumed. With that layout, as four sections per half and
`"spacing": "sections"`, aero-wing gives 3.4442. The script records it and does not require
it. Refined to 160 × 8 panels the same wing gives 3.184: the coarse textbook lattice
overestimates the slope by 8%.

**Near field against far field.** Kutta–Joukowski forces on a discrete lattice converge to
the Trefftz values as the lattice is refined. On the elliptic wing of aspect ratio 8:

| Quantity | Result | Limit |
|---|---:|---|
| Near / far induced drag, 160 × 8 panels | 0.987 | within 0.02 of 1 |
| Near / far lift, 160 × 8 panels | 0.99993 | within 0.001 of 1 |
| Order of $1-$ near / far drag, one chordwise panel, 40 to 320 strips | 0.98 | above 0.9 |

With one chordwise panel the ratio reaches 0.996 at 320 strips, and the gap closes as strips
are added. With more chordwise panels, adding strips alone is not enough: at 4 chordwise
panels the ratio is 0.984, 0.988 and 0.989 at 160, 320 and 640 strips, and it levels off
about 1% low. Refining both together closes the gap: 0.987 at 160 × 8 and 0.993 at 320 × 16.
**Use the far-field drag.** It depends much less on how the wing is cut along the chord: on
this wing $e$ changes by $6\times10^{-4}$ from 1 to 16 chordwise panels.

These figures hold for the unswept elliptic wing. On the cranked, swept wing with dihedral at
5° the part left over is larger. With 4 chordwise panels the near-field drag is
0.944, 0.967 and 0.971 of the far-field drag at 40, 160 and 320 strips, and 0.974 at 640 (run
once, not in the script): it levels off about 2.5% low, at the error of the chordwise cut.
Doubling the strips and the chordwise panels together closes the gap at first order:

| Panels | 20 × 1 | 40 × 2 | 80 × 4 | 160 × 8 |
|---|---:|---:|---:|---:|
| Near / far induced drag | 0.844 | 0.919 | 0.959 | 0.980 |

The observed order is 0.99, and the check requires above 0.8 and the last ratio within 0.03
of 1. The near-field lift is 0.4% above the far-field lift at 320 × 4. In 4° of sideslip the
near-field side force is 0.78 of the far-field one. Side force at small sideslip is a
product of two small angles, of the same order as the induced drag, and refining the lattice
does not make the two agree: the ratio is 0.76 at 320 × 16. Side force and rolling moment
change sign with sideslip to $10^{-15}$.

**What issue #17 asked for.** Induced drag agrees with lifting-line theory for an elliptic
wing: $e$ is between 0.998 and 1 at aspect ratios 4 to 20. On that wing near- and far-field
induced drag agree within 1.3% at 160 × 8 panels. On the cranked, swept wing they agree
within 2.1% at 160 × 8. Except on an unswept wing with one chordwise panel, the gap closes only
if the chord is refined with the span. The issue also asked for the boundary-layer
comparisons of milestone M6 to pass first. They have not all passed: chapter 10 records the
open ones.

## Camber and the panels along the chord

A panel is a straight line from its front edge to its back edge, and the flow condition is applied three quarters of the
way along it. On a curved mean line the two do not belong together: the straight line has the slope of the mean line near the
panel's middle, and at the control point a quarter of a panel further back the mean line already points further down. With
the panel's own slope, $n_c$ rows miss $1/n_c$ of the lift that a parabolic mean line adds.

So the flow condition uses the slope of the mean line **at the control point**. The panel's chord direction $\mathbf t$ is turned
towards the mean line, in the plane of constant $y$ in which camber is defined, by

$$
\delta_i=\arctan z_c'(\xi_i)-\arctan\frac{z_c(\xi_{i+1}^e)-z_c(\xi_i^e)}{\xi_{i+1}^e-\xi_i^e},\qquad
\xi_i=\frac{i+\tfrac34}{n_c},\quad \xi_i^e=\frac{i}{n_c},\quad i=0,\dots,n_c-1 .
$$

The surface at the control point also contains the line $\mathbf s$ along the strip's width at $\xi_i$, which camber does not change. The new normal
is $\mathbf t'\times\mathbf s$, scaled to 1, with $\mathbf t'$ the turned direction. On an unswept wing without dihedral this is a turn of
$\mathbf n$ by $\delta_i$ about the $y$ axis. Otherwise it is not: turning $\mathbf n$ itself by $\delta_i$ would be too much by $1/\cos\Gamma$ with
dihedral $\Gamma$, and would lose the part that acts in sideslip on a swept wing. Nothing else moves, and without camber $\delta_i=0$.

Two exact results for long wings with a parabolic mean line of height $m$ check this in `tests/cpp/wing.cpp`, with 1, 2 and 4 rows: dihedral
does not change the zero-lift incidence of $-2m$ radians, and at zero incidence the halves of a wing swept by $\Lambda$, in sideslip $\beta$, carry the circulation
$2\pi m c\,U\cos(\Lambda\mp\beta)$.

**Why this is exact on a parabola.** In two dimensions the lattice solves
$\sum_k \Gamma_k/\bigl(2\pi(x_i-x_k)\bigr)=\alpha-z_c'(x_i)$, with vortices at quarter points and control points at three-quarter points.
Its total circulation is a weighted sum of the right-hand sides. Those weights are exact for a constant slope and also for a slope that is
linear in $x$, which is James' result for a flat plate carried one degree further. The slope of a parabola is linear, so any number of
rows gives its zero-lift angle of $-2m$ radians. The check finds it within the limit of $10^{-6}$ with 1, 2, 4 and 8 rows.

![The slope at the control point, the zero-lift angle, and the loads of a wing as the panels are refined](../figures/wing-camber.png)

A NACA mean line is two parabolas with different curvature. Thin-section theory gives a NACA 24xx zero lift at −2.077°:

| Panels along the chord | 1 | 2 | 4 | 8 | 16 | 32 |
|---|---:|---:|---:|---:|---:|---:|
| Error of the zero-lift angle, slope of the panel | −100.0% | −46.4% | −22.5% | −11.1% | −5.6% | −2.8% |
| Error of the zero-lift angle, slope at the control point | +7.21% | +4.78% | +0.80% | −0.10% | −0.10% | −0.09% |

The first row is for a lattice with all its points on the chord line and small angles. The second is for `aero-wing`, whose points lie on the mean
line. What is left of its error from 8 rows on is not a panel error: with small angles the same slopes give 0.02% or less.

On a rectangular wing of aspect ratio 6 with this mean line, at 4° and with 40 strips:

| Panels along the chord | 1 | 2 | 4 | 8 | 16 | 32 |
|---|---:|---:|---:|---:|---:|---:|
| Lift coefficient | 0.4542 | 0.4573 | 0.4535 | 0.4527 | 0.4528 | 0.4529 |
| Pitching moment about the quarter chord | −0.0001 | −0.0294 | −0.0423 | −0.0452 | −0.0458 | −0.0459 |
| Root bending | 0.05012 | 0.05071 | 0.05040 | 0.05034 | 0.05036 | 0.05036 |

**For this mean line the default of 4 rows is enough for the lift and the root bending.** The pitching moment needs more, because it
depends on where along the chord the load sits.

A mean line with its top further forward or aft needs more rows for the lift as well, because few control points then see the short, steep
part. The error of the lift on the same wing with 2% camber, against 64 rows:

| Position of the top | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 rows | +1.9% | +1.7% | −0.1% | +0.1% | −0.2% | −0.3% | −1.8% | +0.2% | −14.4% |
| 8 rows | +1.4% | +0.3% | 0.0% | 0.0% | 0.0% | −0.2% | −0.3% | −0.2% | +0.9% |
| 16 rows | +0.2% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | −0.3% | 0.0% |

If no control point lies behind the top, which is at $p>1-1/(4n_c)$, the lift from camber even has the wrong sign. Use at least 16 rows with the top
ahead of 0.3 or behind 0.6. The table was added after the review and has no limits.

The limits were set by the developer and committed before the change was written
([`camber-limits.md`](../../verification/wing/camber-limits.md)). `verification/wing/camber.py` checks them, as the CTest
`wing-camber`. One of them, that wings without camber give the same bytes as before, needs the old program and was checked by hand on
14 cases.

## Mach number

Air is compressible, and at Mach 0.5 that matters: a section gains about 15% of lift slope. With `mach` in the case, the loads follow
**linear subsonic theory**. For small disturbances of a stream at Mach $M<1$ the disturbance potential satisfies the Prandtl–Glauert equation,

$$
b^2\,\phi_{xx}+\phi_{yy}+\phi_{zz}=0,\qquad b=\sqrt{1-M^2} .
$$

With $\bar y=by$ and $\bar z=bz$ it becomes Laplace's equation, which the lattice already solves. **Göthert's rule** follows:

1. Multiply $y$, $z$, twist, camber and incidence by $b$. Leave $x$ as it is.
2. Solve that wing in incompressible flow.
3. Divide its pressures by $b^2$.

```mermaid
flowchart LR
    A["Wing at Mach M"] -->|"y, z, twist, camber,<br/>incidence × b"| B["Narrower, flatter wing"]
    B --> C["Lattice, strips<br/>(incompressible)"]
    C -->|"lift, circulation ÷ b²<br/>induced drag ÷ b³"| D["Loads at Mach M"]
```

The chord does not change, so the real wing has $1/b^2$ times the lift and circulation. Induced drag is lift times a slope, and slopes are
$1/b$ times those of the stretched wing, so it has $1/b^3$ times the induced drag coefficient. The same holds for a moment from a force along the
stream at a height above or below the reference point, which grows faster than the moment of the lift. Span efficiency is the same for both wings:

$$
\frac{C_L^2}{\pi A\,C_{D_i}}=\frac{\bar C_L^2/b^4}{\pi\,(\bar A/b)\,\bar C_{D_i}/b^3}=\frac{\bar C_L^2}{\pi\bar A\,\bar C_{D_i}} .
$$

The stretched wing has the aspect ratio $bA$. It is shorter, so it loses more lift to downwash, and a finite wing gains less than
the section's $1/b$. On an elliptic wing the lifting line gives

$$
\frac{C_{L_\alpha}(M)}{C_{L_\alpha}(0)}=\frac{A+2}{bA+2},
$$

and for a long wing swept by $\Lambda$, simple sweep theory gives $2\pi\cos\Lambda/\sqrt{1-M^2\cos^2\Lambda}$.

![Lift slope of swept and elliptic wings against Mach number, and where a NACA 0012 reaches the speed of sound](../figures/wing-mach.png)

The limits were set by the developer and committed before the first run
([`mach-limits.md`](../../verification/wing/mach-limits.md)). `verification/wing/mach.py` checks all but the first, as the CTest `wing-mach`. The first needs
the program from before the change and was checked by hand. Where
several Mach numbers are checked they are 0.3, 0.5 and 0.7, and the table gives the largest difference.

| Check | Result | Limit |
|---|---|---|
| No `mach`: output of `aero-wing`, 14 cases | identical | identical |
| `mach` of 0 against none | identical | identical |
| Middle of a very long wing: lift slope against $2\pi/b$ | $1\times10^{-5}$ | 0.1% |
| The same swept by 30°, against simple sweep theory | $1\times10^{-5}$ | 0.5% |
| Elliptic wing, aspect ratio 50: rise of the lift slope, against the lifting line | 0.20% | 0.5% |
| Elliptic wing, aspect ratio 8: change of the span efficiency | 0.0006 | 0.005 |
| Cranked wing with camber, twist and dihedral, against the rule applied in Python | $4\times10^{-15}$ | $10^{-10}$ |

At aspect ratio 20 the rise is 0.84% below the lifting line's at Mach 0.7. The lifting line overestimates short wings, and a Mach
number makes the wing act like a shorter one.

The first run missed the last limit, by $3\times10^{-5}$ in the span efficiency at Mach 0.3. The forces were right, but the coefficients
were on the area of the stretched wing, which has less twist. They are now on the real wing's area, and the limit is unchanged.

### Thickness and the Mach number

With [`thickness`](12-wing-strips.md#thickness-in-the-lift) each strip keeps the lift curve of its section at **full** thickness, so a
long wing has the thick section's slope divided by $b$. The rule, applied to the whole surface, would multiply the thickness by $b$ as well. Linear theory
allows both, because it drops products of disturbances, and the part of the lift slope that comes from thickness is thickness times incidence.
The second-order theory decides it, and measurements do not contradict it:

- Kaplan's second-order theory (NACA Report 834, 1946, equation 53) gives the lift of an ellipse of thickness ratio $t$ over its lift at
  Mach 0. With $\mu=1/b$,

$$
\frac{L(M)}{L(0)}=\mu+\frac{t}{1+t}\left[\mu(\mu-1)+\tfrac14(\gamma+1)(\mu^2-1)^2\right].
$$

- McCroskey's review of tests on NACA 0012 (NASA TM-100019, 1987, equation 1) has $b\,c_{l_\alpha}$ depend on the Reynolds number only,
  within 2% below Mach 0.5.

By Kaplan's result the slope of a thick section rises faster than $1/b$. With the thickness multiplied by $b$ it would rise more slowly than that, by 1.2% at
Mach 0.5, which is within the scatter of the measurements but further from the theory. With the full thickness it rises as $1/b$. That is 0.5%, 1.9% and 6.8% less than Kaplan's result at Mach 0.3, 0.5 and 0.7, where $t$ is read as the part by
which thickness raises the slope at Mach 0. **Above about Mach 0.6 the lift of a thick wing is therefore probably too low.** This choice was
made after the first run and has no limit.

### Where the theory ends


When the flow reaches the speed of sound, this theory ends. The pressure coefficient there, in air, is

$$
C_p^*=\frac{2}{\gamma M^2}\left[\left(\frac{2+(\gamma-1)M^2}{\gamma+1}\right)^{\gamma/(\gamma-1)}-1\right],\qquad\gamma=1.4 .
$$

With `thickness` the result compares it with the lowest pressure on each strip's section, by Göthert's rule with the thickness
multiplied by $b$. On a NACA 0012 the two meet at Mach 0.74 without lift, 0.59 at a section lift coefficient of 0.4 and 0.50 at 0.6.
Linear theory makes suction peaks too weak, so a real section gets there at a lower Mach number. Shock waves are outside this method. For a
regional turboprop at Mach 0.5 they are not needed, as long as this check stays clear by a good margin.

The boundary layers are incompressible, so a case with both `mach` and `boundary_layer` is refused.

## Tunnel walls

A wing tested in a closed tunnel is not in free air. The walls stop the stream from
spreading around it, and that raises the incidence the wing feels. To compare the lattice
with a tunnel test, `aeroflow.tunnel` adds the walls by the **method of images**.

![The images that stand for the tunnel walls](../figures/semispan-walls.png)

Copies of the wing are placed outside the tunnel so that no flow crosses a wall. A wall at the
end of the span (floor or ceiling) mirrors the wing with the same lift. A wall above or
below the lifting surface mirrors it with the lift reversed. For a wing standing on the floor of a tunnel of
height $H$ along the span and width $W$ along the lift, the images of the full wing sit at

$$
y\to y+2nH,\qquad z\to z+mW,\qquad \text{with circulation } (-1)^m\,\Gamma,\qquad (n,m)\ne(0,0).
$$

Each strip is replaced by one horseshoe vortex with its bound part on the quarter-chord
line. The images' upwash $w$ is summed at the three-quarter-chord line and added to the wing as a
twist $\Delta\alpha(y)=w/U_\infty$. That changes the circulation, so the two are iterated until
the twist moves by less than $10^{-6}$ degrees, in about five passes.

For a wing much smaller than the tunnel, the classical result is

$$
\Delta\alpha=\delta\,\frac{S}{C}\,C_L ,
$$

with $C$ the tunnel's cross-section. The sum gives $\delta=0.1368$ for a square tunnel, the
classical 0.137. It also gives the same $\delta$ for tunnels of height-to-width ratio $r$ and
$2/r$, as theory requires. `tests/python/test_tunnel.py` checks both.

The walls matter for the wing of [chapter 10](10-validation.md#the-naca-0012-semispan-wing),
which spans 67% of its tunnel's height. They add 0.23° at the root and 0.28° at the tip to an
incidence of 4°, and 6% to the load. The model leaves out the wing's blockage, which the test
already corrects for. `aero-wing` itself always computes free air.

## What this does not show

- Accuracy at small aspect ratio against an exact lifting-surface solution or another
  vortex-lattice code. At large aspect ratio the lattice tends to the lifting line, and an
  independent implementation reproduces it. The roadmap's reference for small aspect ratio
  is VortexLattice.jl.
- Agreement with measurements within the tolerance set for it. On the NACA 0012 semispan wing
  of NASA TM-110148 the lattice's section load has a median error of 6%, nearly always too high, against a limit
  of 5% ([chapter 10](10-validation.md#the-naca-0012-semispan-wing)).
- Compressibility beyond [linear theory](#mach-number), shock waves and stall. [Chapter 12](12-wing-strips.md) adds profile drag and, on request, the lift that the
  layers [take away](12-wing-strips.md#strips-that-change-the-lift) and that [thickness adds](12-wing-strips.md#thickness-in-the-lift).
- A wake that rolls up or follows the induced flow. The wake is straight along the free
  stream.
- Kinks between sections. With cosine spacing a crank that does not fall on a strip edge is
  smoothed over one strip. `"spacing": "sections"` puts strip edges on the sections, but
  only one strip between each pair, so add intermediate sections to refine it.
- A three-dimensional field. The lattice is the first step. The field solver is
  [issue #40](https://github.com/khalilsb/Telltale/issues/40).

## Code and checks

| Part | Location |
|---|---|
| Lattice, solve, near and far field | `aero::build_lattice`, `aero::solve_wing`, `aero::trefftz` in `src/wing.cpp` |
| Command and case file | `apps/aero_wing.cpp`, `schemas/wing.schema.json`, [Finite wings](../guide/wing.md) |
| Independent references | `python/aeroflow/wing.py` |
| Checks and figures | `lifting_line.py`, `camber.py`, `mach.py` and `varying.py` in `verification/wing` |
| Tunnel walls | `python/aeroflow/tunnel.py` |

The CTest `vortex-lattice` checks Biot–Savart against closed forms, the Trefftz plane on an
elliptic load, symmetry, sideslip, that the strip loads sum to the wing's, and bad input.
`wing-lifting-line` runs `lifting_line.py`, and its numbers are in the [verification report](../verification.md).
