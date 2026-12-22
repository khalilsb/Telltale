# 14. A wing in a slipstream

Behind a propeller the air moves faster than the free stream. Where the slipstream crosses the wing the strips meet a higher
dynamic pressure and lift more, but not as much as strip theory says: the slipstream is narrow, and its edge lets the flow around the
wing escape. This chapter puts round jets of uniform speed into the [vortex lattice](11-finite-wings.md) of `aero-wing`, with an
edge that keeps the pressure and the flow direction the same on both sides. [The propeller](#the-propeller) then gives the jet a
profile: a speed and a swirl that change with the distance from its axis, taken from profiles measured behind the disc, and checked
against the PROWIM wing of Veldhuis (2005). The [guide page](../guide/wing.md#slipstreams) shows how to use both.

```mermaid
flowchart LR
    A["Sections and jets"] --> B["Cut the span at each edge<br/>cosine strips per piece"]
    B --> C["Wing lattice in g = UΓ<br/>tube of source panels"]
    C --> D["One matrix:<br/>wing rows and edge rows"]
    D --> E["g of every panel<br/>σ of every tube panel"]
    E --> F["Strip loads<br/>and the lift"]
```

## The edge of a jet

Inside a jet the onset speed is $U_j$ along the free stream $\mathbf t$, and outside it is $U$. Each region has a small perturbation
potential $\varphi$ of its own, and the linear pressure in each is $p = -\rho U\varphi_x$ with that region's speed. The edge of the jet
runs along the stream, so two conditions hold on it:

- **The same pressure on both sides.** $U\varphi_x$ is continuous along the edge. Integrated from far upstream, where both sides
  are undisturbed, $U\varphi$ is continuous.
- **The flow parallel to the edge on both sides.** If the edge moves out by $h$, then $U h_x = \varphi_n$ on each side, so
  $\varphi_n/U$ is continuous.

With $\psi = U\varphi$, using each region's own $U$, these read

$$
[\psi] = 0, \qquad \left[\frac{\psi_n}{U^2}\right] = 0 ,
$$

with $[\;]$ the jump across the edge. That is the problem of a dielectric of permittivity $1/U^2$, and $\psi$ satisfies Laplace's
equation in each region. Since $\psi$ is continuous, one layer of sources $\sigma$ on the edge is enough. With the normal $\mathbf n$
pointing out of the jet and $m$ the mean of $\psi_n$ on the two sides, the normal derivative is $m + \sigma/2$ outside and
$m - \sigma/2$ inside. The second condition, $(m-\sigma/2)U^2 = (m+\sigma/2)U_j^2$, gives

$$
\sigma = -2\lambda m, \qquad \lambda = \frac{U_j^2-U^2}{U_j^2+U^2} .
$$

For equal speeds $\lambda = 0$ and there are no sources. An open jet in still air has $\lambda = 1$, and a closed tunnel, where no
air crosses the wall, has $\lambda = -1$.

## The wing in g

On the wing the flow is tangent: $U\,\mathbf t\cdot\mathbf n + \varphi_n = 0$, or $\psi_n = -U^2\,\mathbf t\cdot\mathbf n$, with the
$U$ of the strip. The jump of $\psi$ across the wing and its wake is $U\Gamma$, so the lattice of chapter 11 is solved for

$$
g = U\Gamma ,
$$

the lift per unit span and density of a two-dimensional section, whatever the speed it meets. $\psi$ is continuous across the edge of
a jet, so $g$ is continuous along the span where the wing crosses it, while $\Gamma$ jumps. Each horseshoe of the lattice carries
$g$, and its velocity is that of chapter 11.

With $A$ the normal velocity at the wing's control points from unit horseshoes, $B$ that from unit source panels, $C$ and $D$ the
normal velocity at the tube's control points from horseshoes and from source panels, the unknowns $g$ and $\sigma$ solve

$$
\begin{bmatrix} A & B \\ 2\lambda C & I + 2\lambda D \end{bmatrix}
\begin{bmatrix} g \\ \sigma \end{bmatrix}
=
\begin{bmatrix} -U^2\,\mathbf t\cdot\mathbf n \\ 0 \end{bmatrix} .
$$

The second row is $\sigma = -2\lambda m$. A flat panel's own normal velocity at its middle is $\pm\sigma/2$, whose mean is zero, so
the diagonal of $D$ is zero. The matrix is dense and solved by LU, with at most 8,192 unknowns in all.

**The wing laid flat.** Linear theory puts the wing in its own plane, and the edge conditions of the jet hold there to first order
in $\alpha$. The tube lies along the free stream, which is turned by $\alpha$ against the wing. So for $B$, $C$ and the tubes' part of
$\nabla\psi$ in the force, every point of the wing is moved along $\mathbf e = \mathbf t\times\hat{\mathbf y}/|\mathbf t\times\hat{\mathbf y}|$
onto the tube's middle plane, through the trailing edge $\mathbf x_j$ at the tube's axis:

$$
\mathbf x' = \mathbf x - \bigl((\mathbf x - \mathbf x_j)\cdot\mathbf e\bigr)\,\mathbf e .
$$

Each tube has its own flattened wing, the trailing edge and the wake included. The strip edges on a cut then lie on the tube's
panel edges at every incidence, whatever the sweep of the trailing edge. A control point lies inside the tube if its strip does.
Dihedral is laid flat too, but only for the tubes. $A$, the right-hand side and the wake use the wing as it is, so equal speeds
give the lattice of chapter 11 exactly. Without this
step, the code first written turned the tube against the wing. Its vortices on a cut then passed close to the tube's control
points, and the front control points of strips in a jet left the tube while keeping its speed. The lift added then stepped with
the incidence, from 2.56% to 2.63% at 7.1° and to 2.98% at 10.15° on one narrow jet. The review of the code found it, and the
results below are from the code that lays the wing flat.

## The force

The force on a bound segment $\mathrm d\mathbf l$ of strength $\Gamma = g/U$ in the local velocity $U\mathbf t + \nabla\varphi$, per unit
density, is

$$
\mathbf f = g\left(\mathbf t + \frac{\nabla\psi}{U^2}\right)\times\mathrm d\mathbf l .
$$

A segment between strips of the same speed takes that speed's $1/U^2$. A segment on a cut, between two strips of different speed,
lies on the tube's panel edges, where the tubes' velocity is not defined. There the tubes' part of $\nabla\psi$ is taken a millionth
of the span to either side, each with its own side's $1/U^2$, and the two forces are averaged. In the part normal to the edge this is
exact, since $\psi_n/U^2$ is the same on both sides. The lift of a strip, on the free stream's dynamic pressure, is written as before,
so the strips still sum to the lift coefficient.

## The tube

```{figure} ../figures/wing-slipstream.png
:alt: Lan's case against his fig. 5.3, the slender limit against the exact load in the cross plane, and the error of the classic corrections as the tube panels are refined

Left: the load added by the jet on Lan's wing, against the points of his fig. 5.3. Middle: the load added on a slender wing,
against the exact solution in the plane across the stream. Right: a small wing in a round open jet and closed tunnel, the error of
the correction of its incidence against the panels on the tube.
```

A tube is a ring of flat panels of constant source strength:

- **Where it lies.** Its axis runs along the free stream through the wing's trailing edge at the jet's span position $y_j$. The
  flattened wing and its wake lie in the tube's middle plane. A jet at $y_j > 0$ has its mirror image at $-y_j$. The tube starts a given length ahead of the leading edge and ends a given length behind the trailing edge; its ends are
  open.
- **Around.** Panel corners lie at $\theta = 0$ and $\pi$, in the tube's middle plane, so the flattened wing's legs on a cut lie on
  panel edges and not across a panel. In each quarter the corners lie at $\tfrac{\pi}{2}\bigl(1-\cos\tfrac{\pi k}{2n}\bigr)$ from the wing's plane,
  $k = 0\ldots n$, so the panels are narrowest where the tube meets the wing and widest above and below it.
- **Along.** The panels are stretched by a $\sinh$ from the middle of the chord, the first one as long as the mean panel around,
  $2\pi R$ over the panels around.
- **The panel.** Its velocity is that of Hess and Smith: the solid angle of van Oosterom and Strackee for the part along its
  normal, and a logarithm per edge for the part in its plane. A flat panel is a chord of the circle, so its strength is multiplied
  by the arc over the chord, $(\Delta\theta/2)/\sin(\Delta\theta/2)$, to carry the flux of the round tube.

## The strips

The span is cut at each edge of every jet, $y_j \pm R$ and their mirror images. Each piece between cuts gets cosine spacing of its
own, so a strip edge, and the trailing leg on it, lies on each cut. The strips are shared among the pieces in proportion to their
lengths, at least two in each, and an even number in the piece across the middle, which then has a strip edge at $y = 0$. Each
piece's count is rounded, so the total can be a few more than `spanwise`, as `geometry.spanwise` in the result shows. A strip
is inside a jet if its middle is, and all its panels meet the jet's speed. The trailing edge must be level across a jet, so that
the wake does not cross its edge.

## Lan's load

Lan (1974) computed a wing of aspect ratio 5.25 with a round jet of diameter 0.6 chords on its middle, at
$\mu = V_0/V_s = 0.735$, so $(U_j/U)^2 = 1.851$. His fig. 5.3 gives $\Delta l/\Delta l_{st}$ across the span, with
$\Delta l_{st} = 2\pi\alpha(q_s-q_0)c$ the load that strip theory adds inside the jet. His list of symbols does not name $l$, so
$\Delta l$ is read as the span load with the jet minus that of the wing alone at the same incidence. With the free stream's speed and
density 1,

$$
\frac{\Delta l}{\Delta l_{st}} = \frac{g - g_0}{\pi\alpha c\,(U_j^2-U^2)} ,
$$

with $g_0$ from the same strips with a tube of the free stream's speed. His planform is not stated in the pages read, and it is
taken as rectangular. Checked by hand before the first run, and not by the script, this reading gives Lan's slender-body curve in
the same figure, 0.122 at the middle against his 0.12. The points were read from the scan by `verification/wing/lan1974.py` and committed
before the first run.

## Results

The limits were committed before the code, in `verification/wing/slipstream-limits.md`. Rounded:

| Check | Result | Limit |
|---|---:|---:|
| Ten cases without a slipstream, from camber to coupled layers: output of `aero-wing` against the program before the change | byte-identical | byte-identical |
| Equal speeds, a wing inside a tube 16 spans wide: lift over that without the tube, minus 1, and the largest source | 0 | $10^{-12}$ |
| A wing deep inside a tube, $(U_j/U)^2 = 1.6$: lift over 1.6 times that without the tube, minus 1, at 4, 8 and 16 spans | $-5\times10^{-4}$, $-1\times10^{-4}$, $-3\times10^{-5}$ | $10^{-3}$ at 16 |
| A small wing in the middle of a round open jet, 48 × 72 tube panels: correction of the incidence against $-1/8$ | −0.7% | 3% |
| The same in a closed tunnel, against $+1/8$ | +2.6% | 3% |
| A wing through a tube, $D/c = 2$: spread of the lift added (15.0%) as strips, tube panels around and along, chordwise panels and tube length are each doubled | 0.60% | 1% |
| Lan's case: the same spread of the lift added (4.0%) | **2.51%, not met** | 2% |
| Lan's case, every count doubled, against fig. 5.3 at $y/R_j$ = 0.15 and 0.50 | **+0.023 and +0.018, not met** | 0.015 |
| The same at $y/R_j$ = 1.97, 2.67 and 3.50 | +0.0020, +0.0012, +0.0003 | 0.015 |
| The same at 0.85, 1.11 and 1.45, where the curve falls steeply | +0.004, +0.011, +0.005 | none |
| Lan's case, base panels against doubled, at his points | 0.0016 | none |
| Lan's case at 4° against 1°, at his points | 0.0002 | none |
| Lan's case: lift added at 4° and 8° over that at 1°, minus 1 | +0.5%, +2.3% | none |
| A narrow jet, chord 1, radius 0.15, from 1° to 12°: lift added, largest over smallest, minus 1 | 2.3% | none |
| The same, largest source over the incidence | 0.5% | none |
| Slender limit, aspect ratio 0.2: load added at the middle against the exact one | −1.3% | none |
| The same, largest difference anywhere, over the load added at the middle | 3.0% | none |
| The same, wing alone at the middle, against $2\alpha s$ | −0.23% | none |
| The same at 1° instead of 0.01°: load added at the middle against the exact one | −1.3% | none |

As the tube panels are refined (the figure, right), the closed tunnel approaches its classic value, from 4.6% at 16 × 24 panels to
2.6% at 48 × 72. The open jet goes from +2.4% through +0.3% at 24 × 36 to −0.7%, so its error at the finest panels is not a
measure of how far they are from converged.

**The three limits not met.** They are written as known in the script, and each is reported at every run:

- The spread on Lan's case is 2.51% against 2%. The lift added there is small, 4.0%, so the spread is 0.001 of the lift. It lies
  between doubled chordwise panels, which give the most lift added (4.02%), and doubled strips, which give the least (3.92%).
  With 40, 80, 160 and 320 strips the lift added is 4.058%, 3.975%, 3.918% and 3.912%, so it converges, and 80 strips are 1.6%
  from the end. The first run had 2.005%: its 1° carried about 1% of the fault described above, which hid part of the spread.
- At the middle of the jet the load added is 0.018 to 0.023 above Lan's, against 0.015. In the slender limit the load added at the
  middle agrees with the exact solution to 1.3%, so the treatment of the edge is not the likely source. Lan does not state his planform: a rectangle is assumed, as the
  owner agreed. An elliptic wing of the same aspect ratio lies 0.016 to 0.025 *below* Lan's inside the jet. The planform moves the
  answer as much as the difference, so this comparison cannot show an error of the method, nor show it right.

**A fault found by the slender limit.** In the trials before the limits, the source panel had the wrong sign in the part of its
velocity that lies in its plane. The trials compared well with the classic corrections, which came from point sources, but the lift
added was 23.8% where it is 15.0%, and Lan's ratio at the middle 0.24 where it is 0.16. The fault showed when the code was compared
with the exact load of the slender limit, which was then twice too high. With the sign corrected the panel matches a quadrature of
400 × 400 point sources to $6\times10^{-7}$, a check now in `tests/cpp/slipstream.cpp`. The limits were not changed; the correction is
recorded in the limits file.

## The propeller

Behind a propeller the speed and the swirl change with the distance from the axis, and the swirl turns the flow up on the side
where the blades go up and down on the other. A jet may carry a **profile** of both. Here the profile comes from measured
profiles behind the disc, not from the propeller's thrust and torque, and it is checked against the PROWIM wing of Veldhuis
(2005). The model was written in `verification/wing/slipstream-limits.md` before the code, with the owner's choices.

### From the disc to the wing

PROWIM is a rectangular, untwisted wing of semispan 0.640 m and chord 0.240 m with a symmetric section, so its lattice is flat. A
propeller of radius $R$ = 0.118 m sits on an axis 0.300 m from the root, its disc 0.2018 m ahead of the leading edge, with the
blades going up on the inboard side, at $q$ = 1500 Pa. The density is taken as 1.2 kg/m³, so $V$ = 50 m/s. Fig. 6.60 of the thesis
gives the total pressure rise $\Delta p_t$ and the tangential velocity $v_t$ on each side of the axis, at $x_m$ = 63 mm behind the
disc, at 4°. Its open circles, the measurements, were read from the scan by `verification/wing/veldhuis2005.py` into
`prowim-slipstream.csv`. The fitted curve of the thesis is not used. `aeroflow.propeller` takes them to the wing, with $x$ the
distance behind the disc and speeds over $V$:

1. **The thrust** is $T = \int \Delta p_t\,2\pi r\,\mathrm dr$, for each side as if it held all the way round, and the mean of the
   two sides. Only the span of the measured points counts, and their radii are taken back to the disc by step 3.
2. **The uniform disc of the same thrust** has $\Delta\bar p = T/(\pi R^2)$, so $a = \tfrac12\bigl(\sqrt{1+\Delta\bar p/q}-1\bigr)$.
   On its axis the speed is exactly
   $$
   U(x) = 1 + a\left(1 + \frac{x}{\sqrt{x^2+R^2}}\right).
   $$
3. **Its slipstream** has the radius $R(x) = R\sqrt{(1+a)/(1+a(1+x/\sqrt{x^2+R^2}))}$ by continuity. The tube in the lattice is a
   straight cylinder along the free stream, of the radius $R_w = R(x_w)$ and the speed $U_j = U(x_w)$, with $x_w$ the distance from
   the disc to the quarter chord at the axis. $U_j$ is used only in the condition at the edge. The tube starts at the disc.
4. **Inside it**, a point at $r$ from the axis takes the profile at $r_m = r\,R(x_m)/R_w$ on its own side. The total pressure rise
   holds along each stream tube, and the point gets the speed the uniform disc would give it at the wing,
   $$
   u = 1 + \left(\sqrt{1+\Delta p_t/q}-1\right)\frac{1}{2}\left(1 + \frac{x_w}{\sqrt{x_w^2+R^2}}\right).
   $$
   The swirl keeps $r v_t$, so the upwash is $w = \pm\,v_t\,r_m/(r V)$: up on the side where the blades go up, down on the other.
5. **Beyond the measured points**, inside the innermost one and outside the outermost up to $R_w$, each side holds its value there.

The swirl's own share of the total pressure, $(v_t/V)^2 \le 0.02$ against $\Delta p_t/q \approx 0.7$, is neglected, and so are the
nacelle, the change of the slipstream by the wing, and its tilt at incidence.

### In the lattice

A profile gives, for each side, the speed $u$ and the upwash $w$ at radii from the axis, linear between them and held beyond them.
A strip inside the tube meets them at its middle. A strip whose middle lies within a quarter of its width of the axis straddles
it, and takes the mean of the two sides. Without that rule, such a strip, found when the piece inside a tube has an odd number of
strips, took its side from the rounding of its middle, and could take one side on the jet and the other on its mirror image. The
review of piece 2 found it: the loads at $y$ and $-y$ then differed by up to 9.5% of the largest load in the test added for it. None of the checks below had
an odd piece, so none of their results changed. With $\mathbf e = \mathbf t\times\hat{\mathbf y}/|\mathbf t\times\hat{\mathbf y}|$,
normal to the free stream and the span, the right-hand side at its control points and the force on its segments become

$$
\psi_n = -u^2\,\mathbf t\cdot\mathbf n - u\,w\,\mathbf e\cdot\mathbf n, \qquad
\mathbf f = g\left(\mathbf t + \frac{w}{u}\,\mathbf e + \frac{\nabla\psi}{u^2}\right)\times\mathrm d\mathbf l .
$$

For a jet at $y_j > 0$ the inboard side is $|y| < y_j$, on the jet and on its mirror image alike, so the mirror image carries the
mirrored swirl, as behind a reflection plate. Two propellers turning the same way, as on the ATR 42, would need the image's swirl
the other way round, and are not supported. For a jet on the middle, which has no image, the inboard side is $y < 0$. A profile of
the jet's own speed without upwash gives, byte for byte, the jet without one. The lattice must have a strip edge on every edge of a
tube; `aero-wing` checks it before it solves.

### The slender check

The check that the profile enters the lattice rightly is piece 1's slender wing, of aspect ratio 0.2, through a centred tube of
radius 1. The two sides of its profile differ, and each varies with the radius in speed and upwash. In the plane across the
stream the problem is exact (the [slender limit](#results) of piece 1), with the onset $\psi_n = -u^2\sin\alpha - u w\cos\alpha$ on
the slit. The load the profile adds is the load with it minus that of the same tube without it, both from `aero-wing` and from
the cross plane. That plane's jump of $\psi$ has the opposite sign to `aero-wing`'s $g$. Piece 1 compared sizes, so it did not
show. The first run of piece 2 compared signed loads and found the load added to be −1.002 to −1.010 times the reference's in
every case; the reference's sign was corrected, and no limit was changed.

| $(U_j/U)^2$ | Incidence | Lift the profile adds, against the exact one | Inboard minus outboard load it adds | Largest difference anywhere, over the largest exact load |
|---:|---:|---:|---:|---:|
| 1 | 0.01° | +0.21% | +0.25% | 2.0% |
| 1 | 4° | −0.85% | +0.28% | 1.4% |
| 1 | 8° | −0.93% | +0.37% | 1.4% |
| 1.851 | 0.01° | +0.16% | +0.25% | 2.2% |
| 1.851 | 4° | −1.00% | +0.34% | 1.4% |
| 1.851 | 8° | −0.77% | +0.59% | 1.3% |

The limits are 2% at $(U_j/U)^2 = 1$ and 3% at 1.851, on the lift and on the inboard minus outboard load; the largest
difference is reported. All twelve are met. Cases without a profile gave the same bytes as the program before the change (15
cases, and 5 with a profile of the tube's own speed, checked by hand and recorded in the limits file), and the mirror image
carries the mirrored load to $10^{-12}$ of the largest, with an even and with an odd number of strips in the tube
(`tests/cpp/slipstream.cpp`).

### PROWIM

```{figure} ../figures/wing-prowim.png
:alt: The PROWIM slipstream at the wing on each side of the axis, and the section lift along the span at 0, 4 and 8 degrees against Veldhuis's measurements

Left: the slipstream at the wing, the speed less 1 and the swirl angle over 10 on each side, from the measured profiles. The
others: the section lift with the propeller on at 0°, 4° and 8°, against fig. 6.11 of Veldhuis (2005). At 4° and 8° the computed
lift is scaled by the outboard rows. The crosses are the rows beside the nacelle, which is not modelled; the dotted lines the edges
of the tube.
```

There are no span loads with the propeller off, and the lattice carries about 7% too much load on the
[measured wing](10-validation.md) for a reason not known. So the check is of the slipstream's effect: the jump

$$
J = \bar c_l(31.4\%, 34.4\%, 37.7\%) - \bar c_l(56.1\%, 59.3\%, 62.3\%)
$$

across the slipstream, between the means of three rows of taps inboard and three outboard of it. Measured, it is 0.162 at 0°,
0.185 at 4° and 0.181 at 8°. At 4° and 8° the computed lift is first scaled by the measured mean of the outboard rows from 74.8% to
91.8% over the computed one, which takes the error of the wing alone out. At 0° that lift is close to zero and is not scaled. The
section lift at a row is $c_l = 2g/c$, interpolated linearly between the middles of the strips. The base lattice has 80 strips, 8
chordwise panels and 32 × 48 tube panels, and the tube ends 10 chords behind the wing.

| Check | Result | Limit |
|---|---:|---:|
| $T_c = T/(\rho V^2 D^2)$ from the profiles | 0.171 (stated 0.168) | reported |
| The uniform disc: $a$, $R_w/R$, $U_j$ | 0.0989, 0.961, 1.189 | reported |
| $J$ over the measured, minus 1, at 0°, 4°, 8° | **+41.6%, +46.7%, +61.7%, not met** | 20% |
| Spread of $J$ at 4° as strips, chordwise panels, tube panels around and along, and the length behind are each doubled, over $J$ | 4.1% | 5% |
| $J$ with the hub at the free stream, over the measured, minus 1 | +27.5%, +40.6%, +54.5% | reported |
| $J$ with the length ahead doubled, the same | +41.6%, +46.6%, +61.7% | reported |
| Largest difference of a row, scaled, from the measured, the nacelle's rows left out | 0.062, 0.098, 0.121 | reported |
| The rows beside the nacelle, at 41% and 53%, scaled, minus the measured | +0.071 and −0.009, +0.128 and +0.052, +0.150 and +0.087 | reported |

**Why $J$ is too high.** At 0° both sides overshoot: the three inboard rows, where the swirl is upward, lie 0.020 to 0.062
above the measured ones, and the three outboard rows, where it is downward, 0.017 to 0.031 below them. At 4° and 8°, after the
scaling, the outboard rows lie within 0.013 of the measured ones and the excess is inboard, 0.056 to 0.121 (the figure). Veldhuis's
own lattice was too high at 0° as well, before he applied a swirl recovery factor of about 0.5. No such factor, and no other
number fitted to the data, is used here. The three results are recorded as known in `prowim.py` and are reported at every run.

**Two parts.** The excess is not all the swirl's. In the lattice the load is a sum of two parts. The first comes from
$-u^2\,\mathbf t\cdot\mathbf n$: it grows with the incidence, and depends on the speeds in the jet but not on the swirl. The second
comes from $-u\,w\,\mathbf e\cdot\mathbf n$: it is the swirl's, and the incidence enters this term only through
$\mathbf e\cdot\mathbf n$, its cosine, which is 1% below 1 at 8°. The wing is run flat, so at 0° the first part is zero and $J$ is the swirl's alone.

| | 0° | 4° | 8° |
|---|---:|---:|---:|
| $J$ measured | 0.162 | 0.185 | 0.181 |
| $J$ computed, scaled as above | 0.230 | 0.271 | 0.293 |
| Computed less measured | 0.068 | 0.087 | 0.111 |
| Growth from 0°, measured | | 0.023 | 0.019 |
| Growth from 0°, computed | | 0.042 | 0.063 |

- **The swirl's part** is 0.068 too high at 0°, or 42%.
- **The part that grows with the incidence** is too high as well. From 0° to 8° the computed $J$ grows by 0.063 and the measured
  one by 0.019. So of the 0.111 at 8°, 0.068 was there at 0° and 0.044 came with the incidence. This split of the measured $J$ takes
  the measured swirl's part to stay the same from 0° to 8°. That was not measured: the profiles are from 4° only.
- **Where.** From 0° to 8°, before the scaling, the three inboard rows gain 0.706 in section lift against 0.631 measured, 12% too
  much, and the three outboard rows 0.640 against 0.611, 5% too much. The four rows outside the slipstream, from 74.8% to 91.9%,
  gain 0.433 against 0.428, 1% too much. So the wing outside the slipstream answers the incidence as measured, and the wing inside
  it answers too strongly, more so inboard.

The part that grows with the incidence is not the swirl's, so a swirl recovery factor would not remove it. Its cause is not known. It may lie in the
jet of the [first sections](#the-edge-of-a-jet) of this chapter, which is checked against Lan's method and the slender limit but against
no measurement, in the profiles of 4° used at every incidence, or in the slipstream's tilt and its change by the wing, which are
left out. The numbers above come from `verification/wing/wing-prowim.csv`, the table behind the figure.

Three assumptions bear on it, and each is reported rather than removed:

- The profiles were measured at 4° only and are used at 0° and 8° too.
- They were measured 139 mm ahead of the leading edge, where the wing's own upwash is already in the measured swirl, and the
  lattice counts that upwash again. It is upward on both sides of the axis, so it cancels in $J$, but it raises the rows inside the
  slipstream.
- The innermost measured point of the outboard total pressure is at 0.509 R, at 220 Pa, because the open circles nearer the hub are
  hidden under solid ones. Held inward, that side has +220 Pa near the hub where the inboard side has −48 Pa. With the hub at the
  free stream instead, $J$ moves by 6 to 14 points, so the points near the hub matter.

## What this does not show

- Agreement of the propeller's effect with PROWIM: the jump across the slipstream is 42% to 62% too high, against 20%. The
  swirl's part is 42% too high, and the part that grows with the incidence is too high for a reason that is not the swirl.
- A propeller from its thrust and torque. The slipstream comes from measured profiles, and there is no nacelle, no change of the
  slipstream by the wing, no tilt at incidence, and no swirl recovery by the wing.
- Two propellers turning the same way, as on the ATR 42: the mirror image's swirl is mirrored.
- Boundary layers in the slipstream, where the strips meet a higher Reynolds number.
- Drag, moments and the far field with a slipstream. They are not checked, so `aero-wing` writes them as null.
- Wings with dihedral or a change of twist across a jet, sideslip, compressibility and thickness. The program refuses them.
- The load of the lattice on the [measured wing](10-validation.md) is about 7% too high for a reason we do not know, so no load
  here is validated.

## Code and checks

`src/slipstream.cpp`, `include/aero/slipstream.hpp`, the cut strips in `src/wing.cpp`, `apps/aero_wing.cpp`, `tests/cpp/slipstream.cpp`
(the panel against point sources, the strips at the cuts, equal speeds against the lattice alone, the mirror image and the refused
layouts, and the profile's sides, image and refused forms), `tests/python/test_wing.py`, `verification/wing/slipstream.py`,
`verification/wing/lan1974.py`. The propeller: `python/aeroflow/propeller.py`, `tests/python/test_propeller.py`,
`verification/wing/prowim.py` (the test `wing-prowim`), `verification/wing/veldhuis2005.py` and `prowim-slipstream.csv`.
