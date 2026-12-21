# 14. A wing in a slipstream

Behind a propeller the air moves faster than the free stream. Where the slipstream crosses the wing the strips meet a higher
dynamic pressure and lift more, but not as much as strip theory says: the slipstream is narrow, and its edge lets the flow around the
wing escape. This chapter puts round jets of uniform speed into the [vortex lattice](11-finite-wings.md) of `aero-wing`, with an
edge that keeps the pressure and the flow direction the same on both sides. The propeller itself, with its swirl and the contraction
of its slipstream, is the next piece of [issue #81](https://github.com/khalilsb/Telltale/issues/81) and is not here yet. The
[guide page](../guide/wing.md#slipstreams) shows how to use it.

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

## What this does not show

- Agreement with a measured wing behind a propeller. That is the second piece, against PROWIM.
- A propeller: no swirl, no contraction of the slipstream, no nacelle, and no change of the jet by the wing.
- Boundary layers in the slipstream, where the strips meet a higher Reynolds number.
- Drag, moments and the far field with a slipstream. They are not checked, so `aero-wing` writes them as null.
- Wings with dihedral or a change of twist across a jet, sideslip, compressibility and thickness. The program refuses them.
- The load of the lattice on the [measured wing](10-validation.md) is about 7% too high for a reason we do not know, so no load
  here is validated.

## Code and checks

`src/slipstream.cpp`, `include/aero/slipstream.hpp`, the cut strips in `src/wing.cpp`, `apps/aero_wing.cpp`, `tests/cpp/slipstream.cpp`
(the panel against point sources, the strips at the cuts, equal speeds against the lattice alone, the mirror image and the refused
layouts), `tests/python/test_wing.py`, `verification/wing/slipstream.py`, `verification/wing/lan1974.py`.
