# 13. Several surfaces

An aircraft has more than one lifting surface, and each one moves the air the others fly in. The wing's wake pushes air down at the
tailplane, which takes lift off it and decides how stable the aircraft is. This chapter puts several [vortex lattices](11-finite-wings.md) into one flow. The program is
`aero-aircraft`, with its own [guide page](../guide/aircraft.md).

```mermaid
flowchart LR
    A["Sections and panels<br/>of each surface"] --> B["Turn it and move it<br/>to its place"]
    B --> C["One matrix: every horseshoe<br/>at every control point"]
    W["Factor for the lines<br/>of another surface"] --> C
    C --> D["Circulation of<br/>all panels"]
    D --> E["Forces and moments<br/>of each surface"]
    D --> F["All wakes far downstream:<br/>lift and induced drag"]
```

## One system for all surfaces

Each surface is built in its own axes, as in chapter 11. It is turned by its setting angle about its own $y$ axis and then moved to its position. A fin is the right half
of a wing, turned up by 90° about the $x$ axis, without a mirror image. Its upper side then faces left.

All panels together must let no air through. With $\Gamma_q$ the circulation of panel $q$ and $\mathbf v_{pq}$ the velocity that its horseshoe of unit
circulation induces at control point $p$,

$$
\sum_q \mathbf v_{pq}\cdot\mathbf n_p\,\Gamma_q=-\mathbf t\cdot\mathbf n_p .
$$

The blocks on the diagonal of this matrix are the surfaces alone. The others are what they do to each other. The wakes leave the trailing edges along the free stream $\mathbf t$, as for one wing.

## A wake that meets another surface

![Downwash behind an elliptic wing with and without the factor, and the drag two wings cause on each other](../figures/aircraft-surfaces.png)

A wake is a smooth sheet. The lattice replaces it by one vortex line behind every strip edge. From afar the two are the same, but next to a line the velocity grows
as $1/d$ with the distance $d$. A control point of the tail that happens to lie there would see a velocity that has nothing to do with the sheet's. Within one surface this
does not happen, because the control points lie in fixed places between the lines. Between surfaces it depends on incidence, sideslip and position.

The velocity of every line of *another* surface is therefore multiplied by

$$
f(d)=1-(1-2u)\,e^{-u},\qquad u=\frac{d^2}{s^2},
$$

with $s$ the mean width of the strips beside the line and $d$ the distance to the line itself, not to its extension.

**Why this factor.** Take a flat sheet whose strength varies as $e^{iky}$. At the sheet, the velocity square to it is the sum over the lines of their strength over
$2\pi(y-y_j)$. The Fourier transform of $1/y$ is $-i\pi$ times the sign of $k$. With the factor it becomes the same times

$$
\operatorname{erfc}\kappa+\frac{2\kappa}{\sqrt\pi}\,e^{-\kappa^2}=1-\frac{4\kappa^3}{3\sqrt\pi}+\dots,\qquad \kappa=\tfrac12|k|s .
$$

- For a load that changes over many strips, $\kappa$ is small and the error is of third order in $s$. The simpler factor $1-e^{-u}$ leaves
  $\operatorname{erfc}\kappa$, with an error of first order. In a trial with 40 strips it missed the downwash in the plane of the wake by 4%, and this one by 0.1%.
- The gaps between the lines appear as a ripple with $k=2\pi/s$, so $\kappa=\pi$. There the expression is only $2\times10^{-4}$. The unit test compares
  the ripple with this value.

Above and below the sheet the factor is not as good. With 40 strips the downwash is up to 3% of its largest value too high, about one strip width from the sheet. Beyond about three strip widths
the factor is 1 and the lines act as they are.

## Loads

The force on each surface is the sum over its own bound and chordwise lines, as in [chapter 11](11-finite-wings.md#forces-in-the-near-field), with the velocity of all surfaces. Moments are about one common point.
All coefficients use one area, chord and span.

Far downstream all wakes cross one plane. With $\Gamma_j$ the circulation of strip $j$ and $w_j$ the velocity that all wakes together induce square to its trace,

$$
D_i=-\tfrac12\,\rho\sum_j\Gamma_j\,w_j\,\Delta s_j ,
$$

over the strips of all surfaces. This plane does not know where along the stream the surfaces are, so at fixed circulation neither does the total drag. That is Munk's stagger
theorem. It also means that the far field gives no drag for a single surface.

## Results

The limits were set by the developer and committed before the program was written ([`limits.md`](../../verification/aircraft/limits.md)). The owner has not reviewed them.
`verification/aircraft/surfaces.py` checks all but the first, as the CTest `aircraft-surfaces`. All were met in the first complete run. A run before it stopped at a mistake in the
script, which compared forces listed in different orders.

| Check | Result | Limit |
|---|---|---|
| `aero-wing`, 17 cases, against the program from before | identical | identical |
| Cranked, cambered wing alone, also in sideslip: every load against `aero-wing` | $3\times10^{-16}$ | $10^{-12}$ |
| Setting angle against the same angle in incidence | $3\times10^{-15}$ | $10^{-10}$ |
| Fin alone in sideslip, against a flat wing at that incidence | $3\times10^{-16}$ | $10^{-10}$ |
| Two wings 10,000 spans apart, against separate runs | $9\times10^{-10}$ | $10^{-6}$ |
| Wing, tailplane and fin at incidence and sideslip, against an independent lattice: circulation | $9\times10^{-16}$ | $10^{-10}$ |
| The same: forces and moments | $3\times10^{-14}$ | none |
| Two elliptic loads 0.1, 0.2 and 0.5 spans apart in height: drag from each other, against Prandtl's integral | $2\times10^{-6}$ | 1% |
| Tail 1 to 10 spans behind the wing at fixed circulation: far-field drag | identical | $10^{-12}$ |
| The same: near-field minus far-field drag, change | $2\times10^{-6}$ of the drag | 2% |
| Downwash 20 spans behind an elliptic wing, against $2C_L/(\pi A)$ | +0.7% | 2% |
| The same, tail moved through the wake, against the continuous sheet | 3.2% | 4% |
| The same with the tail across a vortex line | 3.2% | none |

Two rows have no limit in `limits.md`. The script holds both to the limit of the row above. The last one was added after the first run. In the middle of the span the wing sheds
nothing, so the row above it would be met without the factor $f$ as well (1.3%). Across a line the error without it is 10%, and it would grow without bound for a point on the line.

The independent lattice is written in Python from vortex rings. It shares the choice of the lines and the factor $f$ with the program, so it cannot show that those are right. Its
agreement shows that both solve the same equations. The checks of the drag between two loads and of the downwash use formulas for continuous sheets instead: for the downwash the flow
about a flat plate in the plane far downstream, and for the drag its integral over the other wing's load. The factor of that integral is 0.657, 0.484 and 0.232 at gaps of 0.1, 0.2 and 0.5
spans. Prandtl's table gives 0.655, 0.485 and 0.230.

**On the example aircraft** the wing takes 47% of the lift off the tailplane at 4°. The pitching moment about a point near the wing's quarter chord falls by
0.674 per unit of lift with the tail, and by 0.002 for the wing alone.

## Stability and trim

![Pitching moment against lift with and without a tail, and the tail setting that trims the aircraft](../figures/aircraft-stability.png)

An aircraft flies steadily if its lift carries the weight and its pitching moment about the centre of gravity is zero. It is stable in pitch if a gust that raises the
nose causes a moment that lowers it again. The tail provides both.

**Derivatives.** The program gives the change of every load per degree of incidence, of sideslip and of the setting of each surface. The wakes follow the free stream, so the
matrix changes with incidence as well. The derivatives are therefore central differences of two whole solutions, 0.01° to either side.

**Neutral point.** Let $M$ be the pitching moment about the reference point and $F_z$ the force along $z$. About a point that lies $d$ behind the reference point the moment is
$M+d\,F_z$. It does not change with incidence if

$$
d=-\frac{dM/d\alpha}{dF_z/d\alpha} .
$$

This is the neutral point. With the centre of gravity ahead of it, the aircraft is stable in pitch. The distance between the two over the mean chord is the static margin.

For a wing of lift slope $a$ and a small tail in its wake, far behind it, theory gives the neutral point directly. The tail alone has the slope $a_t$, on the wing's area. The
downwash takes the share $2a/(\pi A)$ from it, with $a$ per radian and $A$ the aspect ratio, so

$$
d=\ell\,\frac{a_t'}{a+a_t'},\qquad a_t'=a_t\left(1-\frac{2a}{\pi A}\right),
$$

measured from the neutral point of the wing to that of the tail, a distance $\ell$ behind it.

**Trim.** Two conditions, the lift and zero pitching moment, fix two angles: the incidence and the setting of one surface. Newton's method finds them, with central differences for its
2 by 2 matrix. It starts at no incidence and the setting in the case. It stops when both conditions hold to $10^{-11}$, and gives an error if it finds no such state.

The limits were committed before the code ([`stability-limits.md`](../../verification/aircraft/stability-limits.md)). The developer set them, and the owner has not reviewed them.
`verification/aircraft/stability.py` checks all but the first, as the CTest `aircraft-stability`. All were met in the first run.

| Check | Result | Limit |
|---|---|---|
| Cases without the new fields, 5 of `aero-aircraft` and 17 of `aero-wing` | identical | identical |
| All derivatives of the example, against differences of the independent lattice | $4\times10^{-7}$ | $10^{-6}$ |
| Pitching moment about the neutral point, from new runs: slope over the slope of the lift | $2\times10^{-5}$ | $10^{-4}$ |
| Trimmed state, run again: lift and pitching moment | $2\times10^{-16}$ | $10^{-9}$ |
| Elliptic wing alone: neutral point from its quarter-chord line | −0.1% of the chord | 1% |
| Shift of the neutral point by a small tail, against the formula above | −0.2% | 2% |
| Wing with 5° of dihedral: rolling moment from sideslip, against the lifting line | −2.4% | 3% |
| Fin alone: yawing moment from sideslip, against side force times distance | $5\times10^{-9}$ | 0.1% |

**On the example aircraft** the neutral point lies 0.68 mean chords behind the reference point, which is near the wing's quarter chord. For the wing alone it lies 0.004 chords behind it. To fly
at a lift coefficient of 0.5 the tailplane has to be turned down by 1.2°, and it then pushes down with 1.6% of the lift. A real aircraft of this shape has a much smaller margin: its fuselage,
nacelles and propellers all move the neutral point forward, and none of them is here.

## What this does not show

- Agreement with a measured aircraft. No measurement has been compared yet, and the load of the lattice on the [measured wing](10-validation.md) is about 7% too high for a reason we do not know.
- The position of a real wake. It sinks behind the wing by its own downwash and rolls up at the tips. Here it is straight along the free stream.
- Thickness, boundary layers and compressibility with several surfaces. The program refuses them.
- A fuselage, nacelles or propellers.
- The flow in the corner between two surfaces.

## Code and checks

`src/aircraft.cpp`, `include/aero/aircraft.hpp`, `apps/aero_aircraft.cpp`, `python/aeroflow/aircraft.py` (the independent lattice and the continuous wakes),
`tests/cpp/aircraft.cpp`, `tests/python/test_aircraft.py`, `verification/aircraft/surfaces.py`, `verification/aircraft/stability.py`, `verification/aircraft/view.py`.
