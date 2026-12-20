# 13. Several surfaces

An aircraft has more than one lifting surface, and each one moves the air the others fly in. The wing's wake pushes air down at the
tailplane, which takes lift off it and decides how stable the aircraft is. This chapter puts several [vortex lattices](11-finite-wings.md) into one flow. The program is
`aero-aircraft`, with its own [guide page](../guide/aircraft.md).

```mermaid
flowchart LR
    A["Sections and panels<br/>of each surface"] --> B["Turn it and move it<br/>to its place"]
    B --> C["One matrix: every horseshoe<br/>at every control point"]
    J["Join the end of a fin<br/>to a tailplane or wing"] --> C
    W["Factor for the wakes<br/>of separate surfaces"] --> C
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

![Downwash behind an elliptic wing with and without the factor, the drag two wings cause on each other, and the load of a fin with and without a tailplane](../figures/aircraft-surfaces.png)

A wake is a smooth sheet. The lattice replaces it by one vortex line behind every strip edge. From afar the two are the same, but next to a line the velocity grows
as $1/d$ with the distance $d$. A control point of the tail that happens to lie there would see a velocity that has nothing to do with the sheet's. Within one surface this
does not happen, because the control points lie in fixed places between the lines. Between surfaces it depends on incidence, sideslip and position.

The velocity of every line in the wake of *another* surface is therefore multiplied by

$$
f(d)=1-(1-2u)\,e^{-u},\qquad u=\frac{d^2}{s^2},
$$

with $s$ the mean width of the strips beside the line and $d$ the distance to the line itself, not to its extension. The lines on the surfaces themselves keep their full velocity.

**Why this factor.** Take a flat sheet whose strength varies as $e^{iky}$. At the sheet, the velocity square to it is the sum over the lines of their strength over
$2\pi(y-y_j)$. The Fourier transform of $1/y$ is $-i\pi$ times the sign of $k$. With the factor it becomes the same times

$$
\operatorname{erfc}\kappa+\frac{2\kappa}{\sqrt\pi}\,e^{-\kappa^2}=1-\frac{4\kappa^3}{3\sqrt\pi}+\dots,\qquad \kappa=\tfrac12|k|s .
$$

- For a load that changes over many strips, $\kappa$ is small and the error is of third order in $s$. The simpler factor $1-e^{-u}$ leaves
  $\operatorname{erfc}\kappa$, with an error of first order. In a trial with 40 strips it missed the downwash in the plane of the wake by 4%, and this one by 0.1%, both over the inner 60% of the span.
- The gaps between the lines appear as a ripple with $k=2\pi/s$, so $\kappa=\pi$. There the expression is only $2\times10^{-4}$. The unit test takes a row of lines whose strength
  grows with $y$. Its ripple follows from the slope of the expression at $\kappa=\pi$ instead, and the test compares it with that.

Above and below the sheet the factor is not as good. There its error is of first order in $s$ too, so it halves with the width of the strips. It is largest about half a strip width from the sheet.
With 40 strips it is 2% to 3% of the downwash in the plane of the wake over the inner 70% of the span. **Towards the tips of the wing that sheds the wake it is much larger**: 10% at 90% of the
semispan and 28% at 96%. A tailplane behind the middle of a wing does not get there. Two surfaces with their tips behind each other do. Beyond about three strip widths the factor is 1.

## A fin that ends on another surface

The top of a fin often lies on a tailplane, and its foot on a wing or a body. The fin then does not lose its load at that end, because the pressure difference across it carries on
as a difference between the two halves of the other surface. In the lattice the last line of the fin and the middle line of the tailplane lie on each other, with strengths that nearly cancel.

That only works if every point feels both lines alike. So a vertical surface can be *joined* to another one:

- Its end takes the panel corners of the strip edge that it lies on: the nearest along the span, of those that fit. The two share one line there, and behind it one line in the wake.
- This also holds when the tailplane is turned. The fin's end then follows it, forward and up, and no gap opens. The free end of the fin stays where it is, and the corners in between take a share
  of the shift in proportion to their height. The rows of the fin stay straight, so its strips never cross. Control points and normals follow from the moved corners.
- Joined surfaces act on each other without any factor, as if they were one.

For this the leading and the trailing edges of the two must meet at the joint within 5% of the chord, with the same number of panels along the chord. The other surface may have camber and a little twist.
The fin may not: its end takes the corners of the other surface, so a shape of its own would be lost there. The program refuses a fin if the joint turns any of its panels by more than 0.5° while all settings are zero. A shift of the whole end does not count.
That also rules out a fin that leans on a surface with camber.

It refuses a setting that changes the height of the fin by more than half, and surfaces that touch, overlap or pass through each other without being joined to each other. It finds contact by intersecting the rows and strip edges of one
surface with the panels of the other, also within one plane, with the ends of the fin made 1% of the chord longer. A later review found fins that were joined one strip beside the tip, and flat fins that were refused without a reason. Both are corrected.

**An exact load to test it.** Far downstream, the flow across the stream about a fin on an endless plate is half of that about the fin and its mirror image. For an elliptic load
$\Gamma=\sqrt{1-z^2}$ on a fin of height 1, the potential on the plate gives the plate the load

$$
\Gamma(y)=\pm\tfrac12\left(\sqrt{1+y^2}-|y|\right),
$$

with the jump of 1 at the foot that the fin needs. The drag is half that of an elliptic wing of span 2, so $D_i=\pi\rho/16$.

**What went wrong before.** The first version had no joints, and the factor acted on every line of another surface. Its limits were all met. A review then cut a fin in two, and the halves together had
6% to 15% less side force than the whole, also with more strips. The factor weakened one of the two lines at the cut and not the other. The factor also acted on the lines across the stream, where it has no meaning, and changed the
lift of two wings half a chord apart by 6%. Both are corrected, and both are now checked.

A second review then found that the joint itself was wrong for a tailplane at a large setting. The strips moved up and down with it but not forward, and at 15° with 24 strips they crossed
the joint. The lift on the lattice came out more than twice too large, while the far field looked right. It also found fins that passed through another surface unnoticed. Both are corrected and checked too.

A third review found that the loads of single joined surfaces did not settle, though the totals were right ([below](#the-force-on-a-shared-edge)). And the corrected joint accepted fins with camber or twist of their own and flattened them, which took 30% to 50% of the
side force that their shape gives. Such fins are now refused.

## Loads

The force on each surface is the sum over its own bound and chordwise lines, as in [chapter 11](11-finite-wings.md#forces-in-the-near-field), with the velocity of all surfaces. Moments are about one common point.
All coefficients use one area, chord and span.

### The force on a shared edge

On the edge of a joint each surface has a line. The strengths are large and nearly cancel, and the velocity across the edge grows as the strips beside it get narrower. If each surface is charged with the force on its own line, the two forces grow too, in opposite
directions. An upright winglet on a wing at 5° got a side force coefficient of 0.0142, 0.0167 and 0.0208 with 8, 16 and 32 strips, and even a lift, which pressure on an upright plate cannot give.

The two lines are really one, and only their net strength has a meaning. So the program adds up the forces on all lines of the edge, and gives every surface a share in proportion to the number of strips it has beside the edge: two for a surface that
goes on across it, and one for a surface that ends there. The side force of the winglet is then 0.0095, 0.0096 and 0.0097. The sum is the same as before, so the forces and moments of the whole aircraft do not change.

How to divide the force is a choice. It matters less with narrower strips, because the force on the net line shrinks with them.

### Far downstream

Far downstream all wakes cross one plane. With $\Gamma_j$ the circulation of strip $j$ and $w_j$ the velocity that all wakes together induce square to its trace,

$$
D_i=-\tfrac12\,\rho\sum_j\Gamma_j\,w_j\,\Delta s_j ,
$$

over the strips of all surfaces. This plane does not know where along the stream the surfaces are, so at fixed circulation neither does the total drag. That is Munk's stagger
theorem. It also means that the far field gives no drag for a single surface.

## Results

The limits were set by the developer and committed before the program was written ([`limits.md`](../../verification/aircraft/limits.md)). Those of the last twelve rows were added after the three reviews,
each time before the program was changed. Most of those results were roughly known from trials in Python, but not those of the fin on a plate, the canted fin, and the fin and tailplane of the example. The owner has not reviewed any limit.
`verification/aircraft/surfaces.py` checks all but the first and the last, as the CTest `aircraft-surfaces`. The refused layouts are in `tests/cpp/aircraft.cpp` and `tests/python/test_aircraft.py`.

| Check | Result | Limit |
|---|---|---|
| `aero-wing`, 17 cases, against the program from before | identical | identical |
| Cranked, cambered wing alone, also in sideslip: every load against `aero-wing` | $3\times10^{-16}$ | $10^{-12}$ |
| Setting angle against the same angle in incidence | $3\times10^{-15}$ | $10^{-10}$ |
| Fin alone in sideslip, against a flat wing at that incidence | $3\times10^{-16}$ | $10^{-10}$ |
| Two wings 10,000 spans apart, against separate runs | $9\times10^{-10}$ | $10^{-6}$ |
| Wing, tailplane and fin at incidence and sideslip, against an independent lattice: circulation | $9\times10^{-16}$ | $10^{-10}$ |
| The same: forces and moments | $6\times10^{-14}$ | none |
| Two elliptic loads 0.1, 0.2 and 0.5 spans apart in height: drag from each other, against Prandtl's integral | $2\times10^{-6}$ | 1% |
| Tail 1 to 10 spans behind the wing at fixed circulation: far-field drag | identical | $10^{-12}$ |
| The same: near-field minus far-field drag, change | $2\times10^{-6}$ of the drag | 2% |
| Downwash 20 spans behind an elliptic wing, against $2C_L/(\pi A)$ | +0.8% | 2% |
| The same, tail moved through the wake, against the continuous sheet | 2.7% | 4% |
| The same with the tail across a vortex line | 2.6% | none |
| Fin cut in two and joined, against the whole fin: every load | $4\times10^{-16}$ | $10^{-10}$ |
| Fin with an elliptic load on a wide plate: far-field drag, against $\pi\rho/16$ | +1.7% | 2% |
| Two wings half a chord apart: lift with 40 strips, against 160 | −0.007% | 0.5% |
| Example in sideslip, four times the strips on the fin: lift, side force, moments | 0.6% | 2% |
| The same with all strips doubled | 1.5% | 3% |
| Tailplane at 15° and −15° with its fin in sideslip, 12 to 48 strips on the fin: lift on the lattice, against the far field | 0.6% | 3% |
| Fin on a wing with 2% camber, 4 panels along the chord against 8: side force, and circulation at the foot | 0.3% | 3% |
| Fin with 45° of cant on a plate at 5°, against the independent lattice with normals from the moved corners | $8\times10^{-16}$ | $10^{-10}$ |
| Upright winglet on a wing at 5°, 8 to 32 strips and 4 to 8 panels along the chord: its side force | 2.2% | 5% |
| Example in sideslip, up to four times the strips on tailplane and fin: side force of the fin, lift of the tailplane | 1.7% | 5% |
| The same cases: forces of the surfaces added up, against the whole | $1\times10^{-16}$ | $10^{-12}$ |
| Fins with camber or twist at the joint, and surfaces that touch, overlap or pass through each other | refused | refused |

Two rows have no limit in `limits.md`. The script holds both to the limit of the row above. The last one was added after the first run. In the middle of the span the wing sheds
nothing, so the row above it would be met without the factor $f$ as well (1.3%). Across a line the error without it is 72% at one of the heights, and it would grow without bound for a point on the line.
These rows do not show that the width $s$ has to be that of the nearest strips. One mean width for the whole wing would meet them too.

The result for the fin on a plate is first order in the width of the strips: 0.9% and 0.5% with strips half and a quarter as wide. In the example in sideslip the side force on the lattice is 2.5% below that from the
wakes. Most of that is not an error of the panels, and it halves with the angles, because straight wakes are not free of force.

**Two weak points.**

- *The near field of a fin on a lifting surface.* The bound lines of the fin stand right above those of the other surface. With more strips but the same number of panels along the chord, the side force on the
  lattice grows away from that of the wakes. For a fin on a wing at 8° with 4 panels along the chord it is 6% too large with 12 strips on the fin and 10% with 24. With 24 strips it falls to 6% with 8 panels along the chord and 5%
  with 16. The far field settles.
- *The far-field drag where a fin crosses a wake.* In sideslip the fin of the example stands in the wake of the wing, and far downstream the two wakes cross. The induced drag there depends on the strips. At no incidence and 2.5° of
  sideslip it lies between 0.0028 and 0.0035, while the near field gives 0.0033 to 0.0034. At 4° and 5° of sideslip it lies between 0.0161 and 0.0165. The two checks of the example with more strips leave out the drag for this reason.

The independent lattice is written in Python from vortex rings. It shares the choice of the lines, the factor $f$ and the joints with the program, so it cannot show that those are right. Its
agreement shows that both solve the same equations. The checks of the drag between two loads and of the downwash use formulas for continuous sheets instead: for the downwash the flow
about a flat plate in the plane far downstream, and for the drag its integral over the other wing's load. The factor of that integral is 0.656, 0.484 and 0.232 at gaps of 0.1, 0.2 and 0.5
spans. Prandtl's table gives 0.655, 0.485 and 0.230.

**On the example aircraft** the wing takes 47% of the lift off the tailplane at 4°. The pitching moment about a point near the wing's quarter chord falls by
0.674 per unit of lift with the tail, and by 0.002 for the wing alone, from 0° to 4°. In 5° of sideslip the fin and the tailplane together have 30% more side force than the fin alone.

## Stability and trim

![Pitching moment against lift with and without a tail, and the tail setting that trims the aircraft](../figures/aircraft-stability.png)

An aircraft flies steadily if its lift carries the weight and its pitching moment about the centre of gravity is zero. It is stable in pitch if a gust that raises the
nose causes a moment that lowers it again. The tail provides both.

**Derivatives.** The program gives the change of every load per degree of incidence, of sideslip and of the setting of each surface. The wakes follow the free stream, so the
matrix changes with incidence as well. The derivatives are therefore central differences of two whole solutions, 0.01° to either side. A surface that is joined to another one has no
setting of its own, so it has no derivative with it. It follows the other when that one turns. There are no derivatives with the rates of roll, pitch and yaw.

**Neutral point.** Let $M$ be the pitching moment about the reference point and $F_z$ the force along $z$. About a point that lies $d$ behind the reference point the moment is
$M+d\,F_z$. It does not change with incidence if

$$
d=-\frac{dM/d\alpha}{dF_z/d\alpha} .
$$

This is the neutral point. With the centre of gravity ahead of it, the aircraft is stable in pitch. The distance between the two over the mean chord is the static margin.

For a wing with an elliptic load, of lift slope $a$, and a small tail in the middle of its wake, far behind it, theory gives the neutral point directly. The tail alone has the slope $a_t$, on the wing's area. The
downwash takes the share $2a/(\pi A)$ from it, with $a$ per radian and $A$ the aspect ratio, so

$$
d=\ell\,\frac{a_t'}{a+a_t'},\qquad a_t'=a_t\left(1-\frac{2a}{\pi A}\right),
$$

measured from the neutral point of the wing to that of the tail, a distance $\ell$ behind it. Other loads give another downwash: with a rectangular wing of aspect ratio 11 the program's shift is
12% larger than this formula.

**Trim.** Two conditions, the lift and zero pitching moment, fix two angles: the incidence and the setting of one surface. Newton's method finds them, with central differences for its
2 by 2 matrix. It starts at no incidence and the setting in the case. It stops when the next correction of both angles is below $10^{-10}$ degrees, and gives an error if it finds no such state.
In sideslip the side force and the rolling and yawing moments stay as they are. Only lift and pitching moment are balanced.

The limits were committed before the code ([`stability-limits.md`](../../verification/aircraft/stability-limits.md)). The developer set them, and the owner has not reviewed them.
`verification/aircraft/stability.py` checks all but the first, as the CTest `aircraft-stability`. The last four rows were added after a review. It had found that in sideslip the derivatives with
the settings and the trimmed setting changed with the number of strips on the fin, because of the [joint between fin and tailplane](#a-fin-that-ends-on-another-surface) as it was then.

| Check | Result | Limit |
|---|---|---|
| Cases without the new fields, 5 of `aero-aircraft` and 17 of `aero-wing` | identical | identical |
| Derivatives of the example with fewer panels, against differences of the independent lattice: largest difference over the largest derivative with the same variable | $3\times10^{-7}$ | $10^{-6}$ |
| Pitching moment about the neutral point, from new runs: slope over the slope of the lift | $2\times10^{-5}$ | $10^{-4}$ |
| Trimmed state, run again: lift and pitching moment | $3\times10^{-16}$ | $10^{-9}$ |
| Elliptic wing alone: neutral point from its quarter-chord line | −0.1% of the chord | 1% |
| Elliptic wing of aspect ratio 20: shift of the neutral point by a small tail, against the formula above | −0.2% | 2% |
| Wing with 5° of dihedral: rolling moment from sideslip, against the lifting line | −2.4% | 3% |
| Fin alone: yawing moment from sideslip, against side force times distance | $5\times10^{-9}$ | 0.1% |
| Example in sideslip, 48 strips on the fin against 12: change of lift and pitching moment with the tail setting | $2\times10^{-5}$ | 2% |
| The same: change of lift with the tail setting, near field against far field | 0.3% | 2% |
| The same, trimmed: tail setting | 0.006° | 0.02° |
| Trim in millimetres with a reference of 1, against metres: tail setting | $2\times10^{-15}$° | $10^{-6}$° |

The second of these rows shows that the differences are taken rightly. Both lattices share their lines, so it says nothing about the loads themselves. Over its own size, the far-field drag with sideslip
misses $10^{-6}$ ($7\times10^{-6}$), because of the step of 0.01°: with the same step the two lattices agree to $2\times10^{-11}$ there.

**On the example aircraft** the neutral point lies 0.68 mean chords behind the reference point, which is near the wing's quarter chord. For the wing alone it lies 0.004 chords behind it. To fly
at a lift coefficient of 0.5 the tailplane has to be turned down by 1.2°, and it then pushes down with 1.6% of the lift. A real aircraft of this shape has a much smaller margin: its fuselage,
nacelles and propellers all move the neutral point forward, and none of them is here.

## What this does not show

- Agreement with a measured aircraft. No measurement has been compared yet, and the load of the lattice on the [measured wing](10-validation.md) is about 7% too high for a reason we do not know.
- The position of a real wake. It sinks behind the wing by its own downwash and rolls up at the tips. Here it is straight along the free stream.
- Thickness, boundary layers and compressibility with several surfaces. The program refuses them.
- A fuselage, nacelles or propellers.
- The boundary layers in the corner between two surfaces.

## Code and checks

`src/aircraft.cpp`, `include/aero/aircraft.hpp`, `apps/aero_aircraft.cpp`, `python/aeroflow/aircraft.py` (the independent lattice and the continuous wakes),
`tests/cpp/aircraft.cpp`, `tests/python/test_aircraft.py`, `verification/aircraft/surfaces.py`, `verification/aircraft/stability.py`, `verification/aircraft/view.py`.
