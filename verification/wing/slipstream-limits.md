# Limits for the slipstream of a propeller

Agreed with the owner on 21 December 2026 ([issue #81](https://github.com/khalilsb/Telltale/issues/81)) and committed
before any of the code was written. The developer proposed them from trials outside the repository, and the owner approved them.

The work comes in two pieces, each with its own pull request, both in `aero-wing`:

1. A round slipstream of uniform speed, with its edge. The tube lies along the free stream, without swirl or contraction.
2. The propeller: an actuator disc with thrust and torque, or with measured profiles of total pressure rise and swirl. The slipstream
   contracts, and the swirl changes the incidence. Then the comparison with PROWIM.

The boundary layers in the slipstream (higher speed and Reynolds number on the strips behind a propeller) are left for a later issue.

## The model of the edge

Inside the slipstream the onset speed is $U_j$, and outside it is $U$. Write $\psi = U\varphi$ with the local onset speed, so that
$\psi = -p/\rho$ on both sides. Then the two linear conditions at the edge are:

- the pressure is the same on both sides, so $\psi$ is continuous;
- the flow is parallel to the edge on both sides, so $\psi_n/U^2$ is continuous.

That is a dielectric with permittivity $1/U^2$, and one layer of sources on the tube is enough. The wing's vortex lattice is solved in
$g = U\Gamma$, the lift per unit density and span, with $\psi_n = -U^2\alpha$ at its control points. The strengths of the wing's panels
and of the tube's panels are the unknowns of one linear system. With $U_j = U$ the sources vanish, and the lattice is that of today.
Wherever the wing crosses the edge, a strip edge lies on the cut.

Trials before these limits (a flat wing through a tube, semispan 3 radii, chord 1 radius, $(U_j/U)^2 = 1.6$): equal speeds gave the
same lift to 4e-13; a tube 16 spans wide around the wing gave the lift times $(U_j/U)^2$ within 4e-5; a small wing in a round jet gave
the classic corrections of a circular open jet and closed tunnel within 2.0% and 1.1%; the lift added by the slipstream was 23.68% to
23.90% over nine choices of strips, tube panels, chordwise panels and tube length.

(Corrected on 21 December 2026, after the code was written. The source panels of the trials had the wrong sign in the part of
their velocity that lies in the panel's plane. The classic corrections came from a trial with point sources and stand. The
lift added and the wide tube came from the faulty panels. With the sign corrected, the wing through the tube adds 14.9% of its
lift, from 14.88% to 15.00% over six choices, and the wide tube gives -5e-4, -1e-4 and -3e-5 at 4, 8 and 16 spans. The fault
showed when the code was compared with the exact load of the slender-body limit, a check the trials did not have. No limit
was changed.)

## Supported layouts

- Round tubes along the free stream, crossing the wing. Several tubes, if they do not overlap.
- Refused: tubes that overlap or touch, and a tube whose edge crosses the wing within one strip width of a tip.

How piece 1 makes these precise, written before the code (21 December 2026; approved by the owner when #95 merged):

- **Where a tube lies.** A tube is given by the span position $y_j \ge 0$ of its axis, its radius and its speed. One at
  $y_j > 0$ has its mirror image at $-y_j$, as the wing has, and one at $y_j = 0$ lies on the middle of the wing. The axis runs
  along the free stream through the wing's trailing edge at $y_j$, so the wake of the wing lies in the tube's middle plane, and
  the tube's panels have edges in that plane. The tube starts a given length ahead of the leading edge there and ends a given
  length behind the trailing edge, as Lan's does.
- **How a tube meets the wing.** Both edges of the tube, $y_j \pm R$, cross the wing at least one mean strip width $b/n$ from a
  tip, with $n$ the strips across the span. Or the wing lies wholly inside the tube, which then has $y_j = 0$. A tube with one
  edge on the wing, a tube beside the wing, and tubes (mirror images included) whose edges are less than $b/n$ apart are
  refused. Across a tube the trailing edge must be at the height of the axis, so the wing may have neither dihedral nor a change
  of twist there.
- **Strips.** Cosine spacing only. The span is cut at the edges of every tube, and each piece has cosine spacing of its own, so a
  strip edge lies on each cut. The strips are shared among the pieces in proportion to their lengths, at least two in each.
- **Inside or outside.** A strip is inside a tube if its middle is, and all its panels then meet the tube's speed.
- **Refused with a tube:** a Mach number, thickness, boundary layers, sideslip, a prescribed circulation, `sections`
  spacing, and the output of every panel. No check here covers them.
- **What is written.** The lift, and for each strip its lift, circulation and the speed it meets; for each tube its largest
  source. The drag, side force, moments, root bending, span efficiency and the far field are written as null: no check here
  covers them.

## Piece 1: the edge of the slipstream

| Check | Limit |
|---|---|
| Cases without a slipstream: output of `aero-wing` | byte-identical |
| Equal speeds inside and outside | lift equal to that without a tube within 1e-12, sources zero |
| A wing deep inside a tube 16 spans wide: lift over $(U_j/U)^2$ times the lift without the tube, minus 1 | below 1e-3 |
| A small wing in the middle of a round jet: correction of the incidence, against $-1/8$ (open jet, $\lambda = 1$) and $+1/8$ (closed tunnel, $\lambda = -1$), finest panels | within 3% |
| A wing through a tube, $D/c = 2$: lift added by the slipstream, with strips, tube panels, chordwise panels and tube length each doubled | spread of at most 1% |
| The same on Lan's case, $D/c = 0.6$ | spread of at most 2% |
| Lan's case against fig. 5.3 of Lan (1974): $\Delta l/\Delta l_{st}$ at $y/R_j$ = 0.15, 0.5, 2.0, 2.67 and 3.5 | within 0.015 absolute |
| The same at $y/R_j$ from 0.85 to 1.45, where the curve falls steeply | reported, no limit |

Here $\lambda = (U_j^2 - U^2)/(U_j^2 + U^2)$.

**Lan's case.** C. E. Lan, *An analytical investigation of wing-jet interaction*, NASA CR, University of Kansas, April 1974
(NTRS 19740013520), section 5.3, case 1, fig. 5.3. A wing of aspect ratio 5.25 with a centred jet, $D/c = 0.6$,
$\mu = V_0/V_s = 0.735$, so $(U_j/U)^2 = 1.851$. There is no rotation, and the jet lies along the free stream. Lan's jet runs from 30 chords ahead
of the wing to 10 behind it. $\Delta l_{st} = 2\pi\alpha(q_s - q_0)c$ is the increment of strip theory. Lan's method and Rethorst's
solution agree in the figure, to about 0.005 to 0.01. The limit allows for that, for the reading of the scan (about 0.003), and for the
planform. That planform is not stated in the pages read, and **a rectangular wing is assumed**, as the owner agreed. The points are read
from the scan and committed, with Lan's definition of $\Delta l$ checked, before the first run against them.

The points are in `lan1974-fig5-3.csv`, read from the scan by `lan1974.py`. The fits of each marker agree within 0.0013 in
$y/R_j$ and 0.00013 in the ratio, far below the 0.015 of the limit.

**What $\Delta l$ is** (added 21 December 2026; approved by the owner when #95 merged). Lan's list of symbols does not name $l$. His
eqs. 5.3 to 5.5 split the potential in each region into that of the wing alone, scaled by the region's own speed, and the part
the jet adds. Fig. 5.3 divides by $\Delta l_{st} = 2\pi\alpha(q_s - q_0)c$, the load that strip theory adds inside the jet to that of
the wing alone in the free stream, with $q$ the dynamic pressure. So $\Delta l$ is read as the span load (lift per unit span)
with the jet, minus that of the wing alone at the same incidence. With the free stream's speed and density 1 this is
$\Delta l/\Delta l_{st} = (g - g_0)/(\pi\alpha c\,(U_j^2 - U^2))$, with $g$ and $g_0$ the strip's lift per unit span and density with
the jet and without it. The size agrees: a strip of the jet 0.6 chords wide lifts like a wing of aspect ratio 0.6, whose slope
$\pi A/2$ is 0.15 of $2\pi$, against 0.136 at the middle of fig. 5.3.

**Settings.** Lan's theory is linear, so his case is run at 1°. The tube's speed, radius and length are his. The wing alone
$g_0$ comes from the same strips, with a tube of the free stream's speed.

## Review of piece 1

Added on 21 December 2026, after the first run and before the pull request. Approved by the owner when #95 merged.

**What the review found.** In the first code the tube lay along the free stream and turned with the incidence, while the wing
did not. Two things followed:

- The wing's vortices on a cut left the tube's panel edges by $(x_{TE} - x)\sin\alpha$, and at some incidences passed within
  $10^{-3}$ radii of a tube control point. The largest source then jumped, up to ten times its value per degree, and the lift
  added wobbled by about 0.1 point.
- The front control points of the strips inside a tube left the faceted tube at a few degrees, while the strips kept the
  tube's speed. The lift added then stepped. With a chord of 1, a radius of 0.15 and 4 chordwise panels, it stepped from
  2.56% to 2.63% at 7.1°, and from 2.63% to 2.98% at 10.15°.

Every check of the first run was at 1°, and Lan's case also at 4°, so none of them saw this.

**The change.** In linear theory the wing lies in its plane. For what the wing does to the tubes, and the tubes to the
wing, each point of the wing is now moved normal to the free stream and the span, onto the tube's middle plane through the
trailing edge at its axis. Each tube has its own flattened wing, with the trailing edge and the wake. That covers the tubes'
rows of the matrix, their columns, and their part of the velocity in the force.

- The wing's own matrix, the right-hand side and the wake do not change. So equal speeds and cases without a slipstream do
  not move.
- The vortices on a cut lie on the panel edges at every incidence, whatever the sweep of the trailing edge.
- On a cut, the tubes' part of the velocity is taken just to either side, each with its own $1/U^2$, and the two are
  averaged.
- A first version moved each point onto the plane through its own station's trailing edge. The verifier found that a
  trailing edge swept by 18° across a tube then still stepped, from 3.62% to 2.02% of lift added between 10° and 10.6°,
  because the cut lay off the panel edges by $\Delta x_{TE}\sin\alpha$. One plane per tube removes this: the same wing gives
  2.828% to 2.848% from 0.5° to 12°.
- The verifier also found that a tube on the middle with its edge exactly at the tip put the tip's legs on a panel edge. The
  rule on tips now holds on both sides: a tube on the middle whose edge lies within one mean strip width beyond a tip is
  refused too.

**The new program at 0.2° to 12°** (chord 1, radius 0.15, tube 16 × 16) has no steps. The lift added goes smoothly from
2.647% to 2.709%, and the largest source over the incidence stays within 0.5%. At 0.01° the program before the change gives
2.6473%. In Lan's case the lift added is 3.974% at 0.25° and 3.996% at 4°. These numbers were seen before the checks below
were written, so those checks have no limit.

**Added to `slipstream.py`, reported, no limit:**

| Check | Limit |
|---|---|
| Lan's case, base panels: lift added at 4° and 8° over that at 1°, minus 1 | reported, no limit |
| A narrow jet, chord 1, radius 0.15: lift added from 1° to 12°, largest over smallest, minus 1; and the same for the largest source over the incidence | reported, no limit |
| Slender limit at 1° as well as at 0.01°: load added at the middle against the exact one | reported, no limit |

`tests/cpp/slipstream.cpp` adds a regression test for the narrow jet at 0.5° and 7.1°, near the incidence of the first step.
The largest source over the incidence must agree within 1%, and the lift added within 2%. The program before the change misses
the first by 23% and meets the second, with −0.4%. The new program has +0.15% and +0.85%.

**The limits stand.** None was changed. The three that the first run did not meet are still not met:

| Check | First run | With the wing laid flat |
|---|---:|---:|
| Lan's spread | 2.005% | 2.51% |
| Lan's case at $y/R_j = 0.15$ | +0.0236 | +0.0230 |
| Lan's case at $y/R_j = 0.50$ | +0.0183 | +0.0177 |

The spread grew because the first run's 1° carried about 1% of the fault, and that hid part of it. The program before the
change gives Lan's lift added as 4.014% at 1° but 3.974% at 0.01°. The new program gives 3.975% at 1°. With 80, 160 and 320
strips, the new program's lift added is 3.975%, 3.918% and 3.912%. So the spread now shows how far 80 strips are from
converged.

## Reference data

| File | Source |
|---|---|
| `lan1974-fig5-3.csv` | Lan (1974), fig. 5.3: the points of his method, read by `lan1974.py` from the scan of NTRS 19740013520 |
| `prowim-span.csv` | Veldhuis (2005), fig. 6.11: section lift at the 18 rows of taps at 0°, 4° and 8°, propeller on, read from the scan by detecting the markers. For piece 2 |

## Piece 2: PROWIM

L. L. M. Veldhuis, *Propeller Wing Aerodynamic Interference*, thesis, TU Delft, 2005, section 5.3.1 and fig. 6.11: section lift on
the free-stream dynamic pressure at 18 rows of taps, propeller on, at 0°, 4° and 8°. The table is in issue #81.

Our wing alone already carries about 7% too much load on the measured semispan wing, for a reason not yet known. There are no span
loads with the propeller off. So the comparison is of the slipstream's effect, not of the absolute section lift (option ii, chosen by the
owner):

- The rows at 40.8% and 53.0% of the semispan lie beside the nacelle, which is not modelled. They are reported, without a limit.
- **Jump across the slipstream:** $J$ = mean section lift of the rows at 31.4%, 34.4% and 37.7%, minus that of the rows at 56.1%,
  59.3% and 62.3%. Measured: 0.162 at 0°, 0.185 at 4°, 0.181 at 8°.
- At 4° and 8° the computed section lift is first scaled by the measured mean of the outboard rows at 74.8% to 91.8%, over the
  computed one. This takes the error of the wing alone out. At 0° the outboard lift is close to zero, so there is no scaling.

| Check | Limit |
|---|---|
| Thrust found from the profiles of total pressure rise, against the stated $T_c = 0.168$ | reported |
| $J$ at 0°, 4° and 8° | within 20% of the measured value |
| Every row, scaled as above | reported, no limit |

The profiles of total pressure rise and swirl (fig. 6.60) were measured at 4° only. Using them at 0° and 8° is an assumption, and the
results will say so. The open circles there are the measurements, and the solid ones a fitted function. Only the measurements are used,
read from the scan and committed before the first run. No swirl recovery factor or other tuned number is used.

Every result is reported whether or not it meets its limit, and nothing is tuned to it.

### Piece 2: the model, written before the code

Written on 21 December 2026, before any code or run of piece 2. The choices below are the ones the owner approved that day (one tube
with the profile inside it, each side's own profile, the innermost value held, a straight tube at the wing's radius, measured profiles
only). The way they are made precise, and the limits of the model checks in the next table, are **not reviewed by the owner**.

**The data.** `prowim-slipstream.csv` holds the open circles of fig. 6.60, read by `veldhuis2005.py`: the total pressure rise
$\Delta p_t$ and the tangential velocity $v_t$ at $r/R$ from 0.45 to 0.99, on each side, 63 mm behind the disc, at 4°. Open circles
wholly hidden under a solid marker are missing. The thesis's fitted function is not used. PROWIM, from the notes of piece 1:
semispan 0.640 m, chord 0.240 m, rectangular, untwisted, a symmetric section (so a flat lattice); propeller radius $R$ = 0.118 m, axis
0.300 m from the root, disc 0.2018 m ahead of the leading edge, blades going up on the inboard side; $q$ = 1500 Pa. The density is taken
as 1.2 kg/m³, so $V$ = 50 m/s, which the Reynolds number of 0.8 million on the chord also gives. This is an assumption.

**From the disc to the wing** (in `aeroflow`, with $x$ measured from the disc and speeds over $V$):

1. Thrust: $T = \int \Delta p_t\,2\pi r\,\mathrm dr$ over the disc, for each side as if it held all the way round, and the mean of the
   two sides. The measured radii are taken to the disc by the contraction of step 3. Only the span of the measured points is
   integrated.
2. A uniformly loaded disc of the same thrust: $\Delta\bar p = T/(\pi R^2)$ and $U_\infty = \sqrt{1+\Delta\bar p/q}$, so
   $a = (U_\infty-1)/2$. On the axis the speed is $U(x) = 1 + a\,(1 + x/\sqrt{x^2+R^2})$, which is exact for that disc.
3. Its slipstream has the radius $R(x) = R\sqrt{(1+a)/(1+a(1+x/\sqrt{x^2+R^2}))}$. The tube is a straight cylinder along the free stream
   with radius $R_w = R(x_w)$ and the speed $U_j = U(x_w)$ of step 2, with $x_w$ the distance from the disc to the wing's
   quarter chord at the axis. The edge's condition uses $U_j$. The tube starts at the disc.
4. Inside it, a point at the radius $r$ from the axis gets the profile at $r_m = r\,R(x_m)/R_w$ on its own side, with $x_m$ = 63 mm. Its
   speed is $1 + \bigl(\sqrt{1+\Delta p_t/q}-1\bigr)(1 + x_w/\sqrt{x_w^2+R^2})/2$. The swirl keeps $r v_t$ along each stream tube, so at
   the wing $v_t\,r_m/r$, over $V$. The swirl is upward on the side where the blades go up and downward on the other.
5. Inside the innermost measured point on each side, and beyond the outermost one up to $R_w$, the value at that point is held.

The point at 0.457 R is the innermost on three of the profiles, but on the outboard total pressure it is at 0.509 R, at 220 Pa:
the open circles between are hidden under solid ones. Held inward, that side gets +220 Pa near the hub where the inboard side gets
−48 Pa. This comes from the reading, not from the measurement, so $J$ is also reported with the hub at the free stream.

Neglected: the swirl's share of the total pressure, $(v_t/V)^2 \le 0.02$ against $\Delta p_t/q \approx 0.7$; the nacelle; the change of
the slipstream by the wing; the slipstream's tilt at incidence. The profiles were measured at 4° only and are used at 0°, 4° and 8°.
They were measured 139 mm ahead of the leading edge, where the wing's own upwash is in the measured swirl, and the lattice counts that
upwash again. It is upward on both sides of the axis. So it changes both sides alike and cancels in $J$, but it raises the rows inside
the slipstream. It is reported, not removed.

**In `aero-wing`.** A tube may carry a profile: radii from its axis, and for each side the speed and the upwash, linear between the
radii and held beyond them. For a tube at $y_j > 0$ the inboard side is $|y| < y_j$, toward the root, on the tube and on its mirror image
alike: the mirror image carries the mirrored swirl, as behind a reflection plate. Two propellers turning the same way, as on the
ATR 42, are therefore not supported. For a tube at $y_j = 0$, which has no mirror image, the inboard side is $y < 0$. A strip inside the tube meets the speed $U$ and the upwash $w$ at its middle. At its control points
$\psi_n = -U^2\,\mathbf t\cdot\mathbf n - U w\,\mathbf e\cdot\mathbf n$, with $\mathbf e$ normal to the free stream and the span, and the force
on its segments is $g\,(\mathbf t + (w/U)\,\mathbf e + \nabla\psi/U^2)\times\mathrm d\mathbf l$. The edge's condition uses the tube's speed
$U_j$. A tube without a profile is the tube of piece 1.

**PROWIM's run.** Tube ahead 0.2018 m (the disc), behind 2.4 m (10 chords). Base counts: 80 strips, 8 chordwise panels, 32 × 48 tube
panels. The section lift on the free stream's dynamic pressure is $c_l = 2g/c$ for each strip, with $g$ = circulation × speed as
`aero-wing` writes them and $V = 1$. It is taken at each row of taps by linear interpolation between the middles of the strips.

**Why the slender check, and not one against twist.** The plan put to the owner compared the upwash with the same wing twisted.
Twist turns the panels and moves them out of the wing's plane, so it differs from an upwash at first order in the twist times the
incidence. The two would agree only at zero incidence, and only to first order. The solution in the cross plane is independent of
`aero-wing`, holds at every incidence in linear theory, and checks every strip. It replaces that comparison.

### Piece 2: checks

| Check | Limit |
|---|---|
| Cases without a profile, with and without slipstreams: output of `aero-wing` against main's | byte-identical |
| A tube with a profile of its own speed and no upwash, against the same tube without a profile | byte-identical |
| Slender limit (piece 1's wing of aspect ratio 0.2, a centred tube of radius 1), tube speed $U_j = 1$, a profile with different sides, each varying with the radius in speed and upwash: the lift the profile adds, and the inboard half's load minus the outboard half's that it adds, each over that of the exact solution in the cross plane, minus 1, at 0.01°, 4° and 8° | each within 2% |
| The same with $(U_j/U)^2 = 1.851$ | each within 3% |
| The same: largest difference of the load the profile adds anywhere, over the largest exact one | reported, no limit |
| A tube at $y_j > 0$ with a profile: the load at $-y$ against that at $y$ | equal within 1e-12 of the largest |
| PROWIM: $T_c$ from the profiles, against the stated 0.168 | reported |
| PROWIM: $J$ at 0°, 4° and 8° | within 20% of the measured value (above) |
| PROWIM: spread of $J$ at 4° when strips, chordwise panels, tube panels around, tube panels along and the length behind are each doubled, over $J$ | at most 5% |
| PROWIM: every row, scaled as above, and the rows beside the nacelle | reported, no limit |
| PROWIM: $J$ with the hub at the free stream (speed 1, no upwash inside the innermost point) instead of held | reported, no limit |
| PROWIM: $J$ with the length ahead doubled (beyond the disc) | reported, no limit |
| PROWIM: $R_w$, $U_j$ and the thrust found | reported |
### First run of piece 2

Run on 21 December 2026, of 6163f54, with the limits above unchanged. **Not reviewed by the owner.**

**A fault in the check, not in the model.** Every slender check gave −2.00, which means the load the profile added was −1.002 to −1.010
times the "exact" one. The solution in the cross plane returns the jump of $\psi$ with the opposite sign to `aero-wing`'s $g$: for the
plain wing at 4° it gives −0.420 at the middle, where the lift is positive. Piece 1 compares sizes (`np.abs`), so it never showed.
Under an upwash of +0.03 inboard it adds −0.034 at $y = -0.5$, where the load must grow. With the sign put right in `prowim.py`, the
first run's numbers give the twelve ratios within 0.16% to 1.0%: 0.21%, 0.25%, −0.85%, 0.28%, −0.93%, 0.37% at $(U_j/U)^2 = 1$ (lift, then
inboard minus outboard, at 0.01°, 4° and 8°) and 0.16%, 0.25%, −1.0%, 0.34%, −0.77%, 0.59% at 1.851. These come from the first run's
values and must be confirmed by the next run. No limit was changed.

**PROWIM** (first run, base counts):

| Check | Result | Limit |
|---|---:|---:|
| $T_c$ from the profiles | 0.1707 (stated 0.168) | reported |
| Uniform disc: $a$, $R_w/R$, $U_j$ | 0.0989, 0.961, 1.189 | reported |
| $J$ / measured − 1 at 0°, 4°, 8° | **+0.416, +0.467, +0.617, not met** | 20% |
| Spread of $J$ at 4° | 4.1% | 5% |
| $J$ with the hub at the free stream, / measured − 1 | +0.275, +0.406, +0.545 | reported |
| $J$ with the length ahead doubled | +0.416, +0.466, +0.617 | reported |
| Largest row difference, scaled, nacelle's rows left out | 0.062, 0.098, 0.121 | reported |

$J$ is 42% to 62% too high, and grows with the incidence. This is what Veldhuis's own lattice showed before he applied a swirl
recovery factor of about 0.5, and no such factor is used here. The three are recorded as known in `prowim.py` and reported at
every run. The hub rule moves $J$ by 6 to 14 points, so the hidden circles near the hub matter. The length ahead does not.
### Second run of piece 2

Run on 21 December 2026, of 46a7373 (the code of 6163f54 and the corrected slender reference of 02eba21), with the limits above
unchanged, through `aero figures --publish wing-prowim`. **Not reviewed by the owner.**

- The twelve slender ratios are as the first run's values gave them with the sign put right, and all are met: 0.21%, 0.25%,
  −0.85%, 0.28%, −0.93%, 0.37% at $(U_j/U)^2 = 1$ (lift, then inboard minus outboard, at 0.01°, 4° and 8°), against 2%, and 0.16%,
  0.25%, −1.0%, 0.34%, −0.77%, 0.59% at 1.851, against 3%. The largest difference anywhere is 1.3% to 2.2% of the largest exact load.
- PROWIM is unchanged from the first run to the last digit recorded: $J$ is +41.6%, +46.7% and +61.7% (known, not met), its spread
  4.1%, $T_c$ 0.1707.
- It took 1553 s against the first run's 978 s, with other work on the machine. The test `wing-prowim` has a timeout of 3600 s.

### Review of piece 2

Written on 21 December 2026, after the second run, before the fix. **Not reviewed by the owner.**

**A strip on the axis took a side by rounding.** A piece of span inside a tube at $y_j > 0$ with an odd number of strips has one
strip whose middle is on the axis, up to rounding. The side test, middle below $y_j$ for the tube and above $-y_j$ for its image,
then gave the strip at $+y_j$ one side and its image the other: on a semispan of 3 with a tube at 1.2 of radius 0.45 and `spanwise`
20, 22, 32, 34 or 36, the circulation on the two axis strips was 0.249 against 0.145, and the loads at $y$ and $-y$ differed by up to 0.10 in
circulation, against the limit of $10^{-12}$ of the largest. In the test added for it the loads differed by 9.5% and 6.3% of the
largest load, at `spanwise` 20 and 32. With both sides' innermost values equal the difference was $4\times10^{-16}$. The test `propeller_profile` had 8 strips in
the tube, PROWIM has 14 (28 doubled), and the slender check's centred tube has an even piece with an edge at 0, so none of the
checks saw it, and none of their results depends on it.

**The rule, from the fix on.** A strip whose middle lies within a quarter of its own width of a tube's axis straddles the axis.
It takes the mean of the two sides' speeds and of their upwashes, each at its own distance from the axis. Every other strip lies
half a strip or more from the axis and keeps the side of its middle. A profile whose sides are equal gives the same bytes as
before, so the byte-identical checks are unchanged. `tests/cpp/slipstream.cpp` adds the case above, at `spanwise` 20 and 32,
under the limit of $10^{-12}$ already set for the mirror image. No limit is changed.

**The byte-identical checks of piece 2** were run by hand on 21 December 2026, against main's program (3897f8a), before the first
run: 15 cases without a profile, with and without slipstreams, gave the same bytes, and 5 cases with a profile of the tube's own
speed without upwash gave the same bytes as the tube without one. The case script was not kept in the repository.

Rerun after the fix, with the program of 9bf0e4b against main's (3897f8a), by the same script: the same 20 cases, all the same
bytes.
