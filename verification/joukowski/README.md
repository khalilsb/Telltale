# Incompressible lifting-section verification

Run the native case or retain all sensitivity cases in a new directory.

```powershell
.\build\msvc\Release\aero-solve.exe --case verification/joukowski/case.json --out build/my-airfoil
python verification/joukowski/sweep.py build/msvc/Release/aero-solve.exe --out build/my-airfoil-sweep
```

The generating circle is `zeta = -d + (1+d) exp(i theta)` with d = 0.1.
The physical map is `z = b (zeta + 1/zeta)` with b = 1. The chord is 4.03333.
The case uses unit freestream speed, 5 degrees incidence and 512 straight
panels. Both tagged sides terminate at the cusp at x = 2. Each geometry
translation moves the mapped section and its wake together inside the box.

## Discretization and circulation

Cartesian face apertures are clipped against the polygon. A Cartesian row
boundary through the chord line resolves upper/lower connectivity at the
thin trailing edge. Shifted runs insert that line in the translated grid.
The incompressible equation is linear, so two solves on the same cut-cell
graph give the field at zero jump and its response to a unit jump. On a
link crossing the wake, a signed potential-jump correction enters with
opposite signs in the neighboring cells. Rotating the straight cut changes
the potential branch via an integer jump correction in the intervening wedge.
This tests discrete cut invariance for constant circulation.

For this symmetric cusp the vertical velocity just downstream contains a
term proportional to the inverse square root of distance from the tip when
circulation departs from its Kutta value. The solver estimates that
coefficient from two downstream wake-normal velocity samples and solves a
scalar linear equation to cancel it. The pressure and surface integration
use the resulting field. The reference circulation is independently
`4 pi U b (1+d) sin(alpha)`, positive clockwise. Analytic farfield data
are evaluated separately for the two basis problems. The truncated option
uses uniform flow plus the leading circulation potential at the boundary.

The reported outer residual is an upper bound from the basis residuals,
and the imbalance is the absolute combined farfield mass flux. The Kutta
residual measures cancellation of the discrete singular coefficient. Surface
circulation is checked against the integrated computed velocity on a closed
Cartesian contour enclosing the body. The contour uses the jump associated
with each crossed link. Surface
rows contain the side tag, coordinates, generating angle, signed tangential
speed, numerical Cp and conformal-map Cp.

## MSVC Release measurements

| Cells per axis | Cp RMS | Pressure CL | Circulation | Pressure CD |
| ---: | ---: | ---: | ---: | ---: |
| 80 | 0.07860 | 0.59140 | 1.20361 | 0.01873 |
| 160 | 0.04960 | 0.59381 | 1.20330 | 0.00998 |
| 320 | 0.02399 | 0.59552 | 1.20410 | 0.00379 |

Exact circulation is 1.20475, exact lift coefficient is 0.59740 (rounded),
and exact drag is zero. The leading-edge replay below quantifies the
remaining local pressure error for this flow.

At 160 cells per axis, reversing incidence reversed lift and circulation,
and zero incidence gave lift below 1e-8. Moving the body by (+0.37, -0.23)
cells changed pressure CL from 0.59381 to 0.59247. Changing the cut angle
to either +20 or -20 degrees on that mesh changed the reported aerodynamic
quantities by less than 1e-6. Doubling surface panels changed CL by about 0.00004.
At fixed grid spacing with truncated farfield data, expanding the half-width
from 5 to 7.5 moved circulation from 1.11716 to 1.16163. Domain extent
therefore matters even with a circulation term at the farfield.

This case exercises a symmetric incompressible airfoil and a prescribed
constant jump. Coarse/fine wake crossings, independent backend comparison,
compressibility on embedded lifting geometry and viscous feedback remain open.

## Leading-edge reconstruction experiment

```powershell
python verification/joukowski/reconstruction.py build/msvc/Release/aero-solve.exe --out build/my-nose-audit --plots
```

The native `--check-reconstruction` option samples the analytic total potential
at the Cartesian cell centres using the exact Kutta circulation and the same
horizontal potential branch as the reconstructed numerical field. After the
outer solve, it applies both fits to both fields on identical stencils.
`reconstruction.csv` and `surface.csv` share panel order and angle.
The script computes panel-length-weighted RMS over upper panel midpoints
within the first 5% of chord and integrates the control pressures around
the complete polygon for comparison with the native loads.

The new fit estimates positive curvature from adjacent panel turns. In local
coordinates scaled by grid spacing h, it maps the tangent wall to a parabola
with the same curvature through `z = w + (κh/2) w²`. The original harmonic
quadratic basis is evaluated in w. The derivative of this map at the target
is unity. Stencil selection, physical-distance weights, and slip at the panel
midpoint are identical in both fits. The cusp-adjacent panels and nonpositive
curvatures use the flat fit.

| Placement, 320² | Flat, exact field | Curved, exact field | Flat, solved field | Curved, solved field |
| --- | ---: | ---: | ---: | ---: |
| Centered | 0.4282 | 0.1166 | 0.4340 | 0.1243 |
| Shifted (+0.37, −0.23) cells | 0.4097 | 0.1171 | 0.4269 | 0.1475 |

The shift leaves a larger difference between the fitted exact and numerical
fields. For the shifted run, pressure CL changes from 0.58602 to 0.59582
and pressure CD from 0.01826 to 0.00486. The measured mass imbalances are
7.18e-10 centered and 1.39e-9 shifted. These are properties of the common
outer solution used for both fits. [Leading-edge error plot](../../docs/figures/leading-edge-reconstruction.png)

## One-way laminar boundary layer

Run the centered and translated 320 × 320 cases at 5° with 512 geometry panels
and chord Reynolds number 403,333. The driver creates a fresh output directory.

```powershell
python verification/joukowski/laminar.py build/msvc/Release/aero-solve.exe --out build/laminar-run --plots
```

For a single native case add `"boundary_layer": {"method": "one_way_thwaites", "station_stride": 1}`
to the Joukowski case JSON and keep `physics.viscous_interaction` false.
The solver interpolates the forward zero of signed tangential velocity in
polygon arc length. Both branches start there and run towards their respective
trailing-edge sides. A stride of two retains alternate velocity stations
counting from each trailing edge. Geometry and the outer solve use all panels.

The C++ march integrates the fifth power of the piecewise-linear edge speed
in Thwaites' incompressible momentum integral. It evaluates the finite
linear-stagnation limit and stops at the first pressure-gradient parameter
λ ≤ −0.09. A jump in the segment slope can trigger the criterion at a station.
This calculation assumes laminar flow throughout each reported branch.
[Thwaites momentum integral and separation criterion](https://www.cambridge.org/core/journals/flow/article/an-extension-of-thwaites-method-for-turbulent-boundary-layers/A372BFAC4896C1E126A6BC75664DBF69)

`boundary_layer.csv` contains downstream distance, contour arc, edge speed,
momentum thickness, λ and displacement thickness. Dimensional lengths use the
case geometry units. Displacement thickness uses an empirical shape factor
only for −0.10 ≤ λ ≤ 0.10. A blank field signals a station outside that fit.
`boundary_layer.json` records the world coordinates of stagnation, the terminal
condition on each branch, and counts of missing displacement values.
[Shape-factor correlations](https://eprints.soton.ac.uk/366503/1/Thesis_correction_final.pdf#page=71)

| Edge-speed input | Stagnation x/c from leading edge | Upper criterion s/c | Lower criterion s/c | Upper θ/c at s/c = 0.02 | Lower θ/c at s/c = 0.10 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Analytic Joukowski | 0.00655 | 0.1680 | 0.7595 | 5.140e−5 | 2.300e−4 |
| Centered, every station | 0.00827 | 0.0380 | 0.7654 | 5.006e−5 | 2.297e−4 |
| Centered, every second | 0.00844 | 0.1656 | 0.7646 | 5.064e−5 | 2.298e−4 |
| Shifted, every station | 0.00799 | 0.0808 | 0.7502 | 5.630e−5 | 2.290e−4 |
| Shifted, every second | 0.00793 | 0.1691 | 0.7558 | 5.590e−5 | 2.290e−4 |

The reference curve uses the same laminar model with exact mapped edge speed
and independent dense quadrature. Distances s start at each solution's own
stagnation point. The grid translation is (+0.37, −0.23) cells. Lower-side
thickness at the sampled station agrees within 0.5% across the four runs.
Upper-side thickness differs from the reference by up to 9.6%, and the first
criterion is sensitive to station spacing. Agreement at stride two alone
cannot establish convergence. The reported aerodynamic coefficients come
from the inviscid pressure integration. [Momentum-thickness plot](../../docs/figures/joukowski-laminar.png)

## Upper-surface gradient refinement

At 5° with analytic farfield data, run the C++ outer solve, exact-potential
reconstruction replay and one-way march at every panel station. The centered
and (+0.37, −0.23) cell placements use the same solver tolerances throughout.

```powershell
python verification/joukowski/gradient_refinement.py build/msvc/Release/aero-solve.exe --out build/gradient-run --plots
```

| Cartesian grid | Wall panels | First upper criterion s/c, centered | First upper criterion s/c, shifted |
| --- | ---: | ---: | ---: |
| 160 × 160 | 512 | 0.0341 | 0.0561 |
| 320 × 320 | 512 | 0.0380 | 0.0808 |
| 640 × 640 | 512 | 0.1702 | 0.1709 |
| 320 × 320 | 256 | 0.1672 | 0.1729 |
| 320 × 320 | 1,024 | 0.0351 | 0.0181 |
| 640 × 640 | 1,024 | 0.1698 | 0.1504 |

The dense analytic-edge march reaches the criterion at s/c = 0.1680. At
512 panels the near-nose RMS gradient error decreases from 15.70 to 7.24
to 2.85 on centered grids and from 7.11 to 4.37 to 2.10 on shifted grids.
The RMS weights panel-midpoint intervals by arc length and selects intervals
with midpoint x/c between 0.005 and 0.05 on the geometric upper side.
Panel refinement alone at 320² moves both events earlier. At 640² the shifted
1,024-panel event is still 10.5% early. [Refinement and local gradient plot](../../docs/figures/upper-gradient-refinement.png)

The report compares the dimensionless slope (c/U∞) dUe/ds on the interval that
actually triggered the native march. At 320² and 512 panels the centered run
gives −21.71, the same wall fit applied to exact potential gives −24.48, and
the analytic edge speeds give +2.39. At this location the calculated λ reaches
−0.090 while the analytic-edge estimate is +0.0083. The shifted 320² run at
1,024 panels reveals a different error on the interval straddling the geometric
nose. There the solved gradient is −84.24, the exact-field fit gives +105.55,
and the analytic gradient is +78.23. The solved field contributes the sign
reversal in this case.

`upper_gradient.csv` in each case gives matched interval slopes, including
outer-flow samples downstream of the first criterion. `comparison.json`
records terminal arc and chord positions, λ, local slopes and RMS errors.
The analytic λ uses the dense reference thickness at the matched contour
position and the analytic speed difference on the same panel interval. Its
field is null beyond the reference march. Add `--reuse --plots` to regenerate
the report and plot from retained case outputs.

## Wall-fit comparison and attached wall flux

Run the same 12 grid, panel and placement combinations with three wall fits.
The second command transfers the shared-nose runs' mass defects to the wall
pieces inside Cartesian cells using the Python verification implementation.

```powershell
python verification/joukowski/wall_fit.py build/msvc/Release/aero-solve.exe --out build/fit-run --plots
python verification/joukowski/wall_flux.py build/fit-run/tapered_shared_nose --out build/flux-run --plots
```

The optional Joukowski setting `solver.wall_velocity_fit` accepts `original`,
`tapered`, and `tapered_shared_nose`. Both tapered fits multiply
the original least-squares weight by cubic smoothstep factors. The radial
factor falls to zero over the last grid spacing of the 3.5-spacing stencil.
The normal factor rises from zero to one over half a grid spacing from the
panel tangent plane. The shared-nose option lets fluid centres upstream of the
leading edge contribute to panels on either side. The wake branch restriction
still applies downstream. The native reconstruction audit writes the weights,
local basis coordinates and solved and exact potentials for both nose panels to
`nose_stencil.csv`.

| Shifted 320² grid, 1,024 panels | Shared cell centres | Downstream gradient across nose, (c/U∞) dUe/ds | First upper criterion, s/c | Surface Cp RMS error | Pressure lift coefficient |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 0 | −84.24 | 0.0181 | 0.02783 | 0.59583 |
| Tapered | 0 | −102.91 | 0.0183 | 0.02607 | 0.59609 |
| Tapered, shared nose | 20 | +59.97 | 0.1639 | 0.02468 | 0.59615 |
| Analytic edge reference | | +78.23 | 0.1680 | 0 | 0.59740 |

Replaying the two original panel fits on the exact potential gives a gradient
of +105.55. Replacing those samples with their solved potentials contributes
−189.79. With 20 shared centres the corresponding contribution is −4.05.
On the centered 160² grid, however, the shared fit raises the surface Cp RMS
error from 0.04960 to 0.05615. It remains opt-in for boundary-layer studies.
Reflecting both incidence and grid placement at ±5° exchanges the two branch
endpoints and reverses the pressure lift to within 1e−6 in normalized units.
[Wall-fit comparison](../../docs/figures/wall-fit-comparison.png)

The flux audit interpolates the unit-span mass defect ρUeδ* onto wall-piece
endpoints. It splits every panel at Cartesian faces, the stagnation point and
the limits of each valid attached patch. Each CSV row identifies the panel,
cell, downstream interval, endpoint defects and signed flux. Flux leaving the
fluid cell equals upstream defect minus downstream defect. Independent overlap
integration of the station gradients checks each piece. A missing displacement
value splits the input patch. Coverage ends at the last valid attached station.

All 24 branches in the shared-nose sweep had complete attached coverage and
balanced to roundoff. In the shifted 320², 1,024-panel run, integrated
fluid-cell wall flux was −0.008417 on the upper branch and −0.013705 on the
lower branch, in case mass-flow units per unit span. The reported lift and
pressure still come from the one-way outer solve. [Mass defect and wall-normal speed](../../docs/figures/attached-wall-flux.png)

## Prescribed wall flux and one damped update

The optional top-level case field `wall_normal_speed` takes one speed per polygon
panel in geometry length units per unit time. The order follows `surface.csv`
from the upper trailing edge around the nose to the lower trailing edge.
Positive speed points from the body into the fluid. For each wall piece of
length ℓ inside a Cartesian cell, the outward mass flux per unit span is
−ρ uₙ ℓ. The base-potential equation receives this signed contribution, and
the solver recomputes the circulation from the Kutta condition. The velocity
fit imposes the given normal derivative at the panel midpoint. Bernoulli
pressure includes both tangential and normal speeds.

`prescribed_wall_flux.csv` identifies each wall piece's panel, owning cell,
length, imposed speed and integrated mass flux. `diagnostics.json` reports
wall and farfield mass flux separately. Analytic Cp and circulation describe
the impermeable reference airfoil. Forced cases use a matching zero-forcing
run on the same finite box for the pressure and lift comparisons.

```powershell
python verification/joukowski/prescribed_flux.py build/msvc/Release/aero-solve.exe --cells 320 --out build/prescribed-run --plots
python verification/archive/exchange/frozen_update.py build/msvc/Release/aero-solve.exe build/fit-run/tapered_shared_nose --out build/feedback-run --plots
```

At density 1.7, a compact upper-surface defect rises and falls between arc
distances 0.12c and 0.55c downstream of the leading edge. Exact endpoint
differences give each panel's blowing or suction speed. Reversing the profile
reverses the lift increment on both placements. A separate smooth step gives
net wall flux −0.01714167 with matching outward farfield flux. The regression
checks both endpoints of every wall piece against its cell, reconstructs
panel lengths and verifies signed fluxes. [Pressure response](../../docs/figures/prescribed-airfoil-flux.png)

The feedback experiment regenerates the unforced attached boundary layer at
5° for each 320² grid with 1,024 panels. It sums wall-piece fluxes by panel,
applies 25% of the conservative panel mean, solves the outer flow once, and
recomputes the boundary layer for diagnosis. The remainder of the surface
receives zero forcing. A partially covered end panel receives its panel mean.
Downstream separated flow and wake displacement are open modeling tasks.

| Grid placement | Initial CL | Updated CL | Upper criterion s/c, initial → updated | Absolute mass imbalance |
| --- | ---: | ---: | ---: | ---: |
| Centered | 0.59568 | 0.59724 | 0.1784 → 0.1594 | 8.73e−10 |
| Shifted | 0.59615 | 0.59772 | 0.1639 → 0.1243 | 1.33e−9 |

Both outer solutions meet the Kutta tolerance. The shifted upper criterion
moves upstream by 0.0395 chord lengths after a single update. This movement
and the endpoint treatment matter when choosing relaxation for iteration.
[Pressure after one update](../../docs/figures/archive/frozen-update.png)

## Attached fixed-trip studies

The 5° laminar feedback experiments that came before these runs never
converged. They are kept in the [exchange archive](../archive/exchange/README.md).

The coupled campaigns below were run before
[issue #49](https://github.com/khalilsb/Telltale/issues/49), when the layer held the last station's
speed at the cusp instead of continuing it. Their saved results were not rerun, except the one-way
grid study and the coupling-sensitivity study with its two controls. Rerunning the `focal_nose` control at 320² with the change moved lift
and drag by at most 1.1 × 10⁻⁶ of themselves, below every printed digit. Update counts can differ by
a few (18 → 16 on the shifted control), and so can mass gaps near the convergence limit
(1.1 × 10⁻⁶ → 3.0 × 10⁻⁷ on the same run).

### One-way fixed-trip airfoil

The [input case](fixed-trip.json) specifies 1° incidence, chord Reynolds
number four million, a 1,024-panel symmetric Joukowski contour and the
shared nose fit. The native `one_way_fixed_trip` option locates stagnation
from the signed edge velocities. On each side it inserts the trip at
`trip_s_over_c` times the chord along the surface from stagnation. Here
the distance is 0.10c. The march continues the speed of the last two
stations in a straight line to the cusp. The reported pressure loads remain inviscid.

For a single case, use a fresh destination.

```powershell
build/msvc/Release/aero-solve.exe --case verification/joukowski/fixed-trip.json --out build/one-way-trip
```

`boundary_layer.csv` contains the branch, downstream distance, contour
coordinate, speed, momentum and displacement thicknesses, shape factor,
local skin friction and regime. The origin has no local friction value.
`boundary_layer.json` records both trailing-edge states, including mass
defect ρUδ* and momentum defect ρU²θ per unit span. These values provide
inputs for the viscous wake inlet below. The solver reports a
boundary-layer failure when the march leaves its numerical domain.

#### Grid and station sensitivity

The independent conformal map supplies edge speeds from the exact
stagnation angle π + 2α to the cusp limit U∞ cos(α)/(1 + offset). The
same C++ layer model then marches over 4,096 angular intervals per side.
Halving that count changes the terminal outputs by less than 0.001%.
This comparison isolates edge-speed and discretization effects. It cannot
establish the physical accuracy of the prescribed trip or turbulent model.

| Reference at trailing edge | Upper | Lower |
| --- | ---: | ---: |
| s/c | 1.023174 | 1.017327 |
| U/U∞ | 0.908952 | 0.908952 |
| θ/c | 0.00292216 | 0.00252788 |
| δ*/c | 0.00447934 | 0.00375552 |

All 18 combinations of grid, placement and stride marched to both
trailing edges with positive reported friction downstream of stagnation.
The table gives signed differences in terminal θ from the mapped-speed
reference, retaining every panel midpoint. The shifted grid moves by
(+0.37, −0.23) cells.

| Cells per axis | Upper centered | Upper shifted | Lower centered | Lower shifted |
| ---: | ---: | ---: | ---: | ---: |
| 160 | −6.28% | −6.34% | −5.69% | −5.82% |
| 320 | −4.35% | −4.40% | −3.94% | −4.03% |
| 640 | −3.07% | −3.10% | −2.76% | −2.82% |

Keeping every second or fourth midpoint changed terminal θ by at most
0.0065% and δ* by at most 0.0067% relative to stride one. Sampling the
analytic speed on those same panel layouts, including the same stagnation
interpolation and cusp rule, changed θ by at most 0.0079% and δ* by at
most 0.011% relative to the dense reference. At 640² the computed edge
speed remained 0.80–0.90% high at the cusp and δ* was 3.57–4.21% low.
The larger sensitivity is to the computed outer velocity field.

[Velocity, thickness and grid errors](../../docs/figures/tripped-airfoil.png)
show centered stride-one profiles and both placements for the error bars.
The vertical dotted line marks the trip. Completing the march is a
numerical check. Physical attachment and two-way airfoil convergence
remain unverified.

```powershell
python verification/joukowski/tripped.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe --out build/tripped-airfoil --plot docs/figures/tripped-airfoil.png
```

Add `--reuse` to recheck matching saved cases and redraw the figure.
`--quick` runs the 160² regression with strides one and four.

### Viscous wake inlet

The fixed-trip C++ solver writes `viscous_wake.json` and a separate
`coefficients.drag_wake_momentum` in `result.json`. The potential jump
still belongs to the lifting wake. For this sharp cusp the viscous inlet
treats both flows as parallel and sums their dimensional defects per unit
span. Each side uses its own terminal edge speed.

```text
M = Σ ρ Uᵢ δ*ᵢ                 P = Σ ρ Uᵢ² θᵢ
δ*w = Σ δ*ᵢ                 Uw = M / (ρ δ*w)
θw = P / (ρ Uw²)            Hw = δ*w / θw
C_inlet = P / (½ ρ U∞² A)
C_D,estimate = (2 θw / A) (Uw / U∞)^((Hw + 5)/2)
```

Preserving the sum of the displacement thicknesses is a modeling choice
that fixes the common speed for unequal terminal velocities. The
[Squire–Young estimate](https://v0xnihili.github.io/xfoil-docs/analysis/)
here starts at the trailing edge. Applying the relation this early can
be sensitive to pressure recovery and separation. This inlet-only study
omits downstream marching. Treat this coefficient as a diagnostic estimate
of profile drag. Adding the pressure coefficient contribution to it would
double count drag.

| Cells per axis | Inlet coefficient, centered | Inlet coefficient, shifted | Estimated CD, centered | Estimated CD, shifted |
| --- | ---: | ---: | ---: | ---: |
| 160 | 0.0087562 | 0.0087536 | 0.0079432 | 0.0079442 |
| 320 | 0.0088392 | 0.0088371 | 0.0079661 | 0.0079665 |
| 640 | 0.0088907 | 0.0088891 | 0.0079755 | 0.0079757 |
| Mapped speeds | 0.0090056 | 0.0090056 | 0.0079884 | 0.0079884 |

The stride-one 640² estimates are within 0.17% of the same model driven
by mapped velocities. Inlet momentum is still about 1.3% low. The edge
speed bias partly cancels the thickness bias in the extrapolation. This
comparison measures discretization sensitivity, not experimental accuracy.

The replay uses the stored branch data from all 18 airfoil cases. The
largest absolute join residual was 3.5 × 10⁻¹⁸ for mass and zero to
reported precision for momentum. A second check integrates the surface
momentum equation on each side, using separate left and right shear
values at the trip. Integrating τw ds − ρUδ* dU recovered the terminal
momentum defect to within 0.063% across all strides. This checks the
streamwise integral budget. A full force comparison with viscous pressure
loads remains open.

[Grid refinement and wake coefficient errors](../../docs/figures/viscous-wake.png)

```powershell
build/msvc/Release/aero-solve.exe --case verification/joukowski/fixed-trip.json --out build/wake-fixed-trip
python verification/joukowski/tripped.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe --out build/tripped-airfoil --reuse --wake-plot docs/figures/viscous-wake.png
```

Remove `--reuse` and select a fresh output directory to rerun the outer
solves. A replay checks the saved layers with `aero-verify --wake-inlet`
and writes `wake_summary.json`. It leaves the saved solver results intact.

### Fixed-trip feedback

The Python driver alternates native C++ outer and fixed-trip layer
solutions on the 320² grid. It applies half the target-minus-applied wall
speed per step. The unfiltered target is the panel mean of the displacement
defect gradient. The filtered cases apply the conservative C++ smoother
to that target separately on each branch before combining the two pieces
of the stagnation panel. Filter widths are in units of Cartesian spacing h.
The target integrated over the body equals the viscous inlet mass defect
within 10⁻¹². Only the body displacement feeds back to the flow.

| Placement | Width | Final filtered peak / U∞ | Final raw peak / U∞ | Estimated CD |
| --- | ---: | ---: | ---: | ---: |
| Centered | 0.5h | 9.86 × 10⁻⁶ | 0.02664 | 0.0079488 |
| Centered | h | 3.54 × 10⁻⁶ | 0.02981 | 0.0079491 |
| Shifted | 0.5h | 7.65 × 10⁻⁶ | 0.03055 | 0.0079499 |
| Shifted | h | 3.54 × 10⁻⁶ | 0.03533 | 0.0079499 |

All four runs reached the filtered stopping conditions at update 10.
They require three consecutive updates with peak mismatch ≤ 10⁻⁴ U∞,
absolute lift change ≤ 10⁻⁵ and endpoint motion ≤ 0.001c. The driver
records `filtered_only` because the original wall residual still fails.
Panel 411 near the upper trip held the final raw maximum on both grids.
The bands within 0.015c of each trip together accounted for 92.8–97.3%
of the length-weighted squared raw mismatch.

With no filter the centered case met the laminar separation criterion
before or at the trip on update 2. On the shifted grid the residual grew
near the cusp and the Head closure left its domain at update 10. The
failure histories retain the last complete profiles and the solver reason.
The drag plot includes only runs that reached the filtered stopping gate.

[Filtered and raw feedback histories](../../docs/figures/attached-feedback.png)

```powershell
python verification/joukowski/attached_feedback.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/fixed-trip-feedback --plot docs/figures/attached-feedback.png
```

### Unfiltered attached airfoil

At 1° incidence and Re = 4 million, both 320² placements passed the three
consecutive raw wall, lift and endpoint checks above. The calculation used
1,024 surface panels, trip onset at s/c = 0.10 and a prescribed
[transition length](../attached/README.md#prescribed-transition-length)
L/c = 0.01. The shifted grid translates by (0.37, −0.23) cells. The same
outer and layer solvers run on each update. The filter width is zero.

![Unfiltered feedback histories](../../docs/figures/transition-feedback.png)

| L/c | Anderson depth | Centered | Shifted |
| ---: | ---: | --- | --- |
| 0 | 0 | Separation at step 2 | Head failure at step 10 |
| 0.01 | 0 | Passed at step 14 | Head failure at step 10 |
| 0 | 16 | Separation at step 2 | Passed at step 20 |
| 0.01 | 16 | Passed at step 10 | Passed at step 20 |

The centered airfoil needed the finite transition in these runs. On the
shifted grid the raw peak grew near the cusp with ordinary half steps.
[Anderson acceleration](https://epubs.siam.org/doi/10.1137/10078356X)
stabilized that iteration. The Python driver minimizes the Euclidean norm
of an affine combination of panel speed residuals using the current and up
to 16 previous fields. It applies the coefficients to the corresponding
half-relaxed wall fields. Each trial is evaluated with a fresh C++ solve.
The actual unfiltered residual determines acceptance. With only six prior
fields, the shifted peak was still 2.90 × 10⁻⁴ at update 30. For L/c = 0.02,
the centered case passed after 10 plain updates or 8 with depth six,
while the shifted case failed at step 10 or reached 8.17 × 10⁻⁴ at step
30 respectively.

| L/c = 0.01, depth 16 | Raw peak / U∞ | Outer residual | CL | Estimated CD | Integrated mass gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| Centered | 1.354 × 10⁻⁵ | 9.49 × 10⁻¹¹ | 0.1168542 | 0.00789947 | 3.88 × 10⁻⁷ |
| Shifted | 1.338 × 10⁻⁵ | 2.37 × 10⁻¹⁰ | 0.1168586 | 0.00789984 | 1.73 × 10⁻⁶ |

The mass gap integrates target minus applied wall mass flow per span.
It remains finite at the stopping tolerance even though the transfer
itself conserves the target to 10⁻¹². The drag estimate extrapolates the
joined trailing-edge state. These surface-only runs serve as controls
for the downstream test. Grid placement at a single resolution cannot establish
mesh convergence or validate the prescribed transition model.

Run the paired regression in a new output directory. The last flag gives a
nonzero exit code if either placement misses the raw criteria.

```powershell
$solve = "build/msvc/Release/aero-solve.exe"
$verify = "build/msvc/Release/aero-verify.exe"
python verification/joukowski/attached_feedback.py $solve $verify build/transition-airfoil-deep01 --widths 0 --transition-length 0.01 --anderson-depth 16 --steps 45 --require-convergence
```

For the figure, also run the abrupt control above in `build/fixed-trip-feedback`
and the two single-change controls below. The plotting script rechecks
the final three steps of every successful history.

```powershell
python verification/joukowski/attached_feedback.py $solve $verify build/transition-airfoil-01 --widths 0 --transition-length 0.01
python verification/joukowski/attached_feedback.py $solve $verify build/transition-airfoil-deep00 --widths 0 --anderson-depth 16 --steps 45
python verification/joukowski/transition_feedback.py build/fixed-trip-feedback build/transition-airfoil-01 build/transition-airfoil-deep00 build/transition-airfoil-deep01 --plot docs/figures/transition-feedback.png
```

### Downstream wake feedback

The straight viscous wake starts at the joined layer exit and follows the
horizontal chord line. Distance s starts at the cusp. The lifting potential
jump has its own branch cut. Rotating that cut leaves the displacement
source and wake sampling path fixed. The driver uses the same 1°,
Re = 4 million, 1,024-panel case as the surface-only control above.

The C++ march uses the incompressible integral momentum equation with
zero wall shear. With edge speed U and H = δ*/θ, the updates are

```text
H(s)       = 1 + (H₀ − 1) / sqrt(1 + s / Ld)
θᵢ₊₁       = θᵢ (Uᵢ / Uᵢ₊₁)^[2 + (Hᵢ + Hᵢ₊₁)/2]
Mᵢ         = ρ Uᵢ Hᵢ θᵢ
vᵢ,target  = (Mᵢ₊₁ − Mᵢ) / (ρ Δs)
```

The shape law and Ld = 0.05c are **verification assumptions**. The decay
is motivated by the weak-deficit limit of a [plane wake](https://stern.lab.uiowa.edu/sites/stern.lab.uiowa.edu/files/2024-08/Chapter_7%20Free%20Shear_Flows%20-%20Part%202_final.pdf#page=7).
Applying it all the way to the trailing edge needs validation. H and log U
are treated as linear between samples in the momentum integral. The
independent check uses Δlog(ρU²θ) + mean(H) Δlog U = 0. Momentum deficit
is constant in uniform flow and changes with pressure recovery.

Each interval overlaps one or more Cartesian columns. The solver splits
the integrated source between the adjacent cells, with upper weight
h₋/(h₊ + h₋) for center distances h₊ above and h₋ below. The net outward
control-volume flux is −ρv Δs. The wake contributes only the **change** in
mass deficit. The surface target already accounts for M₀. The combined
target therefore integrates to the last station's mass deficit. The global
balance uses the applied wall, wake and farfield fluxes. A separate
`combined_mass_gap` measures the integrated target minus applied flux.

The potential secant across the seam contains the velocity jump J = v₊ − v₋.
The Kutta condition uses the mean normal velocity, so the solver adds
(h₋/(h₊ + h₋) − ½) J to the secant after removing the potential jump.
The tangential derivative uses the interpolated potential with the
piecewise-linear offset h₊ h₋ J/(h₊ + h₋) removed. The edge speed is the
horizontal component sampled on the wake line. Both corrections use the
column mean of the imposed jump. Without these corrections, translating
the 240² grid changed CL by 0.00844 even though both solves converged.
The corrected difference was 0.00069.

The optional `wake.displacement` case block takes `length_over_c`,
`decay_length_over_c` and an array `normal_speed` containing the sum of
the two outward speeds for each uniform interval. Omit the block to
recover the surface-only control. Zero speeds sample an unforced wake.
The spacing must span at least 1.5 Cartesian cells to sample the first
speed downstream of the cusp. The final station must leave a downstream
cell for interpolation. The solver writes the profile and station-wise
Squire–Young estimates to `viscous_wake.json` under `downstream.stations`.
The existing `drag_wake_momentum` still refers to the trailing edge.

Anderson mixing operates on the combined body and wake speeds. In addition
to the unchanged body checks, the peak wake speed mismatch divided by U∞
must stay at or below 10⁻⁴ for three consecutive updates. CTest checks
unforced speeds against the real-axis Joukowski derivative, the response
to a prescribed source on both placements and invariance under a 23°
rotation of the lifting cut.

![Coupled wake convergence and drag](../../docs/figures/downstream-wake.png)

All ten runs passed. Each pair below lists the centered value first and
the shifted value second. CD is extrapolated from the last wake station.

| Grid | Wake extent | Intervals | Updates | CL | Estimated CD |
| --- | ---: | ---: | ---: | ---: | ---: |
| 240² | 0.5c | 32 | 7 / 18 | 0.117140 / 0.116449 | 0.00789480 / 0.00789335 |
| 320² | 0.5c | 32 | 10 / 18 | 0.117055 / 0.117417 | 0.00789831 / 0.00789841 |
| 400² | 0.5c | 32 | 7 / 19 | 0.117216 / 0.116900 | 0.00790002 / 0.00790081 |
| 320² | 0.5c | 16 | 10 / 18 | 0.117057 / 0.117401 | 0.00789906 / 0.00789873 |
| 320² | 0.25c | 16 | 10 / 18 | 0.117051 / 0.117413 | 0.00790147 / 0.00790149 |

Across these runs the largest final raw body and wake residuals were
4.03 × 10⁻⁵ and 4.49 × 10⁻⁶. The largest global mass imbalance over
all iterations was below 1.32 × 10⁻⁹. The largest final integrated
coupling gap was 2.43 × 10⁻⁶ or less. Unforced wake speed errors stayed
below 0.0002 U∞. The 32-interval drag range across the three outer meshes
and both placements at 0.5c is about 0.094%. Lift changes direction with
refinement. These are sensitivity measurements for a prescribed closure.

On 320², doubling the number of intervals at fixed extent changed CD by
at most 7.50 × 10⁻⁷. At fixed interval spacing, moving the cutoff from
0.25c to 0.5c changed the end estimate by up to 3.16 × 10⁻⁶. Most of this
comes from changing the extrapolation station. At the common 0.25c
station, the two wake lengths gave CD within 2 × 10⁻⁷ of each other.

Use fresh output directories. The last command audits all saved steps
and regenerates the figure without repeating the outer solves.

```powershell
$driver = "verification/joukowski/attached_feedback.py"
$solve = "build/msvc/Release/aero-solve.exe"
$verify = "build/msvc/Release/aero-verify.exe"
$options = @("--widths","0","--transition-length","0.01","--anderson-depth","16","--steps","45","--require-convergence")
foreach ($n in 240,320,400) {
    python $driver $solve $verify "build/wake-corrected$n" @options --grid $n --wake-intervals 32
}
python $driver $solve $verify build/wake-corrected320-16 @options --wake-intervals 16
python $driver $solve $verify build/wake-corrected320-short @options --wake-intervals 16 --wake-length 0.25
python verification/joukowski/downstream_wake.py build/msvc/Release/aero-solve.exe --audit build/wake-corrected320 build/wake-corrected320-16 build/wake-corrected240 build/wake-corrected400 build/wake-corrected320-short --plot docs/figures/downstream-wake.png
```

### Transported wake energy and shear

Select `--wake-transport` with a positive `--wake-intervals` count in
`attached_feedback.py`. In a single solver case set
`wake.displacement.method` to `energy_shear_lag` and omit
`decay_length_over_c`. Omitting the method selects the original
`prescribed_shape_decay` model, which requires a decay length.
Both models use the same surface march, wake line, displacement transfer,
Kutta sampling and unfiltered stopping criteria.

The new C++ option specializes the [MFOIL integral equations](https://websites.umich.edu/kfid/codes/mfoil/mfoil.pdf#page=5)
to a sharp edge, incompressible flow and zero skin friction in the wake.
It uses the attached branch of the [energy shape fit](https://websites.umich.edu/kfid/codes/mfoil/mfoil.pdf#page=17)
and the [wake dissipation and equilibrium closures](https://websites.umich.edu/kfid/codes/mfoil/mfoil.pdf#page=18).
The native states are log θ, log H* and log cτ. H* is kinetic-energy
thickness divided by θ and cτ is the maximum shear stress coefficient.
With g = d log U / ds and Di = 2 cD / H* for the local dissipation cD,
the equations implemented in `src/wake_transport.cpp` are

```text
d log θ  / ds = −(2 + H) g
d log H* / ds = (H − 1) g + Di / θ
d log cτ / ds = Klag (√cτ,eq − ηD √cτ) / [δ Gβ (1 + Us)] + 2 (uq − g)
```

The solver uses log-linear edge speed and fourth-order Runge–Kutta
substeps limited by 0.25θ and |Δlog U| ≤ 0.002. At every substep the
smaller root of the turbulent shape relation gives H. The march fails
outside 1.00005 < H < min(3 + 400/Reθ, 4). The joined mass and momentum
defects supply the initial θ and H. The Head surface model lacks a
transported shear variable, so we initialize cτ at the equilibrium value
computed from the joined state. This is a modeling assumption. The
straight wake path and finite transition length also remain prescribed.

The JSON inlet and downstream stations include `energy_shape`,
`shear_coefficient` and `dissipation_ratio`. The independent Python check
integrates U²θ, U³θH* and U²cτ with DOP853, solving the shape relation by
bracketing. It checks all five reported state and closure fields against
the native march. Across 8, 32 and 128 intervals with log speed changes
0, +0.08 and −0.03, the largest relative discrepancy was 2.21 × 10⁻⁸.
At constant speed the momentum thickness stayed constant and H decreased.
The check shares the same closure equations and tests numerical implementation.

![Wake shape transport and drag](../../docs/figures/wake-transport.png)

The comparison holds the grid at 320², the extent at 0.5c and the station
count at 32 downstream intervals. Values below use the final station for
the Squire–Young extrapolation. Each pair lists centered then shifted.

| Model | Final estimated CD | Updates |
| --- | ---: | ---: |
| Prescribed Ld/c = 0.025 | 0.00792967 / 0.00792893 | 11 / 18 |
| Prescribed Ld/c = 0.05 | 0.00789831 / 0.00789841 | 10 / 18 |
| Prescribed Ld/c = 0.10 | 0.00786888 / 0.00786939 | 10 / 18 |
| Energy and shear transport | 0.00786512 / 0.00786570 | 11 / 18 |

Transport reduced the final estimate by about 0.42% relative to the
0.05c control. With the converged edge speeds held fixed, perturbing
initial cτ from 75% to 125% of equilibrium changed the centered exit H
from 1.2135 to 1.1743 and estimated CD from 0.00785891 to 0.00787059.
This sensitivity excludes the feedback response to the perturbation.
Experimental validation remains open.

#### Transport refinement

All eight runs passed the same three-update gate. The audit replayed
every saved wake profile against the independent flux integration.

| Grid | Wake intervals | Updates | CL | Estimated CD at 0.5c |
| --- | ---: | ---: | ---: | ---: |
| 240² | 32 | 7 / 18 | 0.117111 / 0.116324 | 0.00786194 / 0.00786029 |
| 320² | 32 | 11 / 18 | 0.117019 / 0.117298 | 0.00786512 / 0.00786570 |
| 400² | 32 | 7 / 19 | 0.117174 / 0.116786 | 0.00786727 / 0.00786790 |
| 320² | 16 | 10 / 19 | 0.117020 / 0.117284 | 0.00786548 / 0.00786595 |

The 32-interval CD range across grids and placements was 0.097% of the
centered 320² value. Doubling the wake resolution on 320² changed CD
by under 0.005%. CL varied nonmonotonically with refinement. The largest
final body and wake residuals were 4.92 × 10⁻⁵ and 1.04 × 10⁻⁵ or less.
The maximum global mass imbalance stayed below 1.30 × 10⁻⁹. The maximum
final integrated coupling gap was 3.31 × 10⁻⁶.

[Grid and wake interval comparison](../../docs/figures/wake-transport-grids.png)

Run from the repository root with fresh directories. The 0.05c control
uses the same directory as the prescribed study. Reuse it if already present.

```powershell
$driver = "verification/joukowski/attached_feedback.py"
$solve = "build/msvc/Release/aero-solve.exe"
$verify = "build/msvc/Release/aero-verify.exe"
$options = @("--widths","0","--transition-length","0.01","--anderson-depth","16","--steps","45","--require-convergence")
python verification/joukowski/wake_transport.py $verify
python $driver $solve $verify build/wake-decay025 @options --wake-intervals 32 --wake-decay 0.025
python $driver $solve $verify build/wake-decay100 @options --wake-intervals 32 --wake-decay 0.10
if (!(Test-Path build/wake-corrected320)) {
    python $driver $solve $verify build/wake-corrected320 @options --wake-intervals 32 --wake-decay 0.05
}
foreach ($n in 240,320,400) {
    python $driver $solve $verify "build/wake-transport${n}-32" @options --grid $n --wake-intervals 32 --wake-transport
}
python $driver $solve $verify build/wake-transport320-16 @options --wake-intervals 16 --wake-transport
python verification/joukowski/wake_transport.py build/msvc/Release/aero-verify.exe --inlet-sensitivity build/wake-transport320-32
python verification/joukowski/downstream_wake.py build/msvc/Release/aero-solve.exe --audit build/wake-transport320-32 build/wake-decay025 build/wake-corrected320 build/wake-decay100 --plot docs/figures/wake-transport.png
python verification/joukowski/downstream_wake.py build/msvc/Release/aero-solve.exe --audit build/wake-transport320-32 build/wake-transport320-16 build/wake-transport240-32 build/wake-transport400-32 --plot docs/figures/wake-transport-grids.png
```

### Surface-to-wake shear matching

With `--surface-transport`, the fixed-trip model uses the turbulent
momentum, kinetic-energy shape and shear-lag equations on both surfaces.
The single-case setting is `boundary_layer.turbulent_model = "energy_shear_lag"`.
Head remains the default. The transport option initializes turbulent shear
at the trip using [MFOIL equation 17](https://websites.umich.edu/kfid/codes/mfoil/mfoil.pdf#page=8).
Through the prescribed transition, turbulent H* and cτ evolve at the mean
momentum thickness. Intermittency weights H and Cf in the shared momentum
equation. This treatment of finite transition is an approximation.

With wake transport active, the inlet receives the momentum-thickness
weighted mean of the upper and lower **square roots** of cτ, squared
after averaging, following [MFOIL equation 14](https://websites.umich.edu/kfid/codes/mfoil/mfoil.pdf#page=7).
The existing mass and momentum join stays in place. Set
`wake.displacement.shear_initialization` to `surface_match` or
`joined_equilibrium` to select the match or its control explicitly.
The CSV columns `energy_shape` and `shear_coefficient` give the turbulent
component from onset onward and are empty upstream.

![Surface friction and shear matching](../../docs/figures/surface-match.png)

All six matched runs passed the unfiltered checks at 1° and Re = 4 million.
Each pair gives centered then shifted placement. The drag estimate uses
the last of 32 wake intervals at 0.5c.

| Grid | Updates | CL | Estimated CD |
| --- | ---: | ---: | ---: |
| 240² | 7 / 16 | 0.117249 / 0.116425 | 0.00783918 / 0.00783747 |
| 320² | 11 / 16 | 0.117160 / 0.117410 | 0.00784281 / 0.00784361 |
| 400² | 7 / 18 | 0.117314 / 0.116902 | 0.00784537 / 0.00784605 |

On 320², changing the surface equations while retaining equilibrium inlet
shear reduced CD by about 0.28%. Matching shear then reduced CD by another
0.0014–0.0016%, smaller than the grid-placement sensitivity. The overall
CD spread across the matched grids was about 0.11%. CL varied
nonmonotonically. Physical validation remains open.

The independent surface benchmark checks constant, rising and falling
edge speeds with abrupt and finite transition. Its largest relative
difference from C++ was below 3.2 × 10⁻⁹. The campaign audit reconstructs
inlet shear from both terminal CSV rows and replays the wake equations.
Use the variables and Head control from the preceding section.

```powershell
python verification/attached/surface_transport.py $verify
foreach ($n in 240,320,400) {
    python $driver $solve $verify "build/wake-surface$n" @options --grid $n --wake-intervals 32 --wake-transport --surface-transport
}
python $driver $solve $verify build/wake-surface320-eq @options --wake-intervals 32 --wake-transport --surface-transport --equilibrium-inlet
python verification/joukowski/downstream_wake.py build/msvc/Release/aero-solve.exe --audit build/wake-surface240 build/wake-surface320 build/wake-surface400
python verification/joukowski/surface_match.py build/wake-transport320-32 build/wake-surface320-eq build/wake-surface320 --plot docs/figures/surface-match.png
```

### Coupling sensitivity

At 1° and Re = 4 million, the 320² matched control and all eight
perturbations passed three consecutive unfiltered checks. The study was
repeated with the `focal_nose` wall fit, which is now the default; the
second table gives those results. The comparisons
use the same 1,024 airfoil panels, prescribed trip, 0.01c transition length
and straight wake. Each change is relative to its own grid placement.
The [full results](coupling-sensitivity.csv) include signed differences.

![Sensitivity of coupled loads](../../docs/figures/coupling-sensitivity.png)

Each pair lists centered then shifted placement. Load columns give the
largest absolute change across the two placements. The mass gap is the
absolute difference between the wake exit mass deficit and the integrated
applied displacement flux on the body and wake. The outer solver checks
global mass balance separately.

| Change | Updates | Max ΔCL | Max ΔCD pressure | Max ΔCD wake at 0.25c | Mass gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control | 11 / 16 | — | — | — | 5.32e-7 / 3.10e-7 |
| BL stride 1 → 2 | 8 / 9 | 8.26e-7 | 5.24e-7 | 1.04e-7 | 2.77e-7 / 1.75e-6 |
| Domain width 10 → 12.5 | 11 / 16 | 3.38e-5 | 5.20e-7 | 7.40e-7 | 5.34e-7 / 3.11e-7 |
| Body and wake limits 1e-4 → 1e-6 | 19 / 23 | 5.10e-8 | 9.70e-9 | 3.33e-10 | 1.16e-8 / 1.12e-8 |
| Wake length 0.5c → 0.25c | 11 / 16 | 4.75e-6 | 9.70e-6 | 1.19e-7 | 5.42e-7 / 3.17e-7 |

With `focal_nose`:

| Change | Updates | Max ΔCL | Max ΔCD pressure | Max ΔCD wake at 0.25c | Mass gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control | 14 / 16 | — | — | — | 1.90e-8 / 3.03e-7 |
| BL stride 1 → 2 | 8 / 9 | 1.23e-6 | 5.21e-7 | 2.71e-7 | 2.00e-7 / 1.69e-6 |
| Domain width 10 → 12.5 | 14 / 16 | 3.37e-5 | 3.74e-8 | 7.45e-7 | 1.95e-8 / 3.04e-7 |
| Body and wake limits 1e-4 → 1e-6 | 23 / 23 | 2.10e-7 | 4.82e-8 | 5.71e-8 | 7.62e-10 / 8.34e-9 |
| Wake length 0.5c → 0.25c | 14 / 16 | 4.74e-6 | 9.53e-6 | 1.20e-7 | 5.87e-9 / 3.08e-7 |

The new fit lowers pressure drag from 0.0058 to 0.0009 but leaves every
sensitivity at the same size. The wider domain adds 40 cells on every side, preserving the 0.03125
cell spacing. It gives the largest lift and common-station wake drag
changes among these four variations. Tightening the limits reduces the
mass gap by factors of 46 and 28 with very little effect on loads.

The shorter wake uses 16 intervals instead of 32, keeping Δs/c = 1/64.
Comparing exit estimates mixes a change in forcing with a change in sampling
position. The exit differences are 4.09e-6 and 3.99e-6. Sampling both
solutions at station 16 reduces those differences to 1.19e-7 and 7.75e-8.

#### Effect of feedback on the control

The first solve has zero displacement forcing. Its inviscid pressure
field also drives the one-way boundary layer and wake. The last solve
includes both displacement sources. Pressure drag and the wake estimate
are separate diagnostics and should not be added.

| State | CL | Pressure CD | Wake CD at 0.25c |
| --- | ---: | ---: | ---: |
| Inviscid | 0.119253 / 0.119439 | 0.00502495 / 0.00510316 | — |
| One-way | 0.119253 / 0.119439 | 0.00502495 / 0.00510316 | 0.00784124 / 0.00784219 |
| Coupled | 0.117160 / 0.117410 | 0.00582876 / 0.00591759 | 0.00784677 / 0.00784752 |

Grid placement changes coupled pressure drag by 8.88e-5 (1.52% of
the centered value). A difference of 7.82e-5 already exists in the
inviscid solve. This warrants a separate pressure integration and
reconstruction check. These results measure numerical sensitivity for
one airfoil and operating point. Physical validation remains open.

#### Reproduce the comparison

Use the preceding PowerShell variables and the existing `build/wake-surface320`
control. The audit checks the case inputs, reconstructs panel velocities
from CSV displacement defects, integrates the wake equations independently
and checks the recorded residual limits. It requires an exact shared station.

```powershell
$transport = $options + @("--grid","320","--wake-transport","--surface-transport")
python $driver $solve $verify build/wake-sensitivity-stride @transport --wake-intervals 32 --station-stride 2
python $driver $solve $verify build/wake-sensitivity-domain @transport --wake-intervals 32 --padding-cells 40
python $driver $solve $verify build/wake-sensitivity-tight @transport --wake-intervals 32 --coupling-tolerance 1e-6
python $driver $solve $verify build/wake-sensitivity-short @transport --wake-intervals 16 --wake-length 0.25
$focal = $transport + @("--wall-fit","focal_nose")
python $driver $solve $verify build/focal-sensitivity-stride @focal --wake-intervals 32 --station-stride 2
python $driver $solve $verify build/focal-sensitivity-domain @focal --wake-intervals 32 --padding-cells 40
python $driver $solve $verify build/focal-sensitivity-tight @focal --wake-intervals 32 --coupling-tolerance 1e-6
python $driver $solve $verify build/focal-sensitivity-short @focal --wake-intervals 16 --wake-length 0.25
python verification/joukowski/sensitivity.py build --csv verification/joukowski/coupling-sensitivity.csv --plot docs/figures/coupling-sensitivity.png
```

### Leading-edge pressure recovery

The 320² control has a larger problem than its placement spread. With
zero displacement forcing the computed pressure CD is about 0.005, while
the analytic pressure distribution integrated on the same 1,024 panels
gives −8.99e-8. Reconstructing wall speeds from exact cell potentials
already produces CD = 0.004884 / 0.004805. This isolates a large error
in wall reconstruction even when the field solve is bypassed.

![Pressure integration from the nose to the trailing edge](../../docs/figures/pressure-budget.png)

The [panel force audit](pressure_budget.py) evaluates analytic pressure
from the generating circle, projects each pressure force into the wind
axes and checks integrated lift and drag against C++ within 1e-13.
Upper and lower panels are paired by chord position. The first 5% of
chord accounts for 97.3% / 97.4% of the integrated inviscid drag error
on 320². The last 5% contributes less than 0.14% on either placement.
The [force totals](pressure-budget.csv) include the three chord regions.

The experimental C++ option `solver.wall_velocity_fit = "cubic_nose"`
adds the harmonic term t³ − 3tn² in the local tangential and normal
coordinates. This term preserves the normal derivative at the panel
midpoint. It uses the same tapered sample weights and shared upstream
points as `tapered_shared_nose`. The cubic fit applies through 5% chord
and blends smoothly back to the quadratic fit at 10%. Those limits are
experimental choices for this geometry. They leave the aft pressure
unchanged at fixed potential and wall forcing.

| Grid | Inviscid pressure CD, current | Inviscid pressure CD, cubic |
| --- | ---: | ---: |
| 240² | 0.006776 / 0.007403 | 0.002522 / 0.002868 |
| 320² | 0.005025 / 0.005103 | 0.001512 / 0.001835 |
| 400² | 0.003466 / 0.003758 | 0.000604 / 0.001079 |

The cubic fit reduces absolute inviscid drag on all six cases. On 320²
the shifted-minus-centered difference grows from 7.82e-5 to 3.23e-4.
Absolute lift error against the analytic circulation falls from 3.72e-4
to 1.21e-4 on the centered grid but grows from 1.86e-4 to 2.78e-4 on
the shifted grid. The fixed-trip control retains `tapered_shared_nose`.

#### Coupled comparison at 320²

Both cubic runs passed the same three-step body, wake, lift and endpoint
checks and independent replay. Sampling the wake at 0.25c gives a
0.089% / 0.095% increase in estimated drag. The change in integrated
pressure drag from inviscid to coupled is similar across fits, even
though the absolute pressure forces differ substantially.

| Fit | Updates | Coupled CL | Pressure CD | Pressure CD increment | Wake CD at 0.25c |
| --- | ---: | ---: | ---: | ---: | ---: |
| Current | 11 / 16 | 0.117160 / 0.117410 | 0.005829 / 0.005918 | 0.000804 / 0.000814 | 0.00784677 / 0.00784752 |
| Cubic | 17 / 27 | 0.117651 / 0.117856 | 0.002316 / 0.002655 | 0.000805 / 0.000820 | 0.00785377 / 0.00785497 |

The coupled pressure CD spread grows from 8.88e-5 to 3.39e-4. A smaller
absolute pressure force alone cannot establish accuracy for viscous flow.
The wake estimate still needs an independent physical comparison.

Use the `$transport` options above and the three `wake-surface` grids.
The last command creates a fresh replay directory. Omit `--solve $solve`
to reuse it when regenerating the plot.

```powershell
python $driver $solve $verify build/wake-cubic320 @transport --wake-intervals 32 --wall-fit cubic_nose
python verification/joukowski/downstream_wake.py $solve --audit build/wake-cubic320
python verification/joukowski/pressure_budget.py build --solve $solve --coupled-cubic --csv verification/joukowski/pressure-budget.csv --plot docs/figures/pressure-budget.png
```

### Leading-edge conditioning

The experimental C++ setting `solver.wall_velocity_fit = "constrained_cubic_nose"`
changes the original cubic fit in two ways.

1. Drop the mixed term tn. Its normal derivative at n = 0 is t. The
   remaining harmonic basis is 1, t, t² − n² and t³ − 3tn². In the
   mapped coordinates this leaves the prescribed panel velocity as the
   only contribution to the normal derivative along n = 0. This assumes a
   locally constant transformed normal speed, an approximation when
   displacement forcing varies rapidly along the wall.
2. Scale sample weights by the local row height divided by grid spacing.
   This accounts for the extra row where the horizontal wake line splits
   a grid cell. Both the weight correction and cubic contribution fade
   between 5% and 10% chord. The aft fit is unchanged.

With `--check-reconstruction` the solver writes mapped coordinates, cell
IDs, weights, row heights relative to h and both potentials for the
leading panels to `leading_stencils.csv`. The original two-panel trace
is still available. The [independent replay](nose_conditioning.py) uses
singular value decomposition to recover velocities and pressure on the
same samples as C++. It checks the combined fit against native velocities
and exact-field pressure within 1e-10 and the loads within 1e-11.
For the earlier quadratic and cubic fits, all 24 integrated pressure-drag
comparisons against the [native force study](pressure-budget.csv)
agreed within 5e-15 across the three grid sizes, two placements and two
potential fields.

![Leading-edge conditioning and force errors](../../docs/figures/nose-conditioning.png)

The 320² experiment uses six translations in cell units, (0, 0),
(0.37, −0.23), (0.37, 0), (0, −0.23), (−0.27, 0.41) and (0.16, 0.04).
The first two were used to develop the fit. The other four check it on
new placements. The [full results](nose-conditioning.csv) include the
first two placements on 240² and 400² as well.

The condition number uses the weighted design matrix in the specified
dimensionless basis, before forming normal equations. Slope sensitivity
is the Euclidean norm of the row mapping cell potentials to h times
the tangential velocity. Both columns below report maxima within the
first 5% chord over the six 320² placements. Ranges are maximum minus
minimum. Errors use the solved field unless labeled exact.

| Fit | Condition number | Slope sensitivity | Pressure CD range | Exact-field CD range | Max absolute CL error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Quadratic control | 11.56 | 1.48 | 5.30e-4 | 3.66e-4 | 7.41e-4 |
| Original cubic | 39.67 | 2.66 | 7.19e-4 | 3.46e-4 | 4.47e-4 |
| Cubic with row weights | 39.67 | 2.54 | 5.85e-4 | 3.56e-4 | 4.37e-4 |
| Cubic with constraint | 6.82 | 0.52 | 2.10e-4 | 8.80e-5 | 2.28e-4 |
| Both changes | 6.82 | 0.50 | 1.21e-4 | 5.73e-5 | 1.97e-4 |

The constraint accounts for most of the improvement. The combined
fit reduces the pressure-drag range by 83% relative to the cubic across
all six positions. On the original two positions alone the quadratic
control still has a smaller range (7.82e-5). The combined fit also
overshoots zero inviscid drag, giving −7.25e-4 / −6.05e-4. This negative
bias can cancel much of the pressure increment from feedback.

#### Coupled check of the constrained fit

![Body and wake residuals with the constrained fit](../../docs/figures/constrained-feedback.png)

With Anderson depth 16 the centered case first passed the raw threshold
at update 45, then missed it at 46. Updates 47–49 passed consecutively.
The shifted case passed at 18. Replaying the saved prefix reproduced
every original history row exactly. The independent wake audit verified
the final histories, including the unfiltered wall and wake residuals.

| Grid placement | Updates | CL | Pressure CD | Wake CD at 0.25c | Absolute mass gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| Centered | 49 | 0.117528 | 0.00008047 | 0.00785307 | 1.07e-8 |
| Shifted | 18 | 0.117404 | 0.00021199 | 0.00785367 | 1.12e-6 |

The coupled pressure CD spread of 1.32e-4 is smaller than the earlier
cubic spread (3.39e-4) and larger than the quadratic control (8.88e-5).
The control also converges faster on the centered grid. Keep the combined
fit optional while investigating the residual near the prescribed trip.

Increasing Anderson depth to 32 left the shifted case at 18 updates.
Its CL and wake exit CD changed by less than 1e-8 and 2e-10 respectively.
The centered run **failed** at 70 updates. The wake residual reached
3.67e-8, but the peak wall residual was 2.41e-4 against a 1e-4 limit.
Over 99.99% of the length-weighted squared wall residual fell within
0.015c of the trip. The load comparison above excludes that failed run.

#### Reproduce the conditioning study

Run the following with the solver and driver variables defined above.
The first feedback command deliberately preserves the 45-update cap.
It returns a nonzero exit code for the centered case. The next command
extends the run to 70 updates in a new directory. A single 70-update
run without `--replay-from` is equivalent. The last command reproduces
the depth-32 failure and also exits nonzero.

```powershell
python verification/joukowski/nose_conditioning.py build/nose-study --solve $solve --csv verification/joukowski/nose-conditioning.csv --plot docs/figures/nose-conditioning.png
$nose = @("--widths","0","--transition-length","0.01","--grid","320","--wake-transport","--surface-transport","--wake-intervals","32","--wall-fit","constrained_cubic_nose","--require-convergence")
python $driver $solve $verify build/wake-constrained320 @nose --anderson-depth 16 --steps 45
python $driver $solve $verify build/wake-constrained320-extended @nose --anderson-depth 16 --steps 70 --replay-from build/wake-constrained320
python verification/joukowski/downstream_wake.py $solve --audit build/wake-constrained320-extended --plot docs/figures/constrained-feedback.png
python $driver $solve $verify build/wake-constrained320-d32-extended @nose --anderson-depth 32 --steps 70
```

Use saved steps from the same solver build. The driver compares each
regenerated input, including imposed velocity arrays, to the saved case
before copying its native outputs. It recomputes the transfers, Anderson
history and pass counts. It checks inputs but does not fingerprint the
executable. Omit `--solve` from the first command to reuse the traces.

### Square-root fit at the leading edge

The polynomial fits above cannot converge at the nose, because the flow has a square-root
singularity about one cell inside it at 320². The option
`solver.wall_velocity_fit = "focal_nose"` fits in a coordinate that removes it.
[Theory chapter 5](../../docs/theory/05-leading-edge.md) has the derivation, the results
and the limits.

![Wall speed, error, placement and refinement for three fits](../../docs/figures/focal-nose.png)

Coupled runs at 320² now close the drag balance to 3.3% and 2.4% on the two placements.
The quadratic fit left +60% and +61%. See
[closing the drag balance](../../docs/theory/08-coupling.md#closing-the-drag-balance).

```powershell
python verification/joukowski/focal_nose.py --solve $solve
python $driver $solve $verify build/wake-focal320 @transport --wake-intervals 32 --wall-fit focal_nose
aero figures focal-nose focal-theory drag-budget
```

The remaining difference splits into a false inviscid pressure drag that
changes with the grid, and two parts that do not: friction counted along
the wall rather than the stream (−1.56 × 10⁻⁴) and an outer pressure drag
below the boundary layer's form drag (−1.9 to −2.0 × 10⁻⁴). See
[where the last 3% goes](../../docs/theory/08-coupling.md#where-the-last-3-goes)
and the [table](drag-gap.csv).

```powershell
foreach ($n in 240,400) {
    python $driver $solve $verify "build/wake-focal$n" @options --grid $n --wake-intervals 32 --wake-transport --surface-transport --wall-fit focal_nose
}
python verification/joukowski/drag_gap.py build --csv verification/joukowski/drag-gap.csv --plot docs/figures/drag-gap.png
```

### Mesh and flow field

[Open the flow explorer](../../docs/figures/airfoil-explorer.html) locally
in a browser. It contains the centered data and runs offline. Change the
quantity, hover to read a cell, drag to pan, or zoom with the wheel. The
full-domain view shows the extent of the outer boundary. The leading-
and trailing-edge views show the panel vertices when the mesh is on.

![Speed and pressure on the coupled airfoil](../../docs/figures/airfoil-flow.png)

This case is the matched surface and wake control at 1° and Re = 4 million.
The peak suction on the upper wall is Cₚ = −0.633 near x/c = 0.074.
The color maps interpolate the outer cell field to the wall-panel values.
White paths integrate dy/dx = v/u over valid forward-flowing samples.
The integral layer supplies displacement and shear information. The grid
does not resolve a viscous profile through the layer.

![Native mesh and cut-cell details](../../docs/figures/airfoil-mesh.png)

The Cartesian grid has Δx/c = 0.007748 and the body uses 1,024 panels.
The shifted placement adds one horizontal line at the wake. The mesh
plot marks active cells with at least one partially or fully blocked face.
Some intersected control volumes have centers inside the body. Those
volumes can participate in the solve without providing a velocity sample.

| Placement | Actual grid | Active volumes | Cut cells | Velocity samples | Exterior RMS velocity error / U∞ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Centered | 320 × 320 | 101,348 | 288 | 101,204 | 4.37e-5 |
| Shifted | 320 × 321 | 101,547 | 290 | 101,408 | 5.38e-5 |

The last column compares the zero-feedback field with the analytic
Joukowski velocity more than four grid spacings from the nearest body
vertex. It is an outer-field check. Wall-pressure accuracy remains a
separate issue. Re-exporting the initial and final states on both grid
placements reproduced each saved set of integrated coefficients exactly.

![Feedback pressure and displacement thickness](../../docs/figures/airfoil-feedback.png)

ΔCₚ subtracts the initial zero-feedback pressure from the converged
pressure on the identical grid. The map includes both body and straight
wake forcing. The fixed trip is at 0.1c of surface arc from stagnation.

![Wake direction and first projected offset](../../docs/figures/airfoil-wake.png)

The wake projection removes the circulation jump from the normal
potential difference and accounts for the unequal center distances and
source jump. It integrates the mean normal velocity divided by the
reported tangential wake speed along the current line, starting with a
horizontal tangent. At 0.5c the coupled offsets are 0.003538c and
0.003552c. These straight-wake controls use the projection only as a
diagnostic. The aligned cases below feed the path back into the solve.

#### Write field data

Use `--field` on a Joukowski solve to keep the volume data. The ordinary
iteration loop skips the large exports. Use a fresh output directory.

```powershell
$solve = "build/msvc/Release/aero-solve.exe"
& $solve --case verification/joukowski/fixed-trip.json --out build/field-single --field
```

* `mesh.json` contains physical face coordinates, actual cell counts,
  the counterclockwise body polygon and circulation. For a section solved
  turned about its trailing edge these are in the turned frame, and
  `frame_angle_deg` and `frame_pivot` give the turn.
* `field.csv` has zero-based indices, physical center coordinates,
  active and fluid-center flags, west and south open fractions,
  potential, x and y velocities and Cₚ. The outermost east and north
  faces are open. Missing samples are blank. Velocities average open
  link slopes by aperture after removing the potential jump and
  accounting for the source on the wake. The pressure coefficient is
  1 − (u² + v²)/U∞². Differencing the raw potential across the wake
  without the circulation correction would give an artificial velocity.
* `surface.csv`, `boundary_layer.csv` and `viscous_wake.json` retain the
  separate wall and wake diagnostics when enabled by the case.

#### Regenerate the field comparison

After the paired `wake-surface320` campaign, replay its first and last
steps. Omit `--solve $solve` to regenerate plots from existing exports.

```powershell
python verification/joukowski/field.py --campaign build/wake-surface320 --out build/field320 --solve $solve --plots docs/figures
```

The campaign writes `wake_projection.csv` for each state and `flow.vtr`
for each coupled solution. Open the latter as a rectilinear grid in
ParaView. It includes the velocity vector, speed ratio, Cₚ, ΔCₚ, potential,
cut-cell flags and a hidden-cell mask. The explorer uses single-precision
cell values for portability. Use the CSV or VTK data for numerical work.

### Streamline-aligned viscous wake

The optional `--align-wake` loop updates the viscous displacement line
along with the body and wake sources. The circulation cut stays fixed.
The [offline explorer](../../docs/figures/aligned/airfoil-explorer.html)
and [wake detail](../../docs/figures/aligned/airfoil-wake.png) show the
320² fields. The vertical scale in the path comparison is percent chord.

![Wake path, convergence and force changes](../../docs/figures/wake-alignment.png)

Each [paired run](wake-alignment.csv) uses the 1° Joukowski case at
Re = 4 million, a fixed trip at 0.1c of surface arc, transition length
0.01c and 32 equal intervals over 0.5c of wake arc. Changes below are
aligned minus straight for the same placement. Wake drag is the
extrapolated coefficient evaluated at s/c = 0.25 in both runs.

| Grid | Placement | Updates | Exit y/c | ΔC_L | ΔC_D,wake |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 240² | Centered | 10 | 0.003526 | +2.73e-5 | −4.27e-8 |
| 240² | Shifted | 16 | 0.003520 | +2.60e-5 | −4.29e-8 |
| 320² | Centered | 11 | 0.003532 | +2.89e-5 | −4.21e-8 |
| 320² | Shifted | 18 | 0.003524 | +2.42e-5 | −4.32e-8 |
| 400² | Centered | 10 | 0.003532 | +1.71e-5 | −4.80e-8 |
| 400² | Shifted | 18 | 0.003527 | +1.82e-5 | −4.47e-8 |

At 320² the two aligned drag estimates differ by 7.44e-7, about 17 times
the change from moving the wake. The wake rises less than one grid cell.
These runs verify the coupling on attached flow. Independent experimental
validation and pressure-drag refinement remain open.

#### Path and conservation checks

In a single C++ case, `wake.displacement.y_over_c` gives one height above
the cusp per `normal_speed` value. The cusp height is implicitly zero.
Omitting the array selects the original straight wake. The solver recovers
the downstream x increments from each height change and the prescribed
arc length. Each interval must span at least 1.5 cells in x. It splits
segments at column faces and row centers, weighting the two adjacent rows
to conserve total source and its first vertical moment. A bent-line test
crosses multiple rows. A zero-height test checks the straight limit on
both placements with a rotated circulation cut.

The solver samples mean velocity after correcting the potential for the
circulation and source jumps. Starting with a horizontal tangent, it
integrates dy/ds = v / hypot(u, v) by the trapezoidal rule. The driver
applies 65% of the height correction. Three consecutive updates must
pass the raw body and wake tolerances (1e-4), the peak unrelaxed height
mismatch (1e-6 chord), and the lift and boundary-layer endpoint checks.
`wake_path.csv` records offsets from the cusp, velocities and target
heights. `wake_deposits.csv` records the source contributions by cell.

#### Reproduce the comparison

Use fresh campaign directories. Skip the first command in the loop for
grids already run in the surface-to-wake shear study.

```powershell
$driver = "verification/joukowski/attached_feedback.py"
$solve = "build/msvc/Release/aero-solve.exe"
$verify = "build/msvc/Release/aero-verify.exe"
$options = @("--widths","0","--transition-length","0.01","--anderson-depth","16",
             "--steps","45","--require-convergence","--wake-intervals","32",
             "--wake-transport","--surface-transport")
foreach ($n in 240,320,400) {
    python $driver $solve $verify "build/wake-surface$n" @options --grid $n
    python $driver $solve $verify "build/wake-aligned$n" @options --grid $n --align-wake
}
python verification/joukowski/wake_alignment.py build --csv verification/joukowski/wake-alignment.csv --plot docs/figures/wake-alignment.png
python verification/joukowski/field.py --solve $solve --campaign build/wake-aligned320 --out build/aligned-field320 --plots docs/figures/aligned
```

### Incidence from 0° to 5°

`incidence.py` runs the coupled model at 0°, 1°, …, 5° on both placements at 320². It uses
the square-root nose fit, transported shear on the body and in the wake, and an aligned wake.
With the trip at 0.05c every run converges, in 8–12 updates centered and 18–30 shifted.
With the trip at 0.10c the 5° runs stop in the one-way solve. The upper layer separates in
transition, 0.157c (centered) and 0.161c (shifted) from stagnation.
[Chapter 8](../../docs/theory/08-coupling.md#from-0-to-5) has the table and figure.
[incidence.csv](incidence.csv) holds lift, wake drag at 0.25c and at the exit, updates and
the stop message of each run.

![Lift loss, drag and updates from 0° to 5°](../../docs/figures/incidence.png)

Every run prints one line when it ends, and `history.json` keeps it as `message`:
`converged after N updates`, `no convergence in N updates …` with the last residuals, or
`stopped …` with the failing stage, side and place.

```powershell
$solve = "build/msvc/Release/aero-solve.exe"
$verify = "build/msvc/Release/aero-verify.exe"
Push-Location verification/joukowski
python incidence.py ../../build/incidence320 --solve ../../$solve --verify ../../$verify --trip 0.05
python incidence.py ../../build/incidence320-trip10 --solve ../../$solve --verify ../../$verify --trip 0.1
Pop-Location
aero figures incidence --publish
```

The second command ends with the 5° stop message, because its checks require every run to
converge.

### Predicted transition on cut-cell wall speeds

`transition_prediction.py` compares $N$ on the solver's edge speeds with $N$ on the exact edge
speed, for this airfoil and two Kármán–Trefftz sections, at 1° and $Re=4\times10^6$. The
limits were frozen before the first run. Three are not met at the planned fine grids, and the
script lists them in `KNOWN_UNMET`.
[Chapter 9](../../docs/theory/09-verification.md#predicted-transition-on-cut-cell-wall-speeds)
has the limits, the results and the mechanism.
[transition-prediction.csv](transition-prediction.csv) holds every run. Rows marked
`laminar layer` are cambered runs that stopped in the turbulent march after both onsets; their
edge speeds come from the `laminar_layer.csv` the stopped run writes.

![N error along the surface](../../docs/figures/transition-prediction.png)

```powershell
$solve = "build/msvc/Release/aero-solve.exe"
$verify = "build/msvc/Release/aero-verify.exe"
python verification/joukowski/transition_prediction.py $solve $verify            # frozen runs, about 3 minutes
python verification/joukowski/transition_prediction.py $solve $verify --quick    # 240² only, no limits on the runs
aero figures transition-prediction --publish                                      # adds --extended, about 11 minutes
```
