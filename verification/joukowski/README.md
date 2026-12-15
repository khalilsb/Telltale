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

The optional Joukowski setting `solver.wall_velocity_fit` accepts `original`
(default), `tapered`, and `tapered_shared_nose`. Both tapered fits multiply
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
python verification/joukowski/frozen_update.py build/msvc/Release/aero-solve.exe build/fit-run/tapered_shared_nose --out build/feedback-run --plots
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
[Pressure after one update](../../docs/figures/frozen-update.png)

## Successive attached-layer updates

Run the shared-nose C++ outer solve and Thwaites march repeatedly at fixed
panel resolution. The Python driver starts all three relaxation weights from
the same unforced field for each placement. On each panel it applies the old
wall speed plus a fraction of the difference between the new displacement-flux
target and the old speed. A moving separation point changes the target's
support. Previously applied flux beyond that point decays with relaxation.

```powershell
python verification/joukowski/relaxation.py build/msvc/Release/aero-solve.exe build/fit-run/tapered_shared_nose --out build/relaxation-run --steps 40 --plots
python verification/joukowski/endpoint_probe.py build/msvc/Release/aero-solve.exe build/relaxation-run --out build/endpoint-control
```

The study measures the full target-minus-applied speed on the fixed panel mesh
before multiplying by the relaxation weight. Its convergence criteria require
a maximum mismatch below or equal to 1e−4 U∞, a lift-coefficient change at most
1e−5 and both endpoint movements at most 0.001c for three consecutive updates.
At a slope jump, the terminal station can be outside the displacement fit. In
that case the flux uses the connected history through the last valid upstream
station. An interior displacement gap ends that run. The driver records each
branch's coverage and excludes the undefined target from residual statistics.

| Placement | Relaxation | First upper criterion s/c | Updates | Outcome | Last available max mismatch / U∞ |
| --- | ---: | ---: | ---: | --- | ---: |
| Centered | 5% | 0.1771 | 40 | Step limit | 0.0304 |
| Centered | 10% | 0.1771 | 6 | Lower displacement gap | 0.1360 |
| Centered | 25% | 0.1594 | 3 | Lower displacement gap | 0.0944 |
| Shifted | 5% | 0.1697 | 40 | Step limit | 0.1293 |
| Shifted | 10% | 0.1671 | 40 | Step limit | 0.0262 |
| Shifted | 25% | 0.1243 | 5 | Lower displacement gap | 0.1260 |

The unforced upper criterion was at 0.1784c centered and 0.1639c shifted,
measured along the surface from stagnation. On the centered 5% run, the last
lift change was −9.32e−6 while the speed mismatch was still 0.0304 U∞. All
134 feedback solves met the native outer tolerances. At the last evaluable
update of every chain the peak mismatch lay within 0.0014c of an attached
branch endpoint. [Relaxation histories](../../docs/figures/relaxation.png)

For each of the three interior gaps, the endpoint control replays that one
update from the same applied field. It averages the proposed speed increment
over the five panel midpoints within one Cartesian grid spacing on either
side of the **previous lower** endpoint, weighting by panel length to preserve
net mass flux. The centered 10% and shifted 25% replays recover a contiguous
attached displacement history. Their remaining maximum mismatches are 0.1152
and 0.0919 U∞. The centered 25% run still has an interior gap at s/c ≈ 0.616,
upstream of the previous lower endpoint at 0.688. This control diagnoses
local sensitivity. A physical displacement continuation through separation
remains open.

`comparison.csv` summarizes each chain and locates its peak residual.
Per-weight JSON histories and native case outputs are retained. To continue
chains that reached the step limit, reuse the same binary and case files and
pass `--extend` with a larger `--steps` value.

## Conservative continuation at a moving endpoint

The C++ library's `continued_displacement_wall_flux` takes an attached
mass-defect history, fixed wall-face edges, and a prescribed downstream
plateau location and value. Over the intervening interval it uses a cubic
Hermite polynomial. The value and slope at the upstream join come from the
last station and the last secant of the attached history. The downstream
join has the prescribed plateau value and zero slope. Each fluid-cell wall
flux is the defect at the left edge minus the defect at the right edge,
including when a face straddles a join.

```powershell
python verification/manufactured/endpoint_flux.py build/msvc/Release/aero-verify.exe --out build/endpoint-test --plots
python verification/joukowski/endpoint_probe.py build/msvc/Release/aero-solve.exe build/relaxation-run --continuation-verify build/msvc/Release/aero-verify.exe --width-cells 2 --out build/endpoint-2h
```

The manufactured surface coordinate spans [0,1]. The attached defect is
0.12 + 0.7s + 0.35s² + 0.12s³. A bridge of width 3/16 joins a plateau
equal to the terminal defect or greater by 0.045. An independent reference
integrates the prescribed quadratic derivative on each piece. The sweep uses
17 endpoint positions and two panel alignments. Both the attached stations
and the wall panels are refined. With a fixed nonzero bridge width, matching
the last secant gives approximately first-order accuracy on the finest grids.

| Wall panels | Maximum panel-mean flux error | Maximum error in flux change as endpoint moves |
| ---: | ---: | ---: |
| 32 | 9.74e−3 | 2.57e−3 |
| 128 | 3.12e−3 | 1.96e−3 |
| 512 | 8.33e−4 | 8.69e−4 |
| 2,048 | 2.11e−4 | 2.28e−4 |

The largest absolute mass imbalance across the sweep was 4.17e−17 or less.
In the equal-plateau test the cutoff also preserves total mass. It sets the
flux to zero immediately downstream, leaving a maximum local error of 1.038
on the finest grid. The cubic's positive and negative downstream fluxes
integrate to zero in this control. [Local flux and grid refinement](../../docs/figures/moving-endpoint-flux.png)

The airfoil replay uses the last two valid lower-branch defect stations from
the update preceding each interior gap. The native verification runner
computes the extension on the polygon panel edges. The test changes only the
lower downstream contribution, keeps the terminal defect as its plateau and
uses the original relaxation weight. The two trial widths are two and four
Cartesian grid spacings (0.0155c and 0.0310c). Each replay has the same net
wall flux as its cutoff control to roundoff.

| Placement and weight | Update replayed | Interior gap after 2h / 4h | First gap position relative to bridge start, 2h |
| --- | ---: | --- | ---: |
| Centered, 10% | 6 | Yes / Yes | 0.0031c upstream |
| Centered, 25% | 3 | Yes / Yes | 0.0691c upstream |
| Shifted, 25% | 5 | Yes / Yes | 0.0025c upstream |

The gap positions use the same polygon contour coordinate in both states.
All six outer solves converged; the largest absolute lift change from the
corresponding cutoff update was 0.000157. The prescribed extension is a
numerical control. Its width and plateau do not supply a separated-flow or
wake closure.

### Lower-surface gradients at the first gap

The three failed relaxation chains supply a fixed polygon station for each
comparison. In the raw update, the edge speed rises across the panel interval
that ends at the first interior displacement gap. The resulting Thwaites
parameter exceeds the shape-factor fit limit of +0.1. Decomposing its change
as Δλ = q_new Δg + g_old Δq, with q = θ²/ν and g = dUe/ds, assigns
99.6% to 99.9% of the increase to the edge-speed gradient in these cases.
The station comparison uses the polygon arc because the stagnation point moves.

The upstream control averages the proposed wall-speed increment over a
radius of one or two Cartesian spacings about the incoming interval midpoint.
Only whole panels within the previous lower attached interval are eligible.
The length-weighted mean preserves integrated flux. The windows contained
4–6 panels at radius h and 6–10 at radius 2h. The largest difference in
net prescribed wall flux from the raw update was 1.8 × 10⁻¹⁸ or less.

| Placement, weight | Raw λ | Downstream 2h λ | Upstream h / 2h λ | Original station on next ordinary update, both radii |
| --- | ---: | ---: | ---: | --- |
| Centered, 10% | 0.149 | 0.166 | 0.012 / 0.011 | Inside attached interval |
| Centered, 25% | 0.138 | 0.138 | −0.034 / −0.035 | Separation 0.0829c upstream |
| Shifted, 25% | 0.230 | 0.259 | 0.040 / 0.037 | Separation 0.0828c upstream |

All six upstream replays recovered displacement at the original station.
All six subsequent ordinary updates produced continuous input through their
own separation criterion, but only the centered 10% pair still covered the
original station. The experiment locates the immediate fit failure. The
upstream window was selected from the failed update, so its performance as a
predictive coupling rule remains open.

The figure shows the incoming outer velocity gradient even beyond the BL
endpoint. The λ and displacement curves use only emitted BL states, and a
displacement secant requires valid thickness at both stations. The vertical
line marks the original gap and the dotted horizontal line marks λ = +0.1.
The separation station can use the outgoing velocity gradient.
[Matched gradient profiles](../../docs/figures/gap-gradient.png)

With the archived relaxation chains and downstream 2h control available,
run the two windows in fresh output directories and render the comparison.
The plotting command also writes `matched-stations.json` under `build/upstream-gap`.

```powershell
python verification/joukowski/endpoint_probe.py build/msvc/Release/aero-solve.exe build/attached-relaxation --out build/upstream-gap/1h --gap-radius-cells 1
python verification/joukowski/endpoint_probe.py build/msvc/Release/aero-solve.exe build/attached-relaxation --out build/upstream-gap/2h --gap-radius-cells 2
python verification/joukowski/gap_gradient.py build/attached-relaxation build/endpoint-continuation/2h build/upstream-gap docs/figures/gap-gradient.png
```

### Conservative filtering of the lower-surface update

The two 25% restarts identify an adverse velocity gradient on the interval
leaving the panel where the native laminar march first reports separation.
At that panel the ordinary update drives the outgoing Thwaites parameter
below −0.09. The table uses the same two panel centers in all three states,
starting from the radius-h replay. Flux increments are integrated over each
panel, in the fluid control-volume outward convention.

| Placement and weight | Outgoing λ before / ordinary / filtered | Ordinary panel flux increments × 10⁵ | Filtered panel flux increments × 10⁵ | Lower separation s/c before / ordinary / filtered |
| --- | --- | --- | --- | --- |
| Centered, 10% | −0.241 / −0.226 / −0.225 | +2.22, −0.01 | +2.22, −0.01 | 0.543 / 0.543 / 0.543 |
| Centered, 25% | −0.028 / −0.091 / −0.023 | +1.40, +7.68 | −0.61, −0.77 | 0.638 / 0.533 / 0.543 |
| Shifted, 25% | −0.047 / −0.158 / −0.051 | −6.42, +9.78 | −0.70, +0.41 | 0.555 / 0.469 / 0.555 |

Filtering kept both 25% cases above the separation threshold at the traced
panel. The centered case separated three panels farther downstream. The
shifted case recovered its previous attached extent. On both grids the
ordinary restart from the radius-2h replay triggered separation on the
same panel as its radius-h counterpart.

The C++ kernel solves a one-dimensional finite-volume Helmholtz equation
for the proposed increment, with smoothing length equal to one Cartesian
spacing and zero diffusive flux at each end of the patch. The verification
driver selects whole panels from the current lower stagnation point through
the last valid attached station. The length-weighted speed integral is
conserved. The coupling residual is measured against the original displacement
target. A nonuniform three-panel manufactured test checks the native solve.

With a 40-update budget from identical unforced states, ordinary 25%
feedback first lost lower-surface displacement on updates 3 and 5. The
filtered iteration first lost it on updates 20 and 22. The centered run
exceeded the positive shape-fit limit at s/c = 0.5271 and 0.5302. The
shifted run exceeded it at s/c = 0.5609. Net flux differences between the
filtered and ordinary proposals at the same state stayed below 2.2 × 10⁻¹⁹.
Across the 40 complete filtered updates, the largest wall-speed mismatch lay
within one Cartesian spacing of its branch's last valid station 36 times.
Upper-branch panels accounted for 23 of the 40 maxima. Both runs ended with
incomplete displacement. [Residual, separation and lift histories](../../docs/figures/filtered-relaxation.png)

Reducing only the final proposed increment produced complete displacement in
all four retries. The maximum and length-weighted RMS mismatches both fell
from the preceding complete state. These are single-step retries.

| Grid | Maximum mismatch before | At 12.5% | At 6.25% | Lower separation s/c at both reduced weights |
| --- | ---: | ---: | ---: | ---: |
| Centered | 0.1507 | 0.0375 | 0.0402 | 0.5333 |
| Shifted | 0.1560 | 0.0887 | 0.0972 | 0.5640 |

To repeat the restarts and the 25% histories from the unforced airfoil, use
a fresh output directory. The driver saves the separation traces and the
panel with the largest mismatch at every complete update. The failed-step
replays include both residual norms and the attached extent on each surface.

```powershell
python verification/joukowski/filtered_relaxation.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/attached-relaxation build/upstream-gap build/filtered-relaxation-40 --steps 40 --plot docs/figures/filtered-relaxation.png
```

### Adaptive step reduction from the unforced airfoil

Both 320² grids start from the saved unforced solution with 1,024 panels at
5° incidence. Each feedback update proposes a 25% step using the same native
lower-surface filter. If the new BL profile has incomplete displacement input,
the driver halves the increment and solves again from the last accepted state.
Each new update starts at 25%. A trial needs continuous displacement on both
attached branches, with the existing exception for a terminal separation
station. The acceptance rule allows the true wall-speed mismatch to rise.

Three consecutive accepted updates must each meet all three established
convergence limits: maximum mismatch ≤ 10⁻⁴ U∞, absolute lift change ≤ 10⁻⁵
and maximum endpoint movement ≤ 10⁻³ chord. The trial floor is 25% / 256.
An invalid trial at the floor, or three consecutive accepted floor steps
outside tolerance, ends the run with a stall status. The histories retain
every trial, its weight and its accepted parent.

| Grid placement | Accepted updates | Updates requiring 12.5% | Final max mismatch / U∞ | Final RMS / U∞ | Final upper / lower separation s/c | Final lift coefficient |
| --- | ---: | --- | ---: | ---: | --- | ---: |
| Centered | 40 | 20 | 0.1090 | 0.00613 | 0.0824 / 0.4508 | 0.59838 |
| Shifted | 40 | 22, 37 | 0.0748 | 0.00296 | 0.0680 / 0.4750 | 0.59847 |

All three rejected 25% trials recovered at 12.5%, and each retry reduced the
maximum mismatch from its parent. Both histories reached the iteration limit.
On each grid, 36 of the 40 accepted states had their largest mismatch within
one Cartesian spacing of the last valid displacement station on the affected
branch. At update 40 the centered lower endpoint moved 0.0826 chord, while
the shifted endpoints moved less than 0.000001 chord. Both maximum residuals
were still above tolerance. [Full iteration histories](../../docs/figures/adaptive-relaxation.png)

Four independent probes from each final state sampled weights of 25%, 12.5%,
6.25% and 3.125%. All eight had continuous displacement. On the shifted
grid, 25% raised the maximum mismatch from 0.0748 to 0.1370 and the RMS
from 0.00296 to 0.00724. At 12.5% both fell, to 0.0654 and 0.00276.
On the centered grid all four weights reduced both norms, with 25% giving
the lowest maximum mismatch (0.0349). Probe states are recorded separately
from the 40 accepted updates.

```powershell
python verification/joukowski/adaptive_relaxation.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/attached-relaxation build/adaptive-relaxation --steps 40 --plot docs/figures/adaptive-relaxation.png
```

### Step acceptance by residual decrease

Two comparison runs retain the filter, the 25% starting weight, the eight
allowed halvings and the 40-update budget. A complete trial must reduce
either the maximum panel mismatch or its length-weighted RMS, depending on
the run. A trial meeting all three existing convergence tolerances can also
be accepted so the solver can check three consecutive small updates.

| Grid | Acceptance rule | Accepted updates | Native trial solves | Final maximum / U∞ | Final RMS / U∞ |
| --- | --- | ---: | ---: | ---: | ---: |
| Centered | Maximum decrease | 0 | 9 | 0.029133 | 0.005056 |
| Centered | RMS decrease | 0 | 9 | 0.029133 | 0.005056 |
| Shifted | Maximum decrease | 0 | 9 | 0.028046 | 0.004940 |
| Shifted | RMS decrease | 3 | 29 | 0.030240 | 0.004911 |

All 56 native trial solves produced complete attached displacement. Each
chain exhausted the tested weights. The shifted RMS run accepted 3.125%,
0.1953125% and 0.1953125%. Its lower separation station moved from 0.75679
to 0.76207 chord, the upper from 0.16387 to 0.16961, and lift changed from
0.59615 to 0.59637. At the same third update, the coverage-only control had
maximum mismatch 0.14419 and RMS 0.00797. The coverage-only controls reached
40 updates on both grids. None of the three rules reached coupled convergence.

At startup a 25% joint step would reduce the centered maximum mismatch from
0.02913 to 0.02185 if the target were held fixed. Recomputing the outer
flow and boundary layer instead gives 0.09352. The corresponding shifted
values are 0.02805 initially, 0.02103 with a fixed target, and 0.13239 with
the recomputed target. The plot uses 1 for the initial value of each norm.
[Startup response and single-surface trials](../../docs/figures/residual-acceptance.png)

The single-surface probes apply the existing proposed increment only on panels
whose centers lie on the selected side of the unforced stagnation point.
Each probe has its own net prescribed wall flux. At 1.5625%, the centered
upper-only step raised the maximum by 23.36%, while the lower-only step
raised it by 0.058%. On the shifted grid the lower-only step reduced the
maximum by 1.00% and RMS by 0.20%. These local responses depend on grid
placement and do not establish a convergent direction on the centered grid.

```powershell
foreach ($norm in 'maximum','rms') {
    python verification/joukowski/adaptive_relaxation.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/attached-relaxation "build/residual-acceptance/$norm" --acceptance $norm
}
python verification/joukowski/residual_acceptance.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/attached-relaxation build/residual-acceptance/maximum build/residual-acceptance/startup docs/figures/residual-acceptance.png
```

### Joint correction from signed surface responses

The residual vector is the recomputed target wall speed minus the applied
speed on every panel, normalized by freestream speed. Split the existing
filtered update at stagnation and perturb the upper and lower directions
separately. At each of two probe sizes, half the positive-minus-negative
residual difference gives one response column per surface. A bounded
two-variable least-squares fit minimizes the predicted length-weighted RMS,
allowing each surface coefficient to range from minus to plus its probe size.
The maximum mismatch is an independent check. The experiment reuses the
archived positive probes and solves the negative probes, joint updates and
half-length checks with the native executable.

| Grid | Probe size | Fitted upper / lower weight | Predicted / measured RMS change | Measured maximum change |
| --- | ---: | ---: | ---: | ---: |
| Centered | 1.5625% | +0.0970% / +0.1034% | −0.0046% / +0.0379% | +0.0308% |
| Centered | 0.09766% | −0.09766% / +0.09766% | −0.0895% / −0.0710% | −0.0236% |
| Shifted | 1.5625% | +1.5625% / +1.1953% | −0.5059% / −0.4934% | +2.3703% |
| Shifted | 0.09766% | −0.09766% / +0.09766% | −0.1024% / −0.0846% | −1.0186% |

Small probes kept both separation points and the last valid displacement
stations on their original panels for both placements. At the larger size,
the centered lower endpoint moved three panels under the negative lower
probe. Some shifted probes moved an endpoint by one panel. The half-length
joint checks at the smaller size also reduced both norms on both grids.
[Predicted and measured joint corrections](../../docs/figures/joint-correction.png)

Refitting at the first small correction produced another RMS reduction on
the centered grid (0.0366%). On the shifted grid, the fit predicted a
0.00086% reduction and the native solve measured a 0.0311% increase, even
as the maximum fell by 0.1093%. Both endpoints stayed on the same panels.
Over 99.6% of the length-weighted squared error in the refitted residual
vector on each grid lay within one Cartesian spacing of the panel containing
the lower branch's last valid station. The largest contribution was on
panel 866 for both grids (zero-based). This is the error of the local
response model, measured against the fresh coupled solve.

Replaying the baseline and both small joint inputs with the outer residual
and mass-balance tolerances tightened tenfold reproduced the signs of all
eight changes in RMS and maximum mismatch. After two trials the maximum
mismatches at the tighter tolerance were 0.02912 (centered) and 0.02773
(shifted), compared with the coupling tolerance of 0.0001.

```powershell
python verification/joukowski/joint_correction.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/attached-relaxation build/residual-acceptance/startup build/joint-correction --plot docs/figures/joint-correction.png
```

### Resolving the separation event within a panel

The first small joint correction supplies the parent state on both grids.
The shifted lower branch ends on panel 867 in all three cases below.
The negative probe meets the separation criterion at the panel midpoint
when the march evaluates the outgoing velocity gradient. The parent and
positive probe cross the criterion inside the outgoing interval, adding a
terminal station. The following fluxes are integrated outward from the fluid
control volume. Each equals the signed change in interpolated mass defect
between the two panel edges, with the defect held constant past separation.

| Shifted lower probe | Fraction along panel 867 | Last segment length | Last mass-defect slope | Flux on 866 / 867 (×10⁻⁴) |
| --- | ---: | ---: | ---: | ---: |
| Negative | 0.50000 | 0.011156 | 0.02139 | −1.7125 / −1.1911 |
| Parent | 0.50076 | 0.00000847 | 11.034 | −1.2287 / −1.6239 |
| Positive | 0.69241 | 0.002143 | 0.04741 | −1.2772 / −1.7347 |

The parent's large terminal slope acts over a very short segment. Its
integrated defect increment is 0.00009343. Predicting the signed tangential
velocity from the four axis probes, then replaying the native stagnation
search and Thwaites march, lets the separation criterion select the segment
for each trial. Replaying the five input velocity fields on each grid
reproduced the panel targets from the original wall-piece transfer.

For the prior shifted refit, the RMS error of the predicted residual vector
fell from 1.98 × 10⁻⁴ to 2.07 × 10⁻⁹ U∞. On a fresh mixed trial, the errors
were 5.13 × 10⁻⁵ and 2.45 × 10⁻⁹ U∞. The new predictor correctly anticipated
the RMS increase in both cases. The error on the fresh centered mixed trial
fell from 1.48 × 10⁻⁵ to 4.50 × 10⁻⁹ U∞.
[Endpoint motion, panel fluxes and prediction errors](../../docs/figures/endpoint-response.png)

The search sampled 64 mixed inputs per grid, admitting predicted decreases
in both maximum and RMS mismatch and ranking these by RMS. On the centered
grid 26 qualified. The selected input repeated the earlier refit and reduced
RMS by 0.03665% and maximum by 0.02368%. On the shifted grid none qualified.
Of 80 additional smaller inputs including single-surface directions, four
qualified. The selected input used an upper weight of −0.01221% and zero
lower weight. The coupled solve measured an RMS decrease of only 0.000014%
and a maximum decrease of 0.11938%. Tightening both outer tolerances tenfold
kept both signs. The final maximum mismatch was 0.02773, versus the 0.0001
coupling tolerance. The trials test a local predictor and a bounded search.

```powershell
python verification/joukowski/endpoint_response.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/joint-correction build/endpoint-response-refined --plot docs/figures/endpoint-response.png
```

### Conservative panel exchanges on both surfaces

Each local perturbation transfers the same integrated mass flux between
two neighboring panels. Wall speeds have opposite signs and magnitudes
inversely proportional to panel length. The lower pair spans the last
valid displacement panel and its upstream neighbor. The upper pair starts
at the largest absolute upper mismatch and extends one panel upstream.
Panel numbering follows the contour from the upper trailing edge.

The comparison starts at the first small joint correction on both grids.
The upper branch accounts for 67.1% of the length-weighted squared mismatch
on the centered grid and 65.8% on the shifted grid. The initial upper pairs
are 427–428 and 384–385 respectively. The lower pairs are 865–866 and
866–867. Each pair's peak perturbation speed is capped at the largest speed
of the corresponding surface probe on those panels.

Signed C++ runs measure the edge-velocity response to each exchange. The
search replays the native boundary layer, requires a predicted decrease in
both mismatch norms, and ranks the candidates by RMS. The two-surface
control uses the same surface coefficients available to the exchange search.
The table reports reductions from the common starting state in fresh solves.

| Grid | RMS reduction, two surfaces | Best with lower exchange | Best with upper exchange | Both exchanges, bounded search |
| --- | ---: | ---: | ---: | ---: |
| Centered | 0.03665% | 0.05800% | 0.03673% | 0.05809% |
| Shifted | 0.000014% | 0.00047% | 0.01418% | 0.01464% |

On the shifted grid, turning off the selected lower exchange while keeping
its surface weights raised the RMS by 0.00119% relative to the starting
state. The small positive reduction in the table required resolving exchange
amplitudes as small as 1/32 of the lower probe.
[Lower exchange and matched controls](../../docs/figures/panel-exchange.png)

The paired search combines exchange amplitudes at the surface weights
selected by the controls and single-pair searches. With those surface
weights fixed, the four on/off combinations preserve total wall flux to
roundoff. The figure's first row compares those matched controls. The
second row tests larger steps along the chosen direction, beyond the initial
speed cap. Multiplying by 8 on the centered grid and 16 on the shifted grid
reduced both norms. Doubling those multipliers increased both norms above
their starting values. These are discrete samples of the step response.

For subsequent updates, the predictor starts from the latest accepted
velocity field and tests each signed direction and each signed pair at ten
scales. A candidate needs a complete attached profile and a decrease in
both norms in a fresh native solve. If the search exhausts its candidates
after the peak shifts, it can remeasure the upper pair once. The common
convergence limits still apply.
[Matched controls, step size and accepted updates](../../docs/figures/paired-exchange.png)

| Grid | Accepted updates after scaling | Final maximum / U∞ | Final RMS / U∞ | Maximum reduction | RMS reduction |
| --- | ---: | ---: | ---: | ---: | ---: |
| Centered | 14 | 0.028062 | 0.0050373 | 3.654% | 0.304% |
| Shifted | 40 | 0.026900 | 0.0049098 | 3.101% | 0.524% |

Reductions include the scaled step and use the common starting state for
each grid. On the centered grid the search found no further joint decrease
after 14 follow-up updates. On the shifted grid the maximum moved from panel
384 to 423. The fixed directions gave one follow-up improvement. Moving the
upper exchange to panels 423–424 enabled another 39 accepted updates. Six
shifted proposals failed the native acceptance test and were discarded.
The final maximum mismatches exceed the 0.0001 tolerance on both grids.

Tightening the outer residual and mass-balance tolerances by a factor of ten
preserved the signs of both changes on the last accepted step. The final
centered RMS improvement was only 9.8 × 10⁻¹³ and the shifted maximum
improvement only 4.4 × 10⁻¹². At the tighter tolerance the upper branch
accounted for 67.4% and 66.1% of the final length-weighted squared mismatch.
The two panels at the maximum accounted for just 3.3% and 3.5% respectively.

Run these commands from the repository root with the archived joint
correction inputs. Use fresh output directories for each new campaign.

```powershell
python verification/joukowski/panel_exchange.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/joint-correction build/panel-exchange-refined --plot docs/figures/panel-exchange.png
python verification/joukowski/panel_exchange.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/joint-correction build/upper-panel-exchange --location upper-peak
python verification/joukowski/paired_exchange.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/joint-correction build/panel-exchange-refined build/upper-panel-exchange build/paired-exchange-40 --plot docs/figures/paired-exchange.png
```

### Distributed upper-surface corrections

The last accepted paired-exchange states on the two 320 × 320 grids supply
the starting fields. Keep the peak pair (427–428 centered, 423–424 shifted)
and divide each remaining attached upper arc into thirds by length. Exclude
the panel containing stagnation. Each additional patch uses the local speed
mismatch minus its length-weighted mean. The seven disjoint directions
preserve integrated wall flux separately. Their support accounts for 67.39%
and 66.04% of the initial length-weighted squared mismatch.

Each direction has a peak speed cap of 1% of the initial upper peak mismatch.
Fourteen signed C++ solves per grid estimate the edge-speed response.
Replaying the native BL at zero and signed powers of two from 1/256 to 1
found no single-pair step that reduced both predicted norms. The table shows
the positive full-cap pair as a nonzero control. Negative reductions mean an
increase. Each entry comes from a fresh flow and BL solve.

| Correction | Centered peak reduction | Centered RMS reduction | Shifted peak reduction | Shifted RMS reduction |
| --- | ---: | ---: | ---: | ---: |
| Peak pair | 1.556% | −0.00131% | 0.795% | −0.02432% |
| Distributed, RMS priority | 0.150% | 0.783% | 0.0179% | 0.874% |
| Distributed, balanced | 0.830% | 0.783% | 0.864% | 0.858% |
| Balanced scaled to pair RMS speed | 0.272% | 0.316% | 0.237% | 0.277% |

The RMS search makes up to four coordinate sweeps while requiring the
maximum to decrease. The balanced variant then varies just the pair
coefficient to maximize the smaller fractional reduction. The last row
scales that direction to match the pair's length-weighted RMS wall-speed
change, 1.0252 × 10⁻⁵ centered and 1.0019 × 10⁻⁵ shifted. The unscaled
balanced directions use about 3.1 and 3.6 times that budget.

The balanced step moved upper separation from 0.178560c to 0.178875c
centered and from 0.1633011c to 0.1633013c shifted. Both lower endpoints
moved less than 0.000001c. The separation panels stayed fixed, the absolute
lift change stayed below 0.000004 and the wall flux changed by less than
10⁻¹². Tightening the nonlinear and mass tolerances tenfold preserved the
signs of the measured reductions.
[Patch locations, wall speeds and measured reductions](../../docs/figures/distributed-exchange.png)

Run from the repository root with the paired-exchange outputs above and
a fresh output directory.

```powershell
python verification/joukowski/distributed_exchange.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/paired-exchange-40 build/distributed-controls --plot docs/figures/distributed-exchange.png
```

### Smooth branch flux updates

After the balanced patch step, the length-weighted mean of the signed
speed mismatch is 0.0027305 U∞ centered and 0.0026741 U∞ shifted. With the
BL target held fixed, preserving total applied flux preserves that mean.
Its absolute value bounds both RMS and peak mismatch from below. A fresh
flow solve can move the target, so this bound applies only at a fixed state.

For each branch, integrate the mismatch over the attached interior panels,
excluding the stagnation and terminal panels. Spread that integral over the
same arc with a constant profile tapered by a squared sine over the first
and last 10% of arc length. Scale both profiles together so the largest
speed increment is at most 1% of the current peak mismatch. The driver
checks the signed change in integrated wall flux against the C++ result
to 10⁻¹². It also checks that the signed mean agrees with the difference
between the applied and target fluxes divided by density, freestream speed
and perimeter, using the fluid control volume convention.

The first step tests each surface separately and both together. Upper-only
updates reduced all three mismatch measures on both grids. Lower-only
updates reduced RMS and absolute mean but increased the peak by about
0.07% on both. Updating both surfaces reduced the peak by 1.18% centered
and 1.24% shifted. Tenfold tighter nonlinear and mass tolerances preserved
each sign. The following histories use these tighter settings throughout,
starting from the re-solved balanced input.

| Grid | Accepted steps | Peak reduction | RMS reduction | Absolute mean reduction | Final peak / U∞ | Final RMS / U∞ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Centered | 12 | 13.22% | 17.46% | 23.83% | 0.024148 | 0.0041254 |
| Shifted | 3 | 3.01% | 3.24% | 4.49% | 0.025865 | 0.0047100 |

Each trial needs complete displacement data and simultaneous decreases in
peak, RMS and absolute mean mismatch. Try both surfaces, then upper only,
at full, half, quarter and eighth scale. Recompute the directions after each
accepted step. The centered run reached the 12-step limit at full scale.
Its upper and lower endpoints moved from 0.178875c and 0.754137c to
0.176791c and 0.741821c. Panel 427 remained the peak.

The shifted run accepted two full steps and a half step. Upper separation
remained on panel 384 near 0.163301c. Lower separation moved from 0.759349c
to 0.756789c. On step three, the mismatch at panel 385 reached 0.0258654 U∞,
overtaking panel 423 at 0.0258457 U∞. All eight fourth-step trials lowered
RMS and absolute mean but raised the new maximum. All had complete inputs.

Neither grid met the coupling criteria. Peak mismatch must fall to 0.0001 U∞,
absolute lift-coefficient change to 0.00001 and both endpoint movements to
0.001c for three consecutive updates. The last lift changes were 0.0000969
centered and 0.0000528 shifted. These are numerical coupling experiments
on truncated attached profiles. Separated-flow and wake closure remain open.
[Residual, endpoint and lift histories](../../docs/figures/branch-flux.png)

Run with the distributed campaign above and a fresh output directory.

```powershell
python verification/joukowski/branch_flux.py build/msvc/Release/aero-solve.exe build/distributed-controls build/branch-flux-verified --steps 12 --plot docs/figures/branch-flux.png
```

### Local exchanges near upper separation

The starting points are the last accepted smooth updates, number 12 on
the centered grid and number 3 on the shifted grid. At each new step the
driver first tries a full smooth update on both branches. If that fails,
it adds local exchanges on the eight panels immediately upstream of the
last valid upper panel. Seven adjacent pairs span this patch. The two
speeds in each pair have opposite signs and equal integrated magnitude,
so the proposed branch totals are preserved. The combined speed change
on any panel cannot exceed 1% of the current peak mismatch in speed units.

One C++ probe per pair estimates its edge-velocity response. The driver
reuses that response while the same pair remains in the patch. It replays
the native boundary layer at signed one-eighth probe amplitudes around the
proposed smooth field. A linear program minimizes the predicted absolute
peak across the whole contour with a small penalty on the sum of absolute
pair weights. Each pair weight lies between −1 and 1. The smooth fraction
can fall from 1 to 1/8 by successive halvings. A fresh C++ solve must
produce complete displacement input and reduce the peak, RMS and absolute
mean mismatch together.

| Grid | Additional updates | With exchange | Peak reduction | RMS reduction | Absolute mean reduction | Final peak / U∞ | Final RMS / U∞ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Centered | 12 | 10 | 10.06% | 10.37% | 20.55% | 0.021718 | 0.0036978 |
| Shifted | 12 | 11 | 10.94% | 11.72% | 19.08% | 0.023035 | 0.0041578 |

The shifted grid restarted at full scale. The first smooth proposal raised
the peak on panel 385 from 0.025865 to 0.026506. Adding the exchange lowered
the global peak to 0.025523 on panel 423. Over the run the peak also visited
panels 392, 388, 386 and 389 before returning to 385. The centered peak
moved from 427 to 379. The figure follows the initial two competing panels
as well as the global peak, which can move off both.

The last six centered and last three shifted updates used half the smooth
increment. For every accepted exchange the audit removes just the local
term, retaining the same smooth amplitude and integrated branch flux.
All 21 matched controls raised the peak. The applied wall flux agreed to
within 2 × 10⁻¹⁸. Re-solving both ends of the last update at tenfold tighter
nonlinear and mass tolerances preserved all three decreases on both grids.

Six centered full-scale proposals predicted a decrease but raised the
measured maximum. A retrospective check reran the BL on each combined
edge field before comparing with the fresh flow result. Across all 27
local proposals, the largest absolute peak prediction error fell from
3.28 × 10⁻⁴ to 1.21 × 10⁻⁹ in freestream units. This check used the
measured smooth-flow response and cached pair responses. It correctly
identified the sign of the peak change on these cases.

Both runs reached their step limit. Final upper and lower separation
locations were 0.174787c and 0.734352c centered, 0.163298c and 0.745675c
shifted. The final endpoint movements were under 0.001c, but the absolute
lift changes of 0.0000427 and 0.0000454 exceed the 0.00001 limit. Both
peak mismatches exceed 0.0001 U∞. Coupling remains unconverged.
[Mismatch, competing peaks, separation and lift history](../../docs/figures/local-exchange.png)

The Python campaign uses SciPy for the linear program and Matplotlib for
the figure (the `coupling` and `plots` extras). Use the saved branch-flux
inputs above and fresh output and audit directories.

```powershell
python verification/joukowski/local_exchange.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/branch-flux-verified build/local-exchange --steps 12 --width 8 --audit build/local-exchange-verified --plot docs/figures/local-exchange.png
```

### One-way fixed-trip airfoil

The [input case](fixed-trip.json) specifies 1° incidence, chord Reynolds
number four million, a 1,024-panel symmetric Joukowski contour and the
shared nose fit. The native `one_way_fixed_trip` option locates stagnation
from the signed edge velocities. On each side it inserts the trip at
`trip_s_over_c` times the chord along the surface from stagnation. Here
the distance is 0.10c. The march holds the last midpoint speed over the
final half-panel to the cusp. The reported pressure loads remain inviscid.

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
| 320 | −4.35% | −4.39% | −3.94% | −4.03% |
| 640 | −3.07% | −3.10% | −2.75% | −2.82% |

Keeping every second or fourth midpoint changed terminal θ by at most
0.0066% and δ* by at most 0.0068% relative to stride one. Sampling the
analytic speed on those same panel layouts, including the same stagnation
interpolation and cusp rule, changed θ by at most 0.011% and δ* by at
most 0.015% relative to the dense reference. At 640² the computed edge
speed remained 0.80–0.90% high at the cusp and δ* was 3.56–4.20% low.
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
| 320² | 11 / 18 | 0.117160 / 0.117410 | 0.00784281 / 0.00784361 |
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
perturbations passed three consecutive unfiltered checks. The comparisons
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
| Control | 11 / 18 | — | — | — | 5.44e-7 / 1.14e-6 |
| BL stride 1 → 2 | 8 / 11 | 3.73e-7 | 5.24e-7 | 1.04e-7 | 2.77e-7 / 1.45e-6 |
| Domain width 10 → 12.5 | 11 / 18 | 3.38e-5 | 5.20e-7 | 7.40e-7 | 5.45e-7 / 1.14e-6 |
| Body and wake limits 1e-4 → 1e-6 | 19 / 31 | 1.50e-7 | 2.10e-8 | 9.11e-10 | 1.19e-8 / 2.91e-9 |
| Wake length 0.5c → 0.25c | 11 / 18 | 4.75e-6 | 9.70e-6 | 1.19e-7 | 5.54e-7 / 1.19e-6 |

The wider domain adds 40 cells on every side, preserving the 0.03125
cell spacing. It gives the largest lift and common-station wake drag
changes among these four variations. Tightening the limits reduces the
mass gap by factors of 46 and 391 with very little effect on loads.

The shorter wake uses 16 intervals instead of 32, keeping Δs/c = 1/64.
Comparing exit estimates mixes a change in forcing with a change in sampling
position. The exit differences are 4.09e-6 and 3.99e-6. Sampling both
solutions at station 16 reduces those differences to 1.19e-7 and 7.76e-8.

#### Effect of feedback on the control

The first solve has zero displacement forcing. Its inviscid pressure
field also drives the one-way boundary layer and wake. The last solve
includes both displacement sources. Pressure drag and the wake estimate
are separate diagnostics and should not be added.

| State | CL | Pressure CD | Wake CD at 0.25c |
| --- | ---: | ---: | ---: |
| Inviscid | 0.119253 / 0.119439 | 0.00502495 / 0.00510316 | — |
| One-way | 0.119253 / 0.119439 | 0.00502495 / 0.00510316 | 0.00784124 / 0.00784219 |
| Coupled | 0.117160 / 0.117410 | 0.00582876 / 0.00591757 | 0.00784677 / 0.00784752 |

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
| Current | 11 / 18 | 0.117160 / 0.117410 | 0.005829 / 0.005918 | 0.000804 / 0.000814 | 0.00784677 / 0.00784752 |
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
  the counterclockwise body polygon and circulation.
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
