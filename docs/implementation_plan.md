# Implementation plan

## Product boundary

**Current priority** is subsonic, attached flow. Finish the 2D wake
comparison, independent validation and mesh refinement before expanding
the flow regime. Subsonic compressibility remains in scope. Transonic
fluxes and shock treatment are deferred and do not gate these milestones.

The first useful product is a steady, attached-flow, lifting 2D solver that
returns pressure, skin friction, transition state, profile drag, and numerical
validity diagnostics.  The production method is conservative full potential
on an adaptive Cartesian mesh, with an explicit potential-jump wake and a
compressible integral boundary layer coupled by displacement mass flux.

The solver is not intended to claim separated-flow, strong-shock-loss, powered,
or general three-dimensional crossflow accuracy without separate physics and
validation.  The target aircraft is a regional turboprop like the ATR 42: a nearly
unswept wing of aspect ratio about 11, a T-tail, nacelles and propellers, at about
Mach 0.5, where no shocks are needed.  The first aircraft use is power-off, attached
cruise/climb ranking at matched lift.  The propeller slipstream
[comes later](#towards-a-regional-turboprop).

## Non-negotiable numerical contracts

1. One face has one integrated mass flux, shared by its two cells with opposite
   signs.  Coarse/fine interfaces sum fine fluxes exactly.
2. Geometry, Cartesian control volumes, lifting wake, and viscous wake are
   separate representations with explicit mappings.
3. The lifting wake carries a potential jump; the viscous wake carries mass and
   momentum defect.  They may share a path but never a state object.
4. With the wall normal pointing from the body into the fluid,
   `rho*u_n = d(rho_e*U_e*delta_star)/ds` in 2D.  A fluid control volume uses
   the opposite wall normal and therefore the opposite sign.
5. The grid is fixed during a nonlinear solve.  Regridding occurs only between
   converged (or deliberately terminated) nonlinear solves, after which all
   geometry and coupling maps are rebuilt.
6. Outer, circulation/Kutta, boundary-layer, wake, and interaction residuals
   are reported separately.  Force convergence cannot substitute for residual
   convergence.

## Delivery sequence and exit gates

### M0 — contracts and reference kernels (started)

- Establish axes, normals, potential-jump, force, and moment conventions.
- Implement and test the perfect-gas density law, pressure recovery, mass-flux
  Jacobian, conservative face divergence, Blasius reference quantities, and
  displacement-flux transfer.
- Define versioned case/result schemas and failure records.

Exit: finite-difference agreement with the analytic mass-flux Jacobian;
machine-precision interior flux cancellation; exact displacement endpoint
balance on nonuniform stations; all tests run from one command.

### M1 — uniform-grid outer solver

- Add a native C++ library and single-case executable once a C++20/CMake
  toolchain is available.
- Implement total-potential and explicit incompressible modes, face velocity
  reconstruction, finite-radius farfield conditions, nonlinear residual, and
  frozen-density/Picard globalization as the first solve path.
- Add manufactured solutions and uniform-flow preservation in 2D, followed by
  the same operators in 3D.

Exit: constant flow to solver precision and observed convergence on three
systematic meshes, with local/global mass balance and independent iterative
error reporting.

### M2 — embedded cylinder and prescribed transpiration

The C++ station-to-face transfer in `src/transpiration.cpp` is the first
implemented part of this wall condition. NASA CR-4349 §2-1.4 describes the
pressure-driven BL update. [Section 4-5.6 of the manual](https://ntrs.nasa.gov/api/citations/19950021809/downloads/19950021809.pdf#page=83)
blends the current and previous transpiration estimates. On a fixed 2D patch,
Telltale applies that blend to the displacement mass defects, interpolates them
to face endpoints, and differences them with the fluid-cell wall normal.
`conservative-transpiration` checks each integrated face flux and the patch
total. The incompressible cylinder runner now applies this transfer in its
cut-wall residual. [Cylinder verification](../verification/cylinder/README.md)
records the pressure, placement and net-injection checks. Computing the defect
from a pressure-driven IBL is still open.

- Introduce tagged analytic geometry, cut-face metrics, fluid-side
  reconstruction, small-cell handling, and pressure-load integration.
- Run the cylinder at several refinements and fractional-cell translations.
- Apply a smooth prescribed wall mass flux before connecting any BL closure.

Exit: convergent cylinder surface velocity/Cp; pressure drag trends to zero;
global conservation closes; results remain within the declared placement
sensitivity; integrated transpiration equals the prescribed endpoint defect.

### M3 — lifting airfoil, wake jump, and Kutta closure

The native symmetric Joukowski case now exercises the prescribed cut and Kutta
solve. [Measured errors and sensitivity runs](../verification/joukowski/README.md)
show a remaining leading-edge pressure error and spurious pressure drag on the
finest uniform grid. `focal_nose` has since removed most of it
([chapter 5](theory/05-leading-edge.md)).

Airfoils can also be given as points, a coordinate file or a NACA four-digit number
([guide](guide/own-airfoil.md)). They use a Kutta condition for a finite
trailing-edge angle and an outer boundary for free air, both checked against exact
Kármán–Trefftz flows ([chapter 3](theory/03-lift.md)).

- Add sharp trailing-edge tags and upper/lower correspondence.
- Store two potential traces across an oriented prescribed wake cut.
- Solve circulation with a discrete Kutta residual and include circulation in
  the finite-radius farfield treatment.
- Verify a Joukowski airfoil while translating the body and rotating the wake.

Exit: pressure-integrated lift agrees with `rho_inf*U_inf*Gamma`; Kutta and
wake-jump residuals converge; inviscid pressure drag trends to zero; farfield,
wake-angle, and mesh-placement sensitivities are published.

This was the backend decision gate. The [decision](decisions/refined-grid.md) is AMReX for the
grids and the solver. The planned comparison with Kratos was dropped.

### M4 — independently verified integral boundary layer

The [fixed-trip C++ benchmark](../verification/attached/README.md) now
marches Thwaites and Head on prescribed incompressible edge speeds. The
flat plate passes the Blasius comparison and a shear versus momentum check.
A separate integration checks both favorable and adverse speed gradients
downstream of the trip. The Head model is a verification baseline. The
compressible kinetic-energy and shear-lag formulation remains open.
The [Falkner–Skan check](../verification/attached/README.md#laminar-pressure-gradients)
quantifies Thwaites model errors up to 6.41% in shape factor. At 1° the
[one-way airfoil](../verification/joukowski/README.md#one-way-fixed-trip-airfoil)
reached both trailing edges for all 18 grid, placement and stride cases.
At 640², terminal momentum thickness is 2.75–3.10% below the result
with analytic edge speeds.

- Implement an independently callable station residual from stagnation point
  to trailing edge on both sides.
- Begin with a consistent laminar momentum/shape formulation and fixed trips;
  add turbulent kinetic-energy shape/shear-lag closures as one coherent model.
- Initialize the viscous wake from both trailing-edge layers and retain wake
  momentum for a drag diagnostic.

Exit: Blasius and attached Falkner–Skan cases pass for momentum thickness,
displacement thickness, shape factor, and wall shear; station refinement and
stagnation treatment are quantified.

### M5 — two-way viscous–inviscid interaction

The reduced attached channel converges with conservative two-way wall
feedback on four station grids. Its outer equation is one-dimensional
continuity. The [attached Joukowski test](../verification/joukowski/README.md#unfiltered-attached-airfoil)
passes the unfiltered surface feedback checks on both 320² grid placements
with prescribed L/c = 0.01 and Anderson depth 16. The
[downstream wake experiment](../verification/joukowski/README.md#downstream-wake-feedback)
feeds the wake mass-deficit gradient back into the finite-volume solve and
checks both residuals. The [wake transport model](../verification/joukowski/README.md#transported-wake-energy-and-shear)
advances momentum, kinetic-energy shape and turbulent shear. The optional
[surface transport model](../verification/joukowski/README.md#surface-to-wake-shear-matching)
supplies the wake inlet shear from both trailing-edge states. The
[streamline-aligned wake](../verification/joukowski/README.md#streamline-aligned-viscous-wake)
converges on both placements at 240², 320² and 400². The wake drag change
at s/c = 0.25 is smaller than the grid-placement spread on every grid.
The straight wake remains the default. Trip and transition length are prescribed.
The [coupling sensitivity study](../verification/joukowski/README.md#coupling-sensitivity)
checks BL station spacing, domain extent, residual tolerance and wake length
on two placements. All ten cases converged. Moving the grid changed pressure
drag by about 1.5% even at zero feedback. Resolve this sensitivity before
claiming stable pressure drag.
The [pressure integration study](../verification/joukowski/README.md#leading-edge-pressure-recovery)
locates about 97% of the inviscid pressure-drag error in the first 5% of
chord at 320². The optional cubic fit reduces the bias at all three
resolutions. Its 320² grid-placement spread grows, so the fixed-trip
control retains the original tapered, shared-nose fit.
The [constrained cubic study](../verification/joukowski/README.md#leading-edge-conditioning)
checks exact and computed potentials on ten grids. Across six offsets at
320² the pressure-drag range falls by 83% relative to the earlier cubic.
Both coupled runs converge, but the centered case needs 49 updates and
the inviscid drag error is negative. The new fit remains experimental.
The [square-root fit](theory/05-leading-edge.md) `focal_nose` then removes
the cause. Inviscid drag at 320² is 0.00005 to 0.00020 over six offsets,
and coupled surface drag agrees with the wake value to about 3%.
The [coupled NACA 0012](theory/08-coupling.md#a-trailing-edge-of-finite-angle) (issue #27) converges
from 0° to 4° at 160² and 320² and at 5° at 320². Runs at 6° and above stop in the uncoupled start,
where the laminar layer separates ahead of the trip.

- Implement four independently callable operations: outer residual at
  prescribed wall flux, edge-state sampling, BL residual evaluation, and
  conservative displacement-flux mapping.
- Land one-way diagnosis first, then damped fixed-point interaction, then a
  quasi-simultaneous/coupled residual with line search and admissible states.
- Track surface layers and the viscous wake together while keeping the lifting
  wake state separate.

Exit: fixed-trip attached airfoil converges every residual block; displacement
flux balances; pressure/profile drag is stable to outer mesh, BL stations,
wake length, domain, and coupling tolerance.  Publish inviscid, one-way, and
converged two-way results side by side.

### M6 — adaptation, transition, and first validation release

- Add one conservative coarse/fine interface, then solution-driven adaptation
  with hysteresis.
- Add a documented amplification-envelope transition model plus trip override.
  *Status:* the envelope method, the onset rule and `one_way_transition` are in (issue #16).
  The grid study is done: three of its frozen limits are not met at the planned fine grids,
  and about 190 cells per chord are needed for 0.1 in $N$. The NLF(1)-0416 comparison is
  done, on panel-method speeds: on the held-back brackets the upper-surface median error is
  0.035c against a frozen 0.025c, so it is not met, and the lower surface has too few
  scored brackets (1) to judge. The NACA 0012 free-transition record and the XFOIL comparison
  (issue #38) are done. They showed that the default shape rule overpredicts $N$ on airfoils (issue #45).
  A finite-difference laminar layer, `amplification_shape: finite_difference`, gives $N$ within 5%
  of the reference on those airfoils (issue #45). It is not the default. Rerun with it, the
  NLF(1)-0416 upper-surface bias grows and most upper-surface onsets become laminar separation.
  The cut-cell solver now takes NLF(1)-0416, turned about its trailing edge (issue #33). Its
  pressure is within 0.0024 and 0.0010 RMS of the panel method at 128 and 256 cells per chord.
  Its lift is low by a converging 0.0028 and 0.0015, outside the frozen relative limit below
  $c_l$ = 1.2. It now runs coupled in that frame with a fixed trip, and exports its field (issue
  #54), with a refined region too; cells holding two pieces of fluid are issue #55.
- Run Ladson NACA 0012 fixed/free transition and Somers NLF(1)-0416, with
  development and holdout conditions frozen before model calibration.

Exit: signed errors and numerical/experimental/input uncertainties are stored;
failed polar points remain visible; the declared profile-drag and transition
tolerances pass on holdouts.

### M7 — finite wing and aircraft expansion

- Add spanwise circulation, a finite-wing lifting sheet, relaxed wake
  alignment, quasi-3D BL strips, section loads, root bending, and independent
  Trefftz-plane induced drag.
  *Status:* the vortex lattice, `aero-wing`, is in (issue #17), with spanwise circulation,
  section loads, root bending and independent Trefftz-plane induced drag. Elliptic wings have
  $e$ within 0.2% of the lifting line. At 160 × 8 panels near- and far-field drag agree within
  1.3% on the elliptic wing of aspect ratio 8 and within 2.1% on a cranked, swept wing. Boundary-layer
  strips and profile drag are in too (issue #41), with flags for tips, roots, kinks,
  sweep and spanwise flow, and no total when a strip separates. The layers can also displace the strips'
  flow and take off lift (issue #75). The strips' thickness can act on the lift too (issue #78). Still
  open: the 3D field (issue #40) and wake alignment. Started before the M6 comparisons passed: the NLF(1)-0416 upper-surface
  tolerance is not met.
- Validate the NACA 0012 semispan wing before wingtip or wing–body production
  work.  Flag tips, roots, junctions, reversed flow, and regions outside strip
  model validity.
  *Status:* compared (issue #42), and not validated. At 60 psf the lattice, with the tunnel
  walls, has a median error of 6.0% in section load, nearly always too high, against a frozen
  5%, at most 15.5% against 10%, and root bending is within 7% at 4°, 6° and 8° but 8.2% at
  −4°. The error grows as the speed falls, which is unexplained. A boundary layer alone is not
  expected to close the gap, because Ladson's section slope is within 1.5% of the lattice's.
  With layers that take off lift (issue #75) the median error is 1.0% and root bending is within 3.1%, but the
  largest error is 13.2%, at 95% of the semispan and 8°. That was two errors cancelling: with thickness as well
  (issue #78) the median is 7.4% and the largest error 17.4%, next to the root at −4°. About 7% of the load is unexplained, so the
  wing is still not validated.
  A second comparison (issue #99), with the seven tapered wings of NACA TN 1270, whose wall corrections are stated: with
  thickness and layers the lift slope is 2.5% to 4.1% above the measured smooth one on the four wings that can be run, against a
  limit of 2%, and it should lie below it. So the full model is too high on a second set of wings, by 2.5% at the least. The
  sections of those wings, compared with NACA Report 824 in two dimensions, are 4.4% to 5.4% too steep. That is about
  what the wings' excess over the smooth wings calls for, within the accuracy of the tests, 2.5% (issue #105: why the section is too steep. XFOIL has the same excess, once its equation at a sharp edge is out of the way). None of this tests the semispan
  wing's tunnel walls, so that wing's excess is still unexplained. Two of the four wings could be run only after issue #100 gave the coupled section a second,
  gentler start. The other three, with roots of 22.1% and 24%, still cannot: 40% to 52% of their area couples at −2°, because the
  layer at the trailing edge nears separation there, which the attached layers and their march cannot pass (issue #102).

Exit: measured section pressures/span loading and a paired tip increment pass;
near/far-field drag and load integration are consistent.  Only then proceed to
clean-aircraft controls and, separately, weak-transonic fluxes.

### The wing on cut cells

Decided by the owner on 23 December 2026: the production method stays the one named at the top of this plan, potential flow on
a cut-cell grid, in three dimensions and from a surface mesh. The vortex lattice was meant as a first step towards it: it gives span
loads quickly, and its sheet is the known flow the grid needs. Thickness, layers, tail and slipstream were then built on the
lattice, and the wing on cut cells was left for last. It now comes first, and nothing more is added to the lattice until its trial is judged.

A sharp trailing edge must lie on a grid plane ([decision](decisions/refined-grid.md#decision)), and circulation that varies along the
span has not been tried. So a trial comes before any production code
([#40](https://github.com/khalilsb/Telltale/issues/40)):

1. A straight, untwisted NACA 0012 wing, against the 3D panel method of `aeroflow.thick_panel`. *Status:*
   [done](decisions/wing-cut-cells.md). The lift is within 0.12% and the load inboard of 90% within 0.2% at 128 cells per chord, after a first run missed its limits and
   the sheet was changed near the tip. The treatment of the tip still has a length to choose, and the drag from the pressure is good to about 0.0004 since a [better fit at the nose](decisions/wing-cut-cells.md#a-better-fit-at-the-nose).
2. The same wing with twist and with sweep, where the edge cannot stay on one grid plane. *Status:*
   [done](decisions/wing-cut-cells.md#step-2-sweep-twist-and-dihedral) for an edge that is straight from root to tip, dihedral included. The grid is slanted along the edge. At 128 cells per chord the lift of three such wings
   is within 0.13%, 0.12%, 0.15% of the panel method and the load inboard of 90% within 0.11%, 0.13%, 0.35% of its peak, after a first run missed one limit and the sheet was changed near the root. A bent or curved edge is still to come.
3. A wing read from a surface mesh ([#82](https://github.com/khalilsb/Telltale/issues/82)). *Status:* [done](decisions/wing-cut-cells.md#step-3-a-wing-from-a-surface-mesh) for STL files and a straight
   trailing edge. A mesh gives the lift of the same wing from formulas within 0.007%. A turboprop-like wing without camber and kink, for which there is no formula, is within 0.01% of the panel method in lift and 0.17% in load inboard of 90%, with no setting changed.
   One limit was missed, the mass balance of one cell in one of twelve runs. CGNS files wait for a real export. [`aero flow`](guide/flow.md) runs the solver on such a mesh and shows the flow in 3D.

If step 2 works, cut cells carry the wing, and the lattice stays as a quick check. If it does not, the fallback is a 3D
panel method on the surface mesh ([#83](https://github.com/khalilsb/Telltale/issues/83)), with a linear Mach correction.

Four gaps stay on either route, and they block the first use of this plan, ranking at matched lift in cruise and climb:

- coupled layers on thick cambered sections at working lift ([#102](https://github.com/khalilsb/Telltale/issues/102));
- section drag at higher lift and for thick sections: on the NACA 4412, 4415 and 4418 its mean up to a lift of 0.6 is [within 6% of the measured one](theory/10-validation.md#the-drag-of-the-same-sections),
  but thickness costs too little drag. On the NACA 230-series, without a break in the mean line, that error is [smaller but not gone](theory/10-validation.md#sections-without-the-break-in-the-mean-line). With predicted transition the same case can
  [converge to two states](theory/10-validation.md#one-case-two-converged-states) whose drag differs by 5% and more, so this comes first. And there is no measured wing drag;
- layers at a Mach number, and flow at a Mach number around a body on cut cells ([#9](https://github.com/khalilsb/Telltale/issues/9));
- sections beyond the four-digit family.

### Towards a regional turboprop

What the lattice and its strips have, and what comes after the wing on cut cells. The order of steps 4 to 6 depends on the trial above.

| Step | Issue | What it adds |
|---|---|---|
| 1 | [#79](https://github.com/khalilsb/Telltale/issues/79) | Done: sections and thickness that vary along the span, and a Mach number. Still to come: five-digit sections, and layers at a Mach number |
| 2 | [#80](https://github.com/khalilsb/Telltale/issues/80) | Wing, tail and fin in one case. Their loads, the derivatives with incidence, sideslip and setting, the neutral point and trim are in, inviscid and without thickness. Still to come: derivatives with the rates of roll, pitch and yaw, thickness and a Mach number |
| 3 | [#81](https://github.com/khalilsb/Telltale/issues/81) | Round jets, and a propeller's slipstream from its measured profiles of speed and swirl, are in. On the PROWIM wing the jump of the section lift across the slipstream is 42% to 62% too high. Still to come: a propeller from its thrust and torque, and two turning the same way ([#96](https://github.com/khalilsb/Telltale/issues/96)) |
| 4 | [#82](https://github.com/khalilsb/Telltale/issues/82) | Import of a surface mesh, for example from Pointwise. [STL files, faults and sections](guide/surface-mesh.md) are in. Still to come: a format with names and marked edges |
| 5 | [#83](https://github.com/khalilsb/Telltale/issues/83) | Fuselage and nacelles with a 3D panel method |
| 6 | [#40](https://github.com/khalilsb/Telltale/issues/40) | The wing on cut cells and its 3D field. Moved to the front, [see above](#the-wing-on-cut-cells) |

No result for a tail or a fin is to be called validated while the load of the semispan wing above is unexplained.
Compressible flow in the cut-cell solver ([#9](https://github.com/khalilsb/Telltale/issues/9)) is a separate task.

## Immediate work queue

The C++ library and manufactured-flow runner cover the 2D uniform-grid part
of M1. Python supplies independent verification and campaign tooling.

The [mesh and field diagnostics](../verification/joukowski/README.md#mesh-and-flow-field)
now cover both grid placements before and after feedback. The first
straight-line projection rises about 0.00354c by 0.5c downstream.
The fully iterated path rises 0.00352–0.00353c over the same arc length.
For new airfoil comparisons, retain mesh, speed, pressure and feedback
plots alongside the scalar convergence history.

1. Prepare an independent subsonic airfoil comparison, starting with
   coordinate-defined NACA 0012 geometry, matched trip locations and
   pressure and force output. Keep the matched Joukowski cases as
   regression controls. Keep tracking signed inviscid pressure
   drag and the slow residual near the trip with the constrained fit.
   Retain the 5° laminar case and the 1° surface-only control. Preserve the
   raw residual test and track the [5,120-interval channel failures](../verification/attached/README.md#prescribed-transition-length).
2. Compare the attached solution with an independent airfoil solver and
   fixed-trip measurements before using drag for design comparisons.
   Use the same 0.25c wake sampling distance throughout grid refinement.
3. In parallel with M3, specify the BL state vector and select the exact
   compressible laminar/turbulent closures—this choice must be made as a whole,
   not by mixing unrelated correlations.
4. ~~Compare lifting backends before choosing one.~~ Dropped: [AMReX was chosen](decisions/refined-grid.md).
5. ~~Demonstrate a conservative coarse/fine interface crossing the wake.~~ Done for one refined
   region ([chapter 3](theory/03-lift.md#refined-region)).

AMReX has been tried on a sphere, a wake jump and thin edges. The
[decision page](decisions/refined-grid.md) adopts it for step 5, which now runs on it, and for the finite wing. PETSc becomes useful when the
coupled residual and block preconditioner exist.
