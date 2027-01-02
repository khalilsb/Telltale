# Changelog

Versions follow [semantic versioning](https://semver.org). While the version is below 1.0,
a minor version may change case files or results.

## Unreleased

### Changed

- **Coupled sections and wings with predicted transition have [one answer per case](docs/theory/10-validation.md#one-case-one-answer). Results change.** Transition is predicted on the wall speed without the suction of its own switch, and laminar separation no longer sets it
  ([chapter 12](docs/theory/12-wing-strips.md#transition-that-does-not-feel-its-own-switch)). On five sections that were not used to develop this, the drag from both starts agrees within 0.003%, and from 14 other critical amplifications within 0.01%, where it was up to 14% apart. At 6 million all 45 cases converge, where 35 did.
  Three limits are missed: one section converges from 9 of 14 starts and not 10, transition is 0.059c ahead of XFOIL's against 0.05c, and the drag 9.0% above XFOIL's against 5%.
  **The smooth drag now lies further below NACA Report 824:** 4.0%, 5.2% and 9.3% on the NACA 4412, 4415 and 4418, and 6.2%, 6.5% and 9.2% on the 23012, 23015 and 23018. Three limits that were met are missed. Transition held too far forward had hidden part of this.
  With a trip, results change only where a layer turns turbulent ahead of it: wing lift slopes rise by up to 0.3%. Uncoupled layers do not change. The test is `wing-one-answer`.

### Added

- `aero verify --part k/n` runs the k-th of n parts of the tests. CI runs four on each system at once.
- The drag of the NACA 23012, 23015 and 23018 against NACA Report 824 ([chapter 10](docs/theory/10-validation.md#sections-without-the-break-in-the-mean-line)), as the test `wing-section-drag-230`. Their mean line has no break. At 6 million and smooth, the mean error over lifts from −0.4 to 0.3 is −3.6%, −4.1% and −6.7%, and the NACA 23018
  has 3.1% too little drag against the 23012, over the four lifts of five that it reaches. Four limits are missed: 5% and 3% for these two, and 3% for the ratios of the tripped sections to the rough ones. The lift at which transition on the lower side leaves the nose is within 0.1 of the measured one.
  **A finding about every smooth section with coupled layers:** with predicted transition the same case has [many converged states](docs/theory/10-validation.md#one-case-many-converged-states), about 10% apart in drag, by the start of the iteration. The abrupt switch to turbulent at laminar separation causes the separation that keeps it in place, often well ahead of the predicted transition. No results change. `aero-verify --coupled-section` takes `n_critical`, one or one for each run, and gives the amplification at transition.
- The drag of the NACA 4412, 4415 and 4418 against NACA Report 824 ([chapter 10](docs/theory/10-validation.md#the-drag-of-the-same-sections)), as the test `wing-section-drag`. At 6 million and smooth, the mean error over lifts from 0 to 0.6 is +1.7%, 0.0% and −6.0%.
  Two limits are missed, both on the NACA 4418: 5% for that error, and 3% for its drag over that of the NACA 4412, which is 7.5% too low. The model gives thickness too little drag. The level moves by about 5% with the number of panels, because transition is nearly always at laminar separation by the break of the mean line. `aero-verify --coupled-section` also gives the place and the cause of transition. No results change.
- A search for the error in the drag of the swept wing on cut cells ([record](verification/wing/drag-cause-limits.md), #40). It is at the nose. On a section, two errors of opposite sign hide each other there at 128 cells per chord. The cause is still not known. Leaving the cut cells whose centre lies inside the wing out of the
  fit brings the wing with sweep, twist and dihedral from 23% to 6%, but the turboprop-like one from 8% to 16%, against a limit of 10%. It also misses the check on the NACA 43013 wing at 64 cells, 0.028 against 0.02. So it was not kept, and no results change. The trial solver gets the settings `slab`, which halves the memory for a section, and `inside`.
- A better pressure at the nose of a wing on cut cells ([decision page](docs/decisions/wing-cut-cells.md#a-better-fit-at-the-nose), #40). The error came from the way the wall speed is read out of the solution: a polynomial cannot follow the flow near a singularity just inside the nose
  ([cause](docs/decisions/wing-cut-cells.md#why-the-pressure-at-the-nose-is-wrong)), and the flat pieces of wall lie a little inside the round one. The trial solver now uses square-root coordinates at the real wall. The drag from the pressure at 128 cells per chord is within 0.0005 of the right value on
  five cases. One limit was missed: on the wing with sweep, twist and dihedral the error is 23% of the induced drag, against 10%. Lift and load do not change. The solver now needs wings prepared by this version. `aero flow` prepares them itself.
- The flow around a wing in 3D ([guide](docs/guide/flow.md), [decision page](docs/decisions/wing-cut-cells.md#the-flow-around-the-wing), #40, #82). `aero flow` takes an STL file, runs the trial solver, and writes one page that opens in a browser without a network:
  pressure on the wing, its mesh, the cut cells, slices of the flow, streamlines and the air behind the wing. The solver has to be built first. The trial's program gives the velocity at any point. Its error on a known flow is 1.1% at 128 cells per chord. One of the limits was missed:
  1.06% against 1% at a tenth of a chord from the wall. The pressure on the first 1% of the chord is not reliable. No results of the programs change.
- A wing from a surface mesh ([guide](docs/guide/surface-mesh.md), [decision page](docs/decisions/wing-cut-cells.md#step-3-a-wing-from-a-surface-mesh), #40, #82). `aero mesh` reads an STL file, reports holes, overlaps, flipped normals, tiny
  and stretched panels and a missing trailing edge, and prepares the wing for the trial on cut cells. From its mesh a wing has the lift it has from formulas within 0.007%. A tapered, twisted turboprop-like wing without camber is within 0.01% of the 3D panel method in lift and
  0.17% in load inboard of 90%, with no setting changed. One limit, on the mass balance of single cells, was missed in one of twelve runs. Only STL files and straight trailing edges so far. `lofted_wing` gets taper and a thickness that changes along the span. No results of the programs change.
- The trial of a wing on cut cells, with sweep, twist and dihedral ([decision page](docs/decisions/wing-cut-cells.md#step-2-sweep-twist-and-dihedral), #40). The grid is slanted
  so that the straight trailing edge stays on one of its planes. The lift of three wings is within 0.2% of a 3D panel method at 128 cells per chord, and the load inboard of 90% within 0.4% of its peak. The first settings missed one limit,
  and the sheet was changed at the root after that.
  Bent and curved edges, surface meshes and the drag from the pressure are not covered yet. `aeroflow.thick_panel` gets `lofted_wing` for such wings. No results of the programs change.
- A trial of a wing on cut cells, outside the programs ([decision page](docs/decisions/wing-cut-cells.md), #40). A smooth vortex sheet with
  a circulation that varies along the span carries the jump of the wake, and AMReX solves the rest. On a straight NACA 0012 wing
  the lift is 0.12% below a 3D panel method at 128 cells per chord, and the load inboard of 90% is within 0.2%. The first settings missed their limits, and the
  sheet was changed after that. The drag from the pressure cannot be used yet. Sweep, twist and surface meshes are not covered yet. `aeroflow.thick_panel` gets the option `wake_angle`.
- The coupled section beside XFOIL 6.99 on the NACA 0012, 4412, 4415 and 4418
  ([chapter 10](docs/theory/10-validation.md#the-section-beside-xfoil)). Results do not change. The slope with layers is 2.1%, 2.3%,
  4.5% and 10.8% above XFOIL's, against a limit of 2%: recorded as not met. XFOIL leaves the wake's sources out of its equation at a
  sharp trailing edge, and exact flows favour counting them, as the model does. With its edge opened by
  0.00011 chords XFOIL does not use that equation, and has the model's slope within 0.5%. So the excess over the measured slopes is not
  a fault of this code alone. What causes it is still open (#105). `aero-verify` gets the option
  `edge_feels_wake`, for checks only.
- The lift slope of the NACA 4412, 4415 and 4418 with coupled layers against NACA Report 824
  ([chapter 10](docs/theory/10-validation.md#the-sections-behind-these-wings)). No change to the programs. The sections are 4.4%,
  5.3% and 5.4% above the measured smooth slope, against a limit of 2%: recorded as not met (#105). That is about what
  the excess of the four wings of NACA TN 1270 calls for, within the accuracy of the tests (2.5%).
- A second, gentler start for the coupled section of `aero-wing`, tried when the first one fails (#100,
  [chapter 12](docs/theory/12-wing-strips.md#how-far-the-start-reaches)). `"coupling": "displacement"` now finds sections whose
  shape factor at the trailing edge is up to 2.78, where the largest was 2.26: with 4% camber, a NACA 4412 to 6° in place of 2°,
  and a NACA 4418 to 0° where it did not couple at all. Sections that coupled before give the same numbers. Two more wings of
  NACA TN 1270 can be run; their slopes are 2.5% and 4.1% above the measured smooth ones, against a limit of 2%: recorded as not
  met. Thicker cambered roots at working lift still do not couple (#102). A wing on which strips still fail is slower than
  before, ten times in one case; the first entry under "Changed" takes back part of that (#103).
- A second measured wing: the seven tapered NACA 44-series wings of NACA TN 1270, with aspect ratios of 8 to 12, whose wall
  corrections are stated (#99, [chapter 10](docs/theory/10-validation.md#seven-tapered-wings)). No change to the programs. With
  thickness and coupled layers the lift slope is 2.9% and 3.9% above the measured smooth one on the two wings that could be run
  at first, against a limit of 2%: recorded as not met. The thin lattice is 2.6% to 6.5% high. The coupled layers did not
  converge on the five wings with roots of 18.4% or thicker (#100); the entry above brings two of them in.
- Wings in round jets of uniform speed, such as a propeller's slipstream without its swirl, in `aero-wing` (#81,
  [chapter 14](docs/theory/14-slipstream.md)). A `slipstreams` block gives each jet's span position, radius, speed and
  length. Its edge is a layer of source panels that keeps the pressure and the flow direction the same on both sides, solved
  with the lattice in $g = U\Gamma$, and a strip edge lies on each cut. Only the lift and the strip loads are written; the
  drag, moments and far field are null. Equal speeds give the wing alone, a wide tube gives the lift times $(U_j/U)^2$
  within $3\times10^{-5}$, and a small wing in a round open jet and closed tunnel gives the classic corrections within 0.7%
  and 2.6%. Against Lan (1974), the load added meets its limit of 0.015 outboard but is 0.018 to 0.023 too high at the
  middle of the jet, and the spread of Lan's lift added over the panel counts is 2.5% against 2%: these three limits are
  recorded as not met. Cases without a slipstream give the same output as before, byte for byte.
- A propeller's slipstream from its measured profiles (#81, [chapter 14](docs/theory/14-slipstream.md#the-propeller)). A
  slipstream takes a `profile`: the speed and the upwash at radii from the axis, for the inboard and the outboard side.
  `aeroflow.propeller.slipstream` makes one from the total pressure and the swirl measured behind the disc. A slender wing in
  such a slipstream meets the exact load within 1.0%. On the PROWIM wing (Veldhuis 2005) the jump of the section lift across
  the slipstream is 42%, 47% and 62% too high at 0°, 4° and 8°, against a limit of 20%: recorded as not met. The swirl's
  part is 42% too high, and the part that grows with the incidence is too high as well. Two propellers turning the same
  way are not supported (#96).
- Sections whose sides cross the chord line, such as NLF(1)-0416 and NACA 6412, in the cut-cell
  solver ([chapter 3](docs/theory/03-lift.md#sides-that-cross-the-chord-line)). `aero airfoil`
  gives their nose by index (`nose_index`) and asks for `"frame": "trailing_edge_bisector"`. The
  solver then turns the section about its trailing edge until the edge's bisector is horizontal,
  and turns the results back. An exact drooped Kármán–Trefftz section checks it. On NLF(1)-0416
  the pressure is within the limits frozen before the first run, with RMS errors of 0.0024 and
  0.0010 at 128 and 256 cells per chord. The lift is low by a nearly constant 0.0028 and 0.0015,
  which converges, but misses the frozen relative limit below $c_l$ = 1.2; those values are
  recorded as not met. One-way boundary layers run in this frame.
- Coupled boundary layers on sections turned about their trailing edge (#54,
  [chapter 3](docs/theory/03-lift.md#nlf1-0416-coupled)). Wall and wake speeds pass into the turned
  solve unchanged, and the wake leaves the edge along the bisector of its walls. The wake and
  wall-flux files stay in the turned frame; `diagnostics.json` adds `frame_pivot`. NLF(1)-0416 at
  a Reynolds number of 6 million, tripped at $x/c$ = 0.05, converges in 15 to 18 updates and loses
  16% of its one-way lift at 0°; the part lost falls as $Re^{-0.17}$ up to 96 million. An exact
  drooped Kármán–Trefftz section with wall and wake sources checks the frame.
- Refined regions on sections given with `nose_index`, and turned about their trailing edge (#54,
  [chapter 3](docs/theory/03-lift.md#a-sheet-along-the-middle-of-the-section)). The vortex sheet
  that carries the wake's jump runs along the middle of the section as a chain of straight pieces,
  halved where one leaves the body; each piece's jump is moved onto the wake by a winding number.
  The region turns with the section, and `diagnostics.json` gives the box solved as
  `refined_region_solved`. NLF(1)-0416 turned, with a one-way layer, matches the uniform grid
  within its own placement spread at 128 and 256 cells per chord, at 0° and −2°, under limits
  frozen before the runs, and runs about ten times faster. AMReX's refusal of a face the wall meets more
  than twice now says to use more cells.
- `--field` on sections turned about their trailing edge (#54). The grid, body and velocities
  stay in the turned frame, and `mesh.json` adds `frame_angle_deg` and `frame_pivot`, which turn
  them back ([chapter 3](docs/theory/03-lift.md#sides-that-cross-the-chord-line)).
- A finite wing as a vortex lattice: `aero-wing`, with sweep, taper, dihedral, twist and a
  NACA mean line ([chapter 11](docs/theory/11-finite-wings.md), [guide](docs/guide/wing.md)).
  It gives span loads, near- and far-field forces, moments and root bending. Elliptic wings
  of aspect ratio 4 to 20 have a span efficiency of 0.998 to 1. On the elliptic wing of
  aspect ratio 8 the near-field drag is within 1.3% of the far-field drag at 160 × 8 panels,
  and on a cranked, swept wing within 2.1%. In general the chordwise and
  spanwise panels must be refined together for the two to converge. An independent
  ring-vortex lattice in `aeroflow.wing` reproduces the circulation to 2e-15.
- Profile drag of a finite wing: a `boundary_layer` block in `aero-wing`
  ([chapter 12](docs/theory/12-wing-strips.md), [guide](docs/guide/wing.md#profile-drag)). Each
  strip is a thick NACA four-digit section at the strip's lift, from a new panel method in C++,
  with both layers marched at its own Reynolds number. Strips whose layers separate are
  reported one by one, and the total is then withheld. Tips, roots, kinks, sweep and strong
  spanwise flow are flagged. The layers do not change the lift.
- Boundary layers that change the lift of a wing (#75): `"coupling": "displacement"` in the
  `boundary_layer` block of `aero-wing` ([chapter 12](docs/theory/12-wing-strips.md#strips-that-change-the-lift),
  [guide](docs/guide/wing.md#lift-with-boundary-layers)). Each strip's panel method gets wall blowing and wake
  sources from its own layers, and the lattice is solved again with the incidence the layers cost. The result keeps the
  loads without it under `coupling.one_way`. A strip loses as much lift as the cut-cell solver coupled in two
  dimensions, within 0.7 points on NACA 0012 and 2412. One limit agreed before the runs is not met: against the
  semispan wing of NASA TM-110148 the largest load error is 13.2%, limit 10%. The median error falls from
  6.0% to 1.0%, which the next entry shows to be two errors cancelling
  ([chapter 10](docs/theory/10-validation.md#with-strips-that-change-the-lift)).
- Thickness that changes the lift of a wing (#78): the field `thickness` in `aero-wing`
  ([chapter 12](docs/theory/12-wing-strips.md#thickness-in-the-lift), [guide](docs/guide/wing.md#lift-with-thickness)),
  alone or with boundary layers. Each strip gets the lift of its thick section, compared with the lattice's own thin
  section. Without the field every output is byte-identical. A new 3D panel method, `aeroflow.thick_panel`, is the
  reference. Limits agreed before the runs are met for zero thickness, the lifting line and Ladson's slope, and **missed
  in two places**. Against the panel method a rectangular wing of aspect ratio 6 has 1.12% too little lift (limit 1%) and
  up to 3.8% too little load inboard of 90% of the semispan (limit 2%), an effect of the thick tip. On the semispan wing
  of NASA TM-110148 the median load error is 7.4% (limit 5%), the largest 17.4% (limit 10%), and root bending at −4° is
  9.9% off (limit 7%) ([chapter 10](docs/theory/10-validation.md#with-thickness-as-well)).
- A Mach number for wings (#79): the field `mach` in `aero-wing` ([chapter 11](docs/theory/11-finite-wings.md#mach-number),
  [guide](docs/guide/wing.md#mach-number)). Loads follow linear subsonic theory by Göthert's rule, checked against simple sweep
  theory, the lifting line and the rule applied outside the program. With `thickness` the result also says where the flow reaches the
  speed of sound. Not together with boundary layers. Without the field the output is unchanged.
- Wing sections that vary along the span (#79): `camber` and `thickness` inside `sections` of `aero-wing`
  ([chapter 12](docs/theory/12-wing-strips.md#sections-that-vary-along-the-span),
  [guide](docs/guide/wing.md#sections-that-vary-along-the-span)), with boundary layers and at a Mach number too. On a tapered wing that is
  18% thick at the root and 12% at the tip the lift is 0.3% below a 3D panel method. `aeroflow.thick_panel` now solves tapered wings
  as well. Without the new fields the output is unchanged.
- `aero-aircraft`, a program for several lifting surfaces that feel each other, such as a wing, a tailplane and a fin (#80)
  ([chapter 13](docs/theory/13-several-surfaces.md), [guide](docs/guide/aircraft.md)). It gives the loads of each surface and of all together, at
  incidence and in sideslip. It is inviscid, without thickness or a Mach number, and no measurement has been compared with it. `aero-wing` is unchanged.
- `aero-aircraft` gives the derivatives with incidence, sideslip and setting and the neutral point with `derivatives`, and finds the incidence and the tail setting for a given lift without pitching
  moment with `trim` (#80) ([chapter 13](docs/theory/13-several-surfaces.md#stability-and-trim), [guide](docs/guide/aircraft.md#stability-and-trim)). Without a fuselage, nacelles
  and propellers the aircraft looks more stable than it is.
- The implementation plan names its target, a regional turboprop like the ATR 42, and the steps towards it (#79 to #83).
- Coupled runs of NACA 2412 in the two-dimensional study, with the wake along the chord line and along the
  bisector of the trailing edge ([chapter 8](docs/theory/08-coupling.md#a-cambered-section)).
- A comparison of the vortex lattice with the NACA 0012 semispan wing of NASA TM-110148
  ([chapter 10](docs/theory/10-validation.md#the-naca-0012-semispan-wing)). Its 30,000
  cruise-wing pressures are read from the report's vector plots. On the scored held-back runs
  the lattice's section load has a median error of 6.0% (limit 5%) and at most 15.5%
  (limit 10%), nearly always too high, so the tolerance frozen before the run is not met.
- Coupled runs on airfoils with a finite trailing-edge angle ([guide](docs/guide/coupled-runs.md#an-airfoil-with-a-sharp-trailing-edge)).
  The Kutta condition there now allows for wall blowing and wake sources, checked against exact flows
  ([chapter 3](docs/theory/03-lift.md#sources-at-the-edge)). The new wall fit `focal_edges` gives the speed at such an
  edge to 1% of the free stream, against 5 to 8% before ([chapter 4](docs/theory/04-wall-speed.md#at-a-trailing-edge-of-finite-angle)).
  NACA 0012 converges from 0° to 4° on two grid positions, and with panels of 0.004 at the edge its lift slope moves 66%
  of the way from the inviscid to Ladson's ([chapter 10](docs/theory/10-validation.md#naca-0012-with-displacement-feedback)). `aero airfoil` has `--tail-panel`, and
  the coupling driver has `--case`, `--trip-x`, `--start-fit`, `--start-steps` and `--start-from`. The lift lost to the layer
  still grows by 0.4 points when the panels at the edge shrink from 0.004 to 0.001 of a side
  ([chapter 8](docs/theory/08-coupling.md#what-the-lift-loss-depends-on)).
- NACA 0012 with predicted transition ([chapter 10](docs/theory/10-validation.md#naca-0012-with-predicted-transition)).
  Ladson's three points at 6° now run at 320² cells, but their drag depends on the grid, and at 560² they stop. His
  points at 8° still stop. Beside an XFOIL polar at 1 million, transition is 0.10c upstream at the same
  lift, at the median, and the drag is higher by 14% within ±3° and by 3% beyond.
- A finite-difference laminar layer as a reference. It shows that the default shape rule of
  predicted transition overpredicts $N$ by about 30% on two airfoils
  ([chapter 6](docs/theory/06-boundary-layers.md#the-shape-rules-on-an-airfoil)). The rule is unchanged.
- `aeroflow.tunnel`: the incidence a closed rectangular wind tunnel adds to a wing, by images.
- Predicted transition, `boundary_layer.method: one_way_transition`. The envelope $e^N$
  method (XFOIL's `DAMPL`) runs on the Thwaites march, with $H$ from exact Falkner–Skan
  profiles. Transition starts at the first of $N = N_{\text{crit}}$, the trip and laminar
  separation. By default a case whose layer separates first stops with an error;
  `at_laminar_separation: transition` switches there instead. New output `transition.json` and columns `amplification` and
  `amplification_shape_factor` ([chapter 6](docs/theory/06-boundary-layers.md#predicted-transition)).
- A grid and placement study of predicted transition on exact Joukowski and Kármán–Trefftz
  wall speeds ([chapter 9](docs/theory/09-verification.md#predicted-transition-on-cut-cell-wall-speeds)).
  Three of its frozen limits are not met at the planned fine grids. About 190 cells per chord
  keep $N$ within 0.1 at every placement tried. On the cambered section the runs at 320² and
  finer stop in the turbulent march near the trailing edge, after both onsets.
- A comparison of predicted transition with Somers' measurements on the NLF(1)-0416
  (NASA TP-1861), with brackets read from the report's plots and checked against the scans,
  on panel-method edge speeds ([chapter 10](docs/theory/10-validation.md#nlf1-0416-transition)).
  On the 11 scored held-back points, where N reaches N_crit first, the upper-surface onset
  is a median 0.035c downstream of the measured bracket, against a limit of 0.025c set
  before the run, so it is not met. The largest
  error, 0.068c, is within its 0.10c limit. Too few lower-surface points could be scored to
  judge, because the model's lower layer separates at 0.56–0.59c, ahead of nearly all the
  measured brackets.
- `aero-verify --transition`, which runs the laminar march, the envelope method and the
  turbulent march on given edge speeds, with an optional trip, and reports the onset, its
  cause and the layer states.
- The verification report marks limits that a study froze and did not meet as "not met,
  known", instead of a failure. `checks.check` takes `known_unmet`.
- `aero airfoil`, which writes a case from a NACA four-digit number or a coordinate file. It
  closes an open trailing edge on request.
- Geometry `airfoil_points`: an airfoil given as a closed list of wall points, with camber and
  a finite trailing-edge angle. See [Your own airfoil](docs/guide/own-airfoil.md).
- Outer boundary `free_air`, for any airfoil. It measures the body's far field from the
  solution, so a small box gives the lift of open air.
- Checks against exact Kármán–Trefftz flows.
- A breakdown of the difference between surface and wake drag in coupled runs, over three
  grids ([chapter 8](docs/theory/08-coupling.md#where-the-last-3-goes)).
- An independent linear-vorticity panel method, `aeroflow.panel`, and a NACA 0012 comparison
  with it at 4° and 8°.
- Coupled runs from 0° to 5° with a trip at 5% chord. They converge on both grid positions
  ([chapter 8](docs/theory/08-coupling.md#from-0-to-5)).
- `boundary_layer.trip_x_over_c`, which trips each side at a chordwise position, as a wind-tunnel
  strip does.
- The first comparison with measurements: NACA 0012 against Ladson's lift and drag and two
  pressure data sets, with points held back until the settings were frozen
  ([chapter 10](docs/theory/10-validation.md)). Drag is within 6%. Lift is inviscid, so it is
  6–17% high. Runs at 6° and 8° stop with laminar separation before the trip.
- A boundary-layer failure now names the side and the distance from stagnation, in its message
  and in `failure.side` and `failure.s_over_c`. Each coupled run ends with one line that says
  whether it converged and, if not, why.
- A trial of AMReX for the refined grid, with a
  [decision](docs/decisions/refined-grid.md) to build on it. The trial is a separate prototype
  and changes nothing in Telltale.
- `grid.refined_region`, which halves the cells in a rectangle around the airfoil. It conserves
  mass at the edge, and the wake can leave through it without changing lift
  ([chapter 3](docs/theory/03-lift.md#refined-region)). It needs a build with AMReX
  (`-DTELLTALE_AMREX=ON`) and does not work with coupled runs yet.
- `transition.amplification_shape: finite_difference`, a laminar layer with history for the
  growth rate ([chapter 6](docs/theory/06-boundary-layers.md#a-laminar-layer-with-history)).
  It solves Prandtl's equations by finite differences on the edge speeds, and its $N$ is within
  5% of the reference layer on 20 airfoil cases (within 0.6% at $N$ = 6 and 9), against 30% high
  for the default rule. A two-equation method with exact Falkner–Skan closures, as in XFOIL, is
  still 12% high, because the airfoil profiles leave the Falkner–Skan family. The default is
  unchanged. Rerun with the new layer, the NLF(1)-0416 and NACA 0012 comparisons move
  transition aft and make most NLF(1)-0416 upper-surface onsets laminar separation; Ladson's
  points at 6° stop again ([chapter 10](docs/theory/10-validation.md#with-a-laminar-layer-with-history)).
- `aero verify --jobs N` runs up to `N` CTest tests at once, with pytest beside them (#61,
  [developer guide](docs/guide/developer.md#run-the-tests-at-once)). Tests with their own pools
  reserve their workers, and each process runs numpy's BLAS on one thread. On the development
  laptop `--jobs 16` takes CTest from 59 to 23 minutes and changes no recorded number against a
  serial run with one BLAS thread. Without `--jobs` the run is serial, as before.
  `summary.json` adds the job count and wall times.
- `aero compare A B` lists the recorded numbers in which two verification summaries differ.
- Verification scripts size their pools with `aeroflow.parallel.workers` (#61): half the
  machine when a test runs alone, what the test reserves under `aero verify --jobs`, and at most
  `AERO_WORKERS` when set. The finest runs start first, the Ladson grid study shares the
  free-transition pool, and nlf0416-cut-cells and transition-prediction run their layer solves,
  onsets and replays in their pools. Run one at a time on the development laptop, the ten tests
  affected take 905 s in place of 1656 s, and record the same numbers bit for bit.
- naca0012-xfoil runs its onsets beside the aero-wing drag run, nlf0416-transition scans the
  lower-surface jump in a pool with both Reynolds numbers at once, naca0012-panel starts its
  cut-cell runs while the panel methods are built and solves each panel angle once, and
  karman-trefftz-points starts all 17 solves at once (#61). Run one at a time, the eight tests
  take 133 s in place of 353 s, with the same numbers bit for bit.
- transition-shape-rules marches each of its 8 edge speeds once for its 20 cases and builds the
  two-equation closure table once (`two_equation_reference.march_q`, `install_closures`);
  nlf0416-brackets finds the marks and box sums once per figure; the semispan wing solves its
  lattice cases in a pool (#61). Run one at a time, these five tests take 131 s in place of 272 s,
  with the same numbers bit for bit.
- refined-region and nlf0416-refined run their cases at once (#61): 33 s and 101 s in place of
  126 s and 246 s, with the same numbers bit for bit. The tables with a seconds column
  (`refined_grid.py --rows`, `nlf0416_refined.py --csv`) still run one case at a time.
- envelope-amplification runs its reference marches in a process pool, and wing-strips its
  replays and section polars in a thread pool (#61): 21 s and 110 s in place of 42 s and 126 s,
  with the same numbers bit for bit. edge-sources reserves eight processors.
- The verification report lists the rows of a script that several tests run (ladson.py,
  nlf0416.py, naca0012_xfoil.py, semispan.py) in a fixed order: by the run's options, where it
  was by process id, which changed with the order the tests ended under `--jobs`.
- wing-lifting-line starts its 30 aero-wing runs at once in a pool, largest lattice first, and
  runs the AR 8, 160 x 8 wing once where it ran it twice (#61): 16 to 19 s in place of 41 to 46 s
  in paired runs, with the same numbers bit for bit.
- wing-strips marches each lift of its section polars once (#61): the two half-wings of the
  unit-chord wing that carries them take different lifts, where both took the same. The
  aero-wing runs use 600 processor-seconds in place of 960, and the search for the lowest lift
  that fails takes 32 s in place of 60, with the same numbers bit for bit.
- The Falkner–Skan closure table of the two-equation reference is built as two chains at once,
  outward from Blasius on each side (#61): about 11 s in place of 16, with the same table bit for
  bit. two-equation-reference and transition-shape-rules both use it.
- `solver.extra_wall_velocity_fits` makes one airfoil solve also write the wall speed of other
  fits, as columns `tangential_speed_<fit>` of surface.csv (#61). edge-sources uses it to solve
  each case once for both of its fits, in place of once per fit: half the solves, and the same
  numbers bit for bit.
- A `one_way_fixed_trip` or `one_way_transition` layer that stops also writes the laminar layer of
  `one_way_thwaites` on the same wall speeds, as `laminar_layer.csv` and `laminar_layer.json`
  (#61, [results](docs/guide/results.md#other-files)). transition-prediction reads its edge
  speeds there, where it solved each cambered case that stopped a second time: 24 solves in
  place of 28, and 390 processor-seconds of aero-solve in place of 535, with the same numbers
  bit for bit.
- The timing table and figure in the developer guide are measured again after the script pools
  and the coupled wing tests (#61): CTest takes 34 minutes one test at a time, from 59, and 20 with
  `--jobs 16`, from 23. The `COST` values in `CMakeLists.txt` are the new times.

### Fixed

- Camber on wings with few panels along the chord (#85, [chapter 11](docs/theory/11-finite-wings.md#camber-and-the-panels-along-the-chord)).
  `aero-wing` took the mean line's slope from each panel's straight line, while the flow condition is applied further back.
  With the default of 4 panels a NACA 24xx wing at 4° had 8% too little lift. The slope now comes from the control point, and
  the lift is within 0.2% of 32 panels. **Every load of a cambered wing changes.** The normals in `panels` turn with the
  slope. Wings without camber give the same bytes as before.
- `aero airfoil --close` no longer leaves a hook at the tail of cambered files whose thickness is
  laid across the mean line (#56, [guide](docs/guide/own-airfoil.md#open-trailing-edges)). It moved
  the points in y only, while the upper end lies downstream of the lower one. Files with closely
  spaced points were refused. Others imported without a warning, with 2 to 8% too much
  lift on NACA 2412, 4415, 6412 and 6406. Both sides now also meet in x, and the lift is within 0.3%
  of the built-in sections. Files whose two ends share an x give the same panels as before. Import
  affected files again.
- The coupled loop's audit of wall pieces (`aeroflow.airfoil.check_ownership`, and
  `wall_transfer.wall_pieces`) now rebuilds the grid line that the solver adds through the leftmost
  point when the nose is given by index. Without it, coupling such a section would have failed the
  audit (#54).
- The boundary layer's speed at the trailing edge now continues its last two stations in a straight
  line. It used to repeat the last one, which on a sharp trailing edge starved the last panel of
  blowing in coupled runs ([chapter 6](docs/theory/06-boundary-layers.md#stations), issue #49).
  `end_speed` in `boundary_layer.json` is now `extrapolated`. On the Joukowski airfoil with its default
  panels results move by at most 2e-5 of themselves, and with panels of 0.004 at its cusp the coupled
  lift falls by 0.3%. Coupled results on sharp edges change: NACA 0012 loses
  7.3% of its lift instead of 6.3%, and its lift slope against Ladson's closes 66% of the gap instead of
  58% ([chapter 10](docs/theory/10-validation.md#naca-0012-with-displacement-feedback)). The coupling driver takes smaller steps for four updates after the starting
  fit gives way, because full steps there now overshoot.
- `one_way_transition` no longer stops with "Thwaites displacement fit out of range" on a side
  that stays laminar into a strongly accelerating trailing edge. The shape factor is held at the
  end of the fit, and the case is flagged `laminar_shape_held_above_fit`
  ([chapter 6](docs/theory/06-boundary-layers.md#laminar-thwaites-method)).

### Changed

- A wing with coupled layers on which strips fail takes less time (#103,
  [chapter 12](docs/theory/12-wing-strips.md#how-far-the-start-reaches)). The gentle start gives up when it is stuck, and a strip
  that couples late no longer slows the whole wing down. The wing that was ten times slower takes 27% of the section updates it
  took, and 6 passes in place of 13. On seven other cases the updates fall to 71%, against a limit of 50%: recorded as not met. The
  same strips couple as before on these eight, and no lift coefficient of a strip moves by more than 0.000004. A strip near the
  edge of what the start finds can fail where it coupled before. The output of a coupled run
  gives each strip's `updates` and `gentle_start`.
- The C++ header `aero/joukowski.hpp` is now `aero/airfoil.hpp`, with `Airfoil` and
  `solve_airfoil`. Results of existing cases are unchanged.

## 0.1.0 (2026-12-15)

### Added

- Wall speed option `focal_nose`, which removes most of the false pressure drag at the
  leading edge. At 1° on a 320 × 320 grid it falls from about 0.005 to 0.0002 or less.
- Drag balance: surface pressure plus friction now agrees with the wake drag to about 3%
  in coupled runs at 1°.
- User guide, nine-chapter theory manual and a documentation site.
- `aero docs`, which writes the case-file reference from the schema.
- Example case `examples/airfoil.json` with a plotting script.
- Automatic tests on Linux and Windows, documentation builds and draft releases.

### Changed

- `focal_nose` is the default wall speed fit. **An airfoil case that does not set
  `solver.wall_velocity_fit` now gives different surface pressure and loads.** Set it to
  `original` to get the earlier results. The verification cases do this and are unchanged.

### Known limits

- Flow around a body is incompressible, for one airfoil family on a uniform grid.
- No comparison with experiments yet.
