# Finite wings

`aero-wing` computes the loads of a finite wing with a vortex lattice: span loading,
lift, induced drag, moments and root bending. The lattice is inviscid, has no thickness and, without a
[Mach number](#mach-number), no compressibility. [Chapter 11](../theory/11-finite-wings.md) derives it and shows how it
was checked. With a `boundary_layer` block it also gives the [profile drag](#profile-drag), and if
you ask for it, [the lift the layers take away](#lift-with-boundary-layers). The field `thickness` adds
[the lift that thickness gives](#lift-with-thickness).

```powershell
.\build\msvc\Release\aero-wing.exe --case examples\wing.json --out build\wing.json
```

`--out -` writes the result to the screen instead.

![Lattice and wake of a cranked wing](../figures/wing-lattice.png)

## The case file

[examples/wing.json](../../examples/wing.json) is a tapered wing of span 11 with 2% camber,
2° of washout and a little sweep and dihedral:

```json
{
  "sections": [
    {"y": 0, "x_leading": 0, "z": 0, "chord": 1.6, "twist": 0},
    {"y": 5.5, "x_leading": 0.15, "z": 0.2, "chord": 1.0, "twist": -2}
  ],
  "camber": {"maximum": 0.02, "position": 0.4},
  "lattice": {"chordwise": 6, "spanwise": 40},
  "alpha": [0, 2, 4, 6],
  "moment_reference": [0.33, 0, 0]
}
```

Axes: $x$ downstream, $y$ to the right tip, $z$ up. Use any length unit; the free-stream speed
is 1. `aero-wing` ignores fields it does not know, so a misspelled optional field silently
takes its default. Check a new case against `schemas/wing.schema.json`, which rejects them:

```powershell
python -m pip install jsonschema
python -c "import json, jsonschema; jsonschema.validate(json.load(open('examples/wing.json')), json.load(open('schemas/wing.schema.json')))"
```

It prints nothing when the case is valid.

| Field | Meaning |
|---|---|
| `sections` | The right half-wing, from the root to the tip, with `y` increasing. The left half is the mirror image. Between sections everything varies linearly with `y` |
| `y` | Span position of a section, 0 at the root |
| `x_leading` | Leading edge, downstream. Sweep is `x_leading` growing with `y`. Default 0 |
| `z` | Leading-edge height. Dihedral is `z` growing with `y`. Default 0 |
| `chord` | Chord. Zero is allowed only at the tip |
| `twist` | Incidence of the section in degrees, nose up positive, about its leading edge. Default 0 |
| `camber` | NACA four-digit mean line on every section. Default flat. A section can [have its own](#sections-that-vary-along-the-span) |
| `maximum` | Maximum camber / chord: 0.02 for a NACA 24xx |
| `position` | Its position / chord: 0.4 for a NACA 24xx. Default 0.4 |
| `thickness` | Maximum thickness / chord, such as 0.12, acting on the lift. Default: a thin wing. See [below](#lift-with-thickness). A section can [have its own](#sections-that-vary-along-the-span) |
| `mach` | Mach number of the free stream, below 1. Default 0, incompressible. See [below](#mach-number) |
| `lattice` | Panels. Default 4 chordwise and 40 spanwise, cosine spacing |
| `chordwise` | Panels along each chord, evenly spaced |
| `spanwise` | Strips across the whole span, an even number, for cosine spacing |
| `spacing` | `cosine` (default): strips narrow towards the tips. `sections`: one strip between each pair of sections, and `spanwise` is ignored. Add intermediate sections to refine |
| `alpha` | Incidence in degrees, one value or a list |
| `beta` | Sideslip in degrees, positive with the stream going from the right tip to the left. Default 0 |
| `moment_reference` | Point the moments are taken about. Default the origin |
| `circulation` | Prescribe the circulation of every panel instead of solving for it, row by row from the leading edge, each row from the left tip. Needs a single `alpha` |
| `panels` | Also write every panel. Default false |
| `boundary_layer` | Boundary layers on every strip, and the profile drag. See [below](#profile-drag) |
| `slipstreams` | Round jets through the wing: of uniform speed, or a propeller's slipstream with its profile of speed and swirl. See [below](#slipstreams) |

## The result

Rounded, and cut to the third incidence and the first strip:

```json
{"schema_version": "1.0",
 "geometry": {"span": 11.0, "area": 14.297, "mean_chord": 1.2998, "aspect_ratio": 8.463, "chordwise": 6, "spanwise": 40},
 "points": [{"alpha": 4.0, "beta": 0.0,
             "far_field": {"lift": 0.4370, "drag": 0.007243, "side": 0.0},
             "near_field": {"lift": 0.4371, "drag": 0.007013, "side": 0.0},
             "span_efficiency": 0.9915, "moment": [0.0, -0.0742, 0.0], "root_bending": 0.04554,
             "strips": [{"y": -5.4915, "chord": 1.0009, "circulation": 0.01623, "lift": 0.000797}, "..."]}, "..."]}
```

- `far_field` holds lift, induced drag and side force from the Trefftz plane, as coefficients on
  the projected area. **Use these.**
- `near_field` holds the same from the forces on the lattice. Its drag converges to the
  far-field drag slowly, and in general only if the chordwise and spanwise panels are refined
  together. The difference between the two shows how fine the lattice is.
- `span_efficiency` is $e=C_L^2/(\pi A C_{D_i})$ from the far field.
- `moment` holds the moments about `moment_reference`, around $x$, $y$ and $z$ by the
  right-hand rule. Roll is positive with the right wing up, pitch nose up and yaw nose left.
  Roll and yaw have the opposite sign to the usual body-axis $C_l$ and $C_n$. Pitch is on the
  mean chord $S/b$, the other two on the span.
- `root_bending` is the bending moment of the right half about the root, on
  $\tfrac12\rho U^2 S b$, positive tip up. An elliptic load gives $C_L/(3\pi)$.
- `strips` gives each strip's span position, chord, total circulation and near-field lift
  (force / $\tfrac12\rho U^2$, per strip). Summed and divided by the area, the strip lifts give
  the near-field lift coefficient. The section lift coefficient is
  $2\,G/(U\,c)$ with $G$ the strip's `circulation`.
- With `"panels": true`, `panels` gives each panel's control point, normal, area, bound
  vortex, circulation and pressure jump $C_{p,\text{lower}}-C_{p,\text{upper}}$.

## Profile drag

Add a `boundary_layer` block to march the layers on every strip, as a two-dimensional section at
the strip's lift ([chapter 12](../theory/12-wing-strips.md)).
[examples/wing-profile-drag.json](../../examples/wing-profile-drag.json) is the wing above with

```json
"boundary_layer": {
  "section_thickness": 0.12,
  "reynolds": 3e6,
  "trip_x_over_c": 0.05
}
```

| Field | Meaning |
|---|---|
| `section_thickness` | Maximum thickness / chord, the same everywhere, at most 0.4. Leave it out if the `sections` have their own `thickness`. With `camber`, at most 0.2 here, it makes a NACA four-digit section, in this example a 2412. Sections thinner than about 2% fail near the nose |
| `reynolds` | Reynolds number on the free stream and the mean chord. Each strip uses its own chord. At most $10^9$ |
| `trip_x_over_c` | Trip on both sides of every strip, ahead of the drag station. Transition is still predicted ahead of it. A strip fails if its flow stagnates behind the trip. On a NACA 0012 the stagnation point is at 0.018c at a section lift coefficient of 1.0, and at 0.042c at 1.5. Default: no trip |
| `transition_length_over_c` | Distance from 25% to 75% intermittency, in local chords. Default 0, an abrupt switch |
| `turbulent_model` | `head` (default) or `energy_shear_lag`. With `displacement` coupling only `energy_shear_lag`, which is then the default |
| `transition` | Settings of the predicted transition, as in [aero-solve](case-file.md) |
| `n_critical` | Amplification $N$ at which transition starts. Default 9 |
| `amplification_shape` | Shape factor fed to the growth rate, as in aero-solve: `falkner_skan_wedge` (default), `falkner_skan_lambda`, `thwaites_fit` or `finite_difference` |
| `at_laminar_separation` | `transition` (default): switch there and flag the strip. With `displacement` coupling the laminar layer runs on past separation instead, and `n_critical` alone decides. `fail`: report the strip as failed. `aero-solve` fails by default |
| `drag_station_x_over_c` | Where the layers end and the drag is taken. Further forward, strips march to a higher lift, and the drag is a few percent lower. Default 0.98. Not with `displacement` coupling, whose layers run to the trailing edge |
| `section_panels` | Panels on the section. Default 400, or 512 with `displacement` coupling |
| `coupling` | `one_way` (default): the layers do not change the lift. `displacement`: they do. See [below](#lift-with-boundary-layers) |
| `stations` | Also write the edge speed and the layer along every strip. Default false |

`beta` must be 0. Each point of the result then has its own `boundary_layer` block. Rounded, at
4° and for one strip near the root:

```json
{"profile_drag": 0.00934, "total_drag": 0.01658,
 "marched": {"profile_drag": 0.00934, "area_fraction": 1.0}, "doubtful_area_fraction": 0.038,
 "strips": ["...", {"y": 0.216, "chord": 1.576, "area_fraction": 0.0476, "reynolds": 3638645,
   "lift_coefficient": 0.491, "section_alpha": 1.92, "sweep": 0.0, "spanwise_speed": 0.0099,
   "upper": {"transition_x_over_c": 0.05, "transition_cause": "trip",
             "end": {"speed": 0.913, "theta": 0.00408, "delta_star": 0.00720, "H": 1.764}},
   "lower": {"...": "..."},
   "profile_drag": 0.00911, "flags": [], "failure": null}, "..."]}
```

- `total_drag` is the profile drag plus the far-field induced drag.
- **`profile_drag` and `total_drag` are `null` if any strip failed.** `marched` then holds the sum
  over the strips that did not fail, and the share of the area they cover. Each failed strip
  says in `failure` on which `side`, at which `x_over_c` and for what `reason` it stopped. A
  failure near the trailing edge is not a sign of stall: the lift at which it happens
  [depends on the drag station](../theory/12-wing-strips.md#where-a-strip-fails).
- On a wing tapered to a point, the last strips may fail for want of a Reynolds number
  (`low_reynolds`). `marched` then still covers nearly all of the area.
- `flags` marks strips where a two-dimensional section is a doubtful model: `tip`, `root`,
  `kink`, `sweep`, `spanwise_flow` and `low_reynolds`. `doubtful_area_fraction` is the share of
  the area with any of them. `laminar_separation`, `laminar_shape_held` and
  `laminar_to_drag_station` say something about transition on
  that strip. [Chapter 12](../theory/12-wing-strips.md#when-a-strip-cannot-be-trusted) gives
  the limits.
- Lengths in `end` are in strip chords, and speeds in free streams. The strip's `profile_drag` is
  per unit of its own area.
- The layers do not change the lift or the induced drag, unless `coupling` is `displacement`.

![Transition, section lift and profile drag along a wing](../figures/wing-strips.png)

## Lift with boundary layers

A boundary layer pushes the flow away from the wall, most of all on the upper side near the
trailing edge, and the section loses lift. With `"coupling": "displacement"` each strip's flow is
solved again around its layers and its wake, and the lattice again with the lift that is left, until they
agree ([chapter 12](../theory/12-wing-strips.md#strips-that-change-the-lift)).
[examples/wing-coupled.json](../../examples/wing-coupled.json) is the wing above with

```json
"boundary_layer": {
  "section_thickness": 0.12,
  "reynolds": 3e6,
  "trip_x_over_c": 0.05,
  "transition_length_over_c": 0.01,
  "coupling": "displacement"
}
```

Each incidence takes a few seconds to half a minute. Every load in the result then
includes the effect of the layers, and `boundary_layer.coupling` keeps the loads without it.
Rounded, at 4°:

| | One way | Coupled |
|---|---:|---:|
| Lift coefficient | 0.4370 | 0.3998 |
| Induced drag coefficient | 0.00724 | 0.00607 |
| Root bending | 0.0455 | 0.0416 |

```json
"coupling": {"converged": true, "passes": 5, "coupled_area_fraction": 1.0,
             "one_way": {"far_field": {"lift": 0.4370, "...": "..."}, "near_field": {"...": "..."},
                         "moment": ["..."], "root_bending": 0.0455}}
```

- **Check `converged` first.** It is true when the strips and the lattice agree and no strip failed.
- `coupled_area_fraction` is the share of the area whose layers were coupled. A strip that cannot
  be coupled says why in `failure`. In the lattice it loses as much incidence as
  the coupled strips next to it, so the lift is still an estimate for the whole wing. If no strip
  can be coupled, the lift is the one-way lift.
- Each strip adds `incidence_lowered`, the incidence in degrees that its layers are worth, and
  `one_way_circulation`, its circulation without them. With [`thickness`](#lift-with-thickness) the first is the sum of
  both effects, and the second includes the thickness.
- Each strip also adds `updates`, how many times its section and its layers were solved again, over all passes and over every
  start that was tried, and `gentle_start`. That is true if the strip was last begun afresh with the second, gentler start
  ([chapter 12](../theory/12-wing-strips.md#how-far-the-start-reaches)), or failed with it. Many updates on strips with a
  `failure` say where the time of a slow run goes.
- Give a transition length. An abrupt switch can keep a strip from converging. Without a trip, nearly half of the sections
  that were tried at a Reynolds number of 1 million do not converge.
- **Without a trip, `profile_drag` from coupled layers is too low.** On six sections it is [4% to 9% below the measured drag](../theory/10-validation.md#one-case-one-answer) at a Reynolds number of
  6 million, and more so on thick ones, so a ranking favours thick sections. The result does not depend on the start of the iteration.
- `section_thickness` shapes the flow that the layers see. It does not act on the lift by itself. On a real section,
  thickness raises the lift slope by nearly as much as the layers lower it, so give
  [`thickness`](#lift-with-thickness) as well.
- The method is for attached layers. With the trip at 0.05c, a NACA 0012 strip couples up to a section
  lift coefficient of about 1.0 at a Reynolds number of 6 million and 0.85 at 3 million, and a
  NACA 2412 strip up to about 0.95 at both.

## Lift with thickness

A thick section has a steeper lift slope than a thin one, by 10% for a NACA 0012. With `thickness` each strip gets the
lift of its thick section ([chapter 12](../theory/12-wing-strips.md#thickness-in-the-lift)).
[examples/wing-thickness.json](../../examples/wing-thickness.json) is the wing above with

```json
"thickness": 0.12
```

The section is a NACA four-digit one on the case's `camber`. `thickness` is at most 0.4,
and the camber then at most 0.2. In a case with a `boundary_layer` block and one thickness for the whole wing, `section_thickness` must be the same
number. `beta` must be 0, and `circulation` cannot be prescribed. It adds less than a second per incidence. Rounded, at 4°:

| | Thin | Thickness | Layers (`displacement`) | Both |
|---|---:|---:|---:|---:|
| Lift coefficient | 0.4370 | 0.4770 | 0.3998 | 0.4343 |
| Induced drag coefficient | 0.00724 | 0.00862 | 0.00607 | 0.00716 |
| Root bending | 0.0455 | 0.0497 | 0.0416 | 0.0452 |

```json
"thickness": {"converged": true, "passes": 5, "zero_lift_alpha": {"lattice": -2.077, "section": -2.149},
              "incidence_lowered": ["...", -0.521, "..."],
              "thin": {"far_field": {"lift": 0.4370, "...": "..."}, "...": "..."}}
```

- **Check `converged` first.** Every load in the result includes the thickness. `thin` keeps the loads without it and
  without layers.
- `incidence_lowered` is the incidence in degrees that the thickness takes off each strip. It is usually negative: the
  strip gains lift.
- `zero_lift_alpha` is the zero-lift angle of the lattice's own thin section and of the thick one.
- With `displacement` coupling, `converged`, `passes` and `incidence_lowered` in this block belong to the wing with
  thickness and *without* layers, whose loads are in `coupling.one_way`. For the result itself check
  `boundary_layer.coupling.converged`. There, each strip's `incidence_lowered` is the total of both effects, and
  `incidence_lowered_by_thickness` the part from thickness.
- Against a 3D panel method, a rectangular NACA 0012 wing of aspect ratio 6 has 1.1% too little lift, in place of 7.5%
  without `thickness`. The load is 2% low at 0.6 chords from the tip and 8% low right at it.
- The sections are compared as if the wing were not swept. On a swept wing the gain is too small: the lift is about 1% low
  at 20° of sweep and 2 to 4% low at 35°.
- It is not necessarily closer to a measurement. On the one measured wing the errors
  [grew](../theory/10-validation.md#with-thickness-as-well).

## Sections that vary along the span

A real wing is thicker at the root than at the tip, and often has another camber there. Each entry of `sections` takes its own `thickness` and
`camber`, next to its chord and twist ([chapter 12](../theory/12-wing-strips.md#sections-that-vary-along-the-span)).
[examples/wing-varying.json](../../examples/wing-varying.json) has roughly the proportions of a regional turboprop's wing: aspect ratio
11, a straight middle part, 18% thick there and 13% at the tip.

```json
"sections": [
  {"y": 0, "chord": 2.6, "thickness": 0.18},
  {"y": 4.8, "chord": 2.6, "thickness": 0.18},
  {"y": 12.3, "x_leading": 0.3, "z": 0.3, "chord": 1.4, "twist": -2, "thickness": 0.13, "camber": {"maximum": 0.03, "position": 0.4}}
],
"camber": {"maximum": 0.02, "position": 0.4}
```

- Between two sections the thickness and the height of the mean line, both as parts of the chord, vary linearly. Each strip uses the section at
  its middle.
- A section without its own `camber` has the wing's. A section without its own `thickness` has the wing's too. If any section has a
  thickness, they all need one, from either place.
- If the sections have their own thickness, leave `section_thickness` out of a `boundary_layer` block: the layers then run on each strip's own
  section. If only the camber varies, the block still needs it.
- With one section for the whole wing the result gives one pair of zero-lift angles. Here `zero_lift_alpha` holds a list for the lattice and
  one for the section, with a value for each strip, and `section_thickness` lists the thickness of each strip:

```json
"thickness": {"zero_lift_alpha": {"lattice": [-3.109, "...", -2.076, "..."], "section": [-3.229, "...", -2.189, "..."]},
              "section_thickness": [0.1301, "...", 0.1800, "..."], "...": "..."}
```

At 4° and Mach 0.5, against the same planform with one NACA 2416 section everywhere:

| | Own sections | One section |
|---|---:|---:|
| Lift coefficient | 0.6674 | 0.6351 |
| Induced drag coefficient | 0.01289 | 0.01172 |
| Root bending | 0.0706 | 0.0659 |

## Mach number

With `mach` the loads follow linear subsonic theory ([chapter 11](../theory/11-finite-wings.md#mach-number)).
[examples/wing-mach.json](../../examples/wing-mach.json) is the wing with thickness above and

```json
"mach": 0.5
```

`beta` must be 0, `circulation` cannot be prescribed, and a `boundary_layer` block is refused, because the layers are incompressible.
Rounded, at 4°:

| | Mach 0 | Mach 0.5 |
|---|---:|---:|
| Lift coefficient | 0.4770 | 0.5300 |
| Induced drag coefficient | 0.00862 | 0.01064 |
| Root bending | 0.0497 | 0.0552 |

```json
"mach": {"number": 0.5, "critical_pressure": -2.133, "lowest_pressure": ["...", -1.00, "..."], "reaches_sound": false}
```

- `critical_pressure` is the pressure coefficient at which air reaches the speed of sound at this Mach number.
- With `thickness`, `lowest_pressure` gives the lowest pressure coefficient on each strip's section, and `reaches_sound` is true if any
  strip goes below the critical one. **Do not use the loads then.** The estimate is on the optimistic side: a real suction peak is
  stronger, so keep a margin.
- Everything else in the result belongs to the real wing at this Mach number: the geometry, the strips, the circulation and the pressure
  jumps.
- With `thickness` the lift is probably too low above about Mach 0.6.

## Slipstreams

A `slipstreams` block puts the wing in round jets, of uniform speed or with a propeller's profile of speed and swirl
([chapter 14](../theory/14-slipstream.md)). Each jet is a tube along the free stream. Inside it the onset speed is
higher, and its edge keeps the same pressure on both sides and the flow parallel to it.
[examples/wing-slipstream.json](../../examples/wing-slipstream.json) is the case of Lan (1974): a wing of aspect ratio 5.25,
taken as rectangular, with a jet 0.6 chords wide on its middle.

```json
"lattice": {"chordwise": 4, "spanwise": 80},
"slipstreams": [{"y": 0, "radius": 0.3, "speed": 1.3605, "ahead": 30, "behind": 10, "panels": {"around": 24, "along": 32}}]
```

| Field | Meaning |
|---|---|
| `y` | Span position of the jet's axis, 0 or more. A jet at `y` > 0 has its mirror image at −`y`, as the wing has |
| `radius` | Radius of the jet |
| `speed` | Speed in the jet over that of the free stream. 1 gives the wing alone. Every field of a jet is required but `panels` |
| `ahead` | Length of the tube ahead of the wing's leading edge at `y` |
| `behind` | Length of the tube behind the wing's trailing edge at `y` |
| `panels` | Source panels on the tube. Default 24 around and 32 along |
| `profile` | A propeller's slipstream: the speed and the swirl inside the jet. Optional; see [below](#a-propellers-slipstream) |
| `around` | Panels around the tube, a multiple of 4, at least 8. They are narrowest where the tube meets the wing's plane |
| `along` | Panels along the tube, an even number, at least 4. They are closer together at the wing |

The axis runs along the free stream through the trailing edge at `y`, so the wake lies in the tube's middle plane. The span is cut
at each edge of every jet, and each piece gets cosine spacing of its own, so a strip edge lies on each cut. Each piece's count is
rounded, so `geometry.spanwise` can be a few more than `spanwise`: 42 for 40 on the wing of the example. A strip is inside a jet if its middle
is.

These are refused:

- a jet whose edge lies within one mean strip width (span over `spanwise`) of a tip, on the wing or beyond it, a jet with one
  edge on the wing, a jet beside the wing, and jets (mirror images included) whose edges are less than a strip width apart. A wing
  wholly inside a jet on its middle is allowed;
- a trailing edge that is not at the height of the axis across a jet, from dihedral or a change of twist there;
- a `mach` other than 0, `thickness`, a `boundary_layer` block, `beta` other than 0, `circulation`, `"panels": true`, sections
  with their own `thickness`, and `sections` spacing;
- more than 8,192 unknowns, wing panels and tube panels together.

Rounded, at 4°:

| | Wing alone | With the jet |
|---|---:|---:|
| Lift coefficient | 0.2806 | 0.2918 |
| Section lift coefficient at the middle, on the free stream | 0.336 | 0.396 |

Inside the jet the strips lift more, but less than their dynamic pressure, 1.851 times the free stream's, would give by strip
theory: the jet is narrow, and its edge lets the flow around the wing escape.

```json
"near_field": {"lift": 0.2918, "drag": null, "side": null},
"far_field": {"lift": null, "drag": null, "side": null},
"span_efficiency": null, "moment": null, "root_bending": null,
"slipstreams": [{"largest_source": 0.0393}],
"strips": [{"y": -2.6227, "chord": 1.0, "circulation": 0.00647, "lift": 0.0000827, "speed": 1.0}, "..."]
```

- Only the lift is written. The drag, side force, moments, root bending, span efficiency and the far field are null: no check
  covers them yet.
- Each strip gives the `speed` it meets, 1 or that of its jet. Its section lift coefficient on the free stream is
  $2\,v\,G/c$ with $v$ that speed and $G$ its `circulation`. `lift` stays on the free stream's dynamic pressure, so the strips
  still sum to the lift coefficient.
- `largest_source` is the largest strength of the tube's sources, over the free stream's speed. It grows with the incidence and
  with the difference of the speeds, and is 0 when the jet has the free stream's speed. It comes from the panels next to the wing,
  so it changes with the panels around and along; use it to see that a jet acts, not as a measure of its effect.
- `geometry` adds `tube_panels`, the number of source panels on all tubes.

Lan's case, which `aero-wing` meets within 0.015 outboard but not at the middle of the jet, and the other checks, are in
[chapter 14](../theory/14-slipstream.md).

### A propeller's slipstream

Behind a propeller the speed changes with the distance from the axis. The swirl turns the flow up on the side where the blades go
up, and down on the other. A `profile` gives both against the distance `r` from the jet's axis, for each side. This is the
PROWIM jet of [chapter 14](../theory/14-slipstream.md#the-propeller), as `aeroflow.propeller` makes it, with 5 of its 89 radii, in
metres:

```json
"slipstreams": [{"y": 0.3, "radius": 0.11344, "speed": 1.18905, "ahead": 0.2018, "behind": 2.4,
                 "profile": {"r": [0.0529, 0.0627, 0.0804, 0.1001, 0.1139],
                             "inboard":  {"speed": [0.985, 1.193, 1.254, 1.262, 1.018], "upwash": [0.103, 0.128, 0.110, 0.082, -0.007]},
                             "outboard": {"speed": [1.068, 1.171, 1.285, 1.293, 1.043], "upwash": [-0.025, -0.128, -0.136, -0.122, -0.094]}}}]
```

| Field | Meaning |
|---|---|
| `r` | Distances from the axis, increasing from 0 |
| `inboard`, `outboard` | The two sides. Inboard is toward the root, $\lvert y\rvert$ below `y`, on the jet and on its mirror image alike. So the mirror image carries the mirrored swirl, as behind a reflection plate. For a jet at `y` = 0, inboard is $y < 0$ |
| `speed` | Onset speed over the free stream's, at each radius |
| `upwash` | Velocity normal to the free stream and the span, upward, over the free stream's speed, at each radius |

- Each strip inside the jet meets the speed and the upwash at the distance of its middle from the axis. Between the radii they
  are linear; beyond them, up to the jet's edge, they keep the first or the last value. When the piece of span inside a jet
  has an odd number of strips, the middle one lies on the axis and takes the mean of the two sides.
- The jet's own `speed` is then used only in the condition at its edge.
- A profile of the jet's own speed without upwash gives the same result as no profile.
- Each strip also writes its `upwash`.
- Two propellers turning the same way, as on the ATR 42, need the mirror image's swirl the other way round. That is not
  supported.

`aeroflow.propeller.slipstream` makes the jet from profiles of total pressure rise and swirl measured behind the disc. It uses
the actuator disc of the same thrust ([chapter 14](../theory/14-slipstream.md#the-propeller)):

```python
from aeroflow import propeller
s = propeller.slipstream(y=0.3, radius=0.118, x_measured=0.063, x_wing=0.2618, q=1500, density=1.2,
                         pressure={"inboard": (r_over_R, dpt), "outboard": (r_over_R, dpt)},   # Pa
                         swirl={"inboard": (r_over_R, vt), "outboard": (r_over_R, vt)},        # m/s, in the sense of rotation
                         up="inboard", ahead=0.2018, behind=2.4)
case["slipstreams"] = [s.tube]          # also s.thrust_coefficient, s.radius and s.speed
```

## Choosing the lattice

- Spanwise strips set the span loading and the induced drag. On an elliptic wing of aspect
  ratio 8, 40 strips of 4 panels give $e$ within 0.04% of 160 strips.
- Chordwise panels matter for the pitching moment of a cambered wing. With 4 of them a NACA 24xx wing has its lift and root
  bending within 0.2% of those with 32, but its pitching moment about the quarter chord is 8% too small. Use 8 for 2%, or 16 for 0.3%. With the `position` of the camber below 0.3 or above 0.6, use 16 for the lift too
  ([chapter 11](../theory/11-finite-wings.md#camber-and-the-panels-along-the-chord)).
- To bring the near-field drag to the far-field drag, refine the chord with the span. With 4
  chordwise panels, adding strips alone leaves it about 1% low on an elliptic wing and more
  than 2% low on the cranked wing above. Doubling both counts together closes the gap.
- Keep panels from becoming much narrower in span than they are long in chord on wings with
  dihedral. With one chordwise panel and hundreds of strips, their near-field lift drifts away
  from the far-field lift, by 0.8% at 320 strips on the cranked wing above.
- `aero-wing` takes at most 8,192 panels, because the matrix is dense.

## Known limits

- The lift, the induced drag and the pressures have compressibility only with `mach`, by linear theory and without shock waves, and
  never together with boundary layers. Thickness changes them only with `thickness`,
  and viscosity only with `"coupling": "displacement"`. Both act as a change of each strip's incidence: the pressure
  jumps in `panels` are those of an inviscid strip with the right lift, not with the right shape.
- Profile drag has not been compared with a measured wing. With the default settings the section
  drag behind it is 1.8% low on average against Ladson's NACA 0012 at 6 million, tripped, with
  errors from −6.8% to +3.2%.
- The wing does not stall. Strips that separate are reported, not modelled.
- `displacement` coupling stops where the layer at a strip's trailing edge nears separation, which a thick or cambered section
  reaches at low lift ([chapter 12](../theory/12-wing-strips.md#how-far-the-start-reaches)). With a trip at 0.08c and a Reynolds
  number of 4 million, a strip couples from −4° up to about these incidences, in steps of 2°:

  | Thickness | No camber | 2% camber | 4% camber |
  |---|---|---|---|
  | 12% | 8° or more | 8° or more | 6° |
  | 15% | 8° or more | 8° or more | 4° |
  | 18% | 8° or more | 4° | 0° |
  | 21% | −2° to 2° | 0° | −4° only |
  | 24% | 0° only | −2° | not at all |

  So a wing with a thick cambered root cannot be run with thickness and layers together at its working lift yet
  ([issue #102](https://github.com/khalilsb/Telltale/issues/102)). Check `coupled_area_fraction`. A strip that fails takes the
  change of incidence of its neighbours, so a few failed strips move the lift little, but their profile drag is missing.
  Such a wing is also slower: every strip that fails tries both starts again on each pass of the wing. `updates` shows which
  strips the time goes to ([chapter 12](../theory/12-wing-strips.md#how-far-the-start-reaches)).
- Against seven measured tapered wings with NACA 44-series sections and aspect ratios of 8 to 12
  ([chapter 10](../theory/10-validation.md#seven-tapered-wings)), the lift slope of the thin wing is 2.6% to 6.5% too high, and
  with `thickness` alone 12% to 21%. With thickness and layers and a trip, on the four wings that can be run and near zero lift,
  it is 2.7% to 4.3% above the smooth wing's, where it should lie below it, against a limit of 2%. The section behind the strips
  is the likely cause: with layers its lift slope is 4.6% to 5.5% above the measured one on sections 12% to 18% thick
  ([chapter 10](../theory/10-validation.md#the-sections-behind-these-wings)). Expect a wing with thickness and layers to have
  at least 2.7% to 4.3% too much lift slope.
- All sections belong to the NACA four-digit family. The five-digit and other sections of real transport wings are not available yet.
- The wake is straight along the free stream. It does not roll up.
- Against one measured wing, a rectangular NACA 0012 of aspect ratio 5.9, the section load has
  a median error of 6% in the scored runs at 60 psf, nearly always too high, and at most 15.5%.
  The error is larger at lower speed, up to 30% at 15 psf. At 99% of the semispan the load is
  a third to a half too low
  ([chapter 10](../theory/10-validation.md#the-naca-0012-semispan-wing)). With `displacement` coupling the
  median at 60 psf is 1.0% and the largest error 13.2%, near the tip at 8°. That was two errors cancelling: with
  [thickness as well](../theory/10-validation.md#with-thickness-as-well) the median is 7.4% and the largest error 17.4%,
  next to the root at −4°. Near the tip at 8° it is then 9%. About 7% of this
  wing's load is unexplained, so do not treat these wing loads as validated.
- A slipstream is a straight round jet along the free stream, of the radius it has at the wing. A propeller is given by its
  measured profiles, not by its thrust and torque. There is no nacelle, the wing does not change the propeller, and the layers
  behind a propeller are not modelled. Against Lan's method the load added at the middle of his jet is
  0.018 to 0.023 too high ([chapter 14](../theory/14-slipstream.md)). On the PROWIM wing the jump of the section lift across the
  slipstream is 42% to 62% higher than measured, against a limit of 20%. The swirl's part is 42% too high, and the part that grows
  with the incidence is too high as well, for a reason not known ([chapter 14](../theory/14-slipstream.md#prowim)).
- Wind-tunnel walls are not part of `aero-wing`. For a closed rectangular tunnel,
  `aeroflow.tunnel` in Python gives the incidence they add.
