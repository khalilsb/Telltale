# Troubleshooting

`aero-solve` stops at the first problem and prints one line. Find the message below. The
failures in a finished run are in `result.json` under `failure`.

```mermaid
flowchart TD
    A["Run the case"] --> B{"Exit code"}
    B -- 0 --> C["Converged. Check accuracy<br/>by moving the grid."]
    B -- 1 --> D{"failure.code"}
    B -- 2 --> E["Case or setup problem.<br/>Read the printed message."]
    D -- outer_solve --> F["Raise max_iterations"]
    D -- boundary_layer --> G["Pressure and lift are usable.<br/>See Boundary layer below."]
```

## Starting a run

| Message | What to do |
|---|---|
| `output directory already exists` | Give `--out` a new folder name. Results are never overwritten. |
| `expected a supported version 1.0 inviscid incompressible 2D case` | Set `flow_model` to `incompressible_potential` and `viscous_interaction` to `false`. Check that `farfield` suits the shape. |
| `unknown Joukowski wall_velocity_fit` | Use a value from the [case reference](case-file.md#solver). |
| `need at least eight cells per direction` | Use a finer grid. |
| `airfoil outside box`, `insufficient clearance around airfoil`, `insufficient clearance for wall stencils` | Make `domain` larger or the cells smaller. |
| `airfoil trailing edge must lie on y=0`, `airfoil points must run over the upper side, ...` | Order the points as in [Your own airfoil](own-airfoil.md#write-the-points-yourself). |
| `two fluid intervals`, `unresolved airfoil slice`, with `If both walls of a thin, drooped trailing edge ...` | Add `"frame": "trailing_edge_bisector"`, or write the case with `aero airfoil`, which does this for you ([Your own airfoil](own-airfoil.md#write-the-points-yourself)). Elsewhere on the body, refine or shift the grid. |
| `airfoil points given with nose_index must run counterclockwise ...` | Reverse the order of the points after the first, and set `nose_index` to the number of points less the old index. |
| `airfoil points given with nose_index must keep the upper side above y=0 and the lower side below it within 6.5 cells of the trailing edge ...` | Add `"frame": "trailing_edge_bisector"`. If it is already there, refine the grid. |
| `nose_index must not be negative` | Give the index of the nose among the points, counting the trailing edge as 0. |
| `the trailing_edge_bisector frame needs points and nose_index` | Give `nose_index`, the index of the nose among the points. |
| `the refined region's grid meets the wall more than twice on one face ...` | A thin trailing edge on large cells. Use more cells: NLF(1)-0416 needs 128 small cells per chord. |
| `the refined region's sheet along the middle of the section leaves the body ...` | Halving its pieces did not keep the sheet inside. Give more points near the trailing edge, or check that the sides do not cross each other. |
| `the trailing-edge bisector is more than 45 degrees off the chord` | Check the point order and the trailing edge. A real section never needs such a turn. |
| `repeated airfoil point` | Remove the duplicate. A closed file often repeats the trailing edge at the end. |
| `focal_edges needs an airfoil given by points` | The Joukowski airfoil has a cusp. Use `focal_nose`. |
| `[json.exception... | The file is not valid JSON, or a required field is missing. The message names the field. |

## Importing an airfoil

`aero airfoil` prints one line and writes nothing when it cannot use a section.

| Message | What to do |
|---|---|
| `the trailing edge is open by ...` | Add `--close`, or close the edge in the file ([how it closes](own-airfoil.md#open-trailing-edges)). |
| `points must start at the trailing edge ...` | Reorder the file as in [Your own airfoil](own-airfoil.md#from-a-coordinate-file). |
| `line ...: expected two numbers` | Remove text and extra columns after the title. |
| `repeated point` | Delete the duplicate. |

## Outer flow

| Message | What to do |
|---|---|
| `basis or combined flow above tolerance` | The linear solve ran out of iterations. Raise `max_iterations`. A 320 × 320 grid needs about 750. |
| `two fluid intervals on one face: refine or shift the grid` | The body splits one cell face. Change `translation_fraction` slightly or refine. |
| `isolated cut fragment`, `unresolved airfoil slice` | The grid is too coarse for the shape. Refine it. |
| `far field did not settle` | Lower `solver.nonlinear_tolerance`, or make the box larger. |
| `grid.refined_region needs a build with AMReX` | Use the [second build](install.md#optional-refined-grids), or remove the region. |
| `the refined region needs eight coarse cells and a margin of two inside the box` | Move the region inward, or enlarge the box. |
| `the refined region must reach five fine cells beyond the airfoil` | Enlarge the region. It must hold the whole airfoil. |
| `the chord line must lie on a coarse grid line` | Use a whole number for the second `translation_fraction`, and an even number of cells in y for an airfoil in the middle of the box. |
| `with a refined region the cell counts must be even` | Multigrid halves the large cells. Use even counts, and preferably ones with several factors of two. |
| `the grid lost part of the airfoil` | Part of the airfoil is thinner than the cells can hold. Use more cells. |
| `displacement needs a uniform grid for now` | Coupled runs do not work with `refined_region` yet. Remove it. |
| `singular Kutta response` | Check that the domain extends several chords and that the cut angle is sensible. |

## Boundary layer

These appear as `failure.message`. Lift and pressure drag in the same file are still valid
for the outer flow. With a fixed trip, the message starts with the side and the distance from
stagnation where the layer left the model. `failure.side` and `failure.s_over_c` hold the same two
values. For example:

```text
upper side, 0.0895 chords from stagnation: laminar separation before or at trip
```

| Message | Meaning | What to do |
|---|---|---|
| `laminar separation before or at trip` | The laminar layer separates first | Move `trip_s_over_c` forward. On a coarse grid, refine first: rough edge speeds cause false separation. |
| `laminar separation during transition` | The same, inside the transition length | Move the trip forward or shorten `transition_length_over_c` |
| `Head entrainment shape outside attached model` | The turbulent layer is separating | Reduce incidence. Separated flow is outside the model. |
| `turbulent wall separation`, `outside the attached turbulent energy branch`, `no attached energy root` | The same, with the `energy_shear_lag` model | Reduce incidence |
| `transition requires a nonnegative length and six lengths after trip` | Transition would run past the trailing edge | Shorten it or move the trip forward, or use `one_way_transition`, which allows it |
| `laminar separation before predicted transition (N = …, N_crit = …)` | With `one_way_transition`, the layer separates before $N$ reaches $N_{\text{crit}}$. `transition.json` gives both points. | Add a trip upstream, or set `transition.at_laminar_separation` to `transition`, which switches at the separation point |
| `Thwaites displacement fit out of range` | With `one_way_fixed_trip`, the laminar layer accelerates so strongly ahead of the trip that $\lambda>0.1$, beyond the displacement fit | Move the trip forward, or use `one_way_transition`, which holds the shape factor there and flags the case |
| `… at the transition onset` | The turbulent closures reject the state at the onset, often $H$ near 3.55 after laminar separation with `energy_shear_lag` | Use `head`, or add a trip upstream |
| `expected one interior negative-to-positive stagnation crossing` | Edge speed changes sign more than once at the nose | Refine, and use `focal_nose` |

For example, at 5° a trip at 30% chord fails with laminar separation, and a trip at 10% runs.
With `one_way_transition`, a case that stops in the boundary-layer march (laminar
separation, or the turbulent closures at the onset) still writes `transition.json`, so you
can see whether amplification or separation came first on each side. A case that fails
while placing the trip, before the march, does not. A `one_way_fixed_trip` or
`one_way_transition` case that stops also writes `laminar_layer.csv`: the laminar layer of
`one_way_thwaites` on the same wall speeds, with the edge speed at each station.

## Coupled runs

| Symptom | What to do |
|---|---|
| Residual levels off near the trip | Set `--transition-length 0.01`. An abrupt trip moves between panels. |
| Residual oscillates or grows | Use `--anderson-depth 16` and `--surface-transport` |
| `no convergence in N updates` | Raise `--steps`. Continue the same run into a new folder with `--replay-from OLD_FOLDER`. The message lists the last wall, wake and lift changes, so you can see which one is still too large. |
| `stopped …, boundary layer: …` | A layer left the model during the iteration. The rest of the message names the side and the place. See the table above. |
| `stopped …, outer solve: …` | The outer flow failed on a coupled update. See the outer-solver table. |
| Surface drag far from wake drag | Use `--wall-fit focal_nose` |
| On your own airfoil, the residual grows at the trailing edge | The panels there are too short. Write the case with `--tail-panel 0.004` |
| `stopped in the one-way solve, boundary layer: … no attached energy root` at about 1 chord, with `focal_edges` | Add `--start-fit focal_nose` |

On a wing with `"coupling": "displacement"`, each strip says in `failure` why it stopped:

| Message | What to do |
|---|---|
| `the layers and the outer flow did not agree` | Give a trip and `transition_length_over_c` of 0.01 |
| `no attached energy root`, `turbulent wall separation`, `the wall flow reverses before the trailing edge` | The strip carries too much lift for attached layers. Lower the incidence |
| `surface shape below turbulent fit` | Just behind the trip the layer is outside the turbulent model: too low a Reynolds number, as at a pointed tip, or too strong a favourable pressure gradient. Cut the tip off, or move the trip |

Each coupled airfoil run prints one line when it ends, and `history.json` keeps the same line as `message`.

## Build and tools

| Message | What to do |
|---|---|
| CMake cannot find `NLOHMANN_INCLUDE_DIR` | Pass the folder that contains `nlohmann/`. See [Install](install.md). |
| `No module named aeroflow` | Run `python -m pip install -e .`, or set `PYTHONPATH=python` |
| `native solver not built at ...` (skipped tests) | Build first, or set `AERO_SOLVE` to the program |
| `test_golden` fails with another compiler | Set `AERO_GOLDEN_RTOL=1e-6` |
| `aero figures` prints `skipped` | That figure needs a saved campaign in `build/` that you do not have |
