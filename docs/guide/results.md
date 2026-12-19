# Results and output files

Each run writes one folder. Always check `status` in `result.json` before using a number.

| Exit code | Meaning |
|---:|---|
| 0 | Converged |
| 1 | Finished, but not converged or failed. `result.json` says which. |
| 2 | Could not run. The reason is printed. See [troubleshooting](troubleshooting.md). |

## Which file do I need?

```mermaid
flowchart TD
    Q{"What are you<br/>looking for?"} --> A["Lift, drag, moment"] --> A1["result.json"]
    Q --> B["Pressure on the surface"] --> B1["surface.csv"]
    Q --> C["Friction and thickness"] --> C1["boundary_layer.csv"]
    Q --> D["Can I trust the solve?"] --> D1["result.json, convergence<br/>diagnostics.json"]
    Q --> E["Flow field"] --> E1["Rerun with --field<br/>field.csv, mesh.json"]
```

## result.json

| Field | Meaning |
|---|---|
| `status` | `converged`, or why it did not |
| `coefficients.lift` | Lift from surface pressure |
| `coefficients.drag_pressure` | Drag from surface pressure |
| `coefficients.drag_wake_momentum` | Profile drag from the trailing-edge momentum deficit. Needs a turbulent boundary layer. |
| `coefficients.moment` | Moment about `reference.moment_origin`, divided by dynamic pressure, area and length |
| `convergence.outer_residual` | Largest mass residual in a cell |
| `convergence.global_mass_imbalance` | Net mass error of the whole grid |
| `convergence.kutta_residual` | Error in the Kutta condition |
| `validity_flags` | Short names of the assumptions behind this result |

Do not add `drag_pressure` to `drag_wake_momentum`. The wake value is already the total
([chapter 7](../theory/07-viscous-wake.md#profile-drag)).

## surface.csv

One row per wall panel.

| Column | Meaning |
|---|---|
| `side` | `upper` or `lower` |
| `x`, `y` | Panel midpoint |
| `theta_rad` | Angle on the generating circle. For an airfoil given by points, distance along each side scaled to 0–π (upper) and π–2π (lower). |
| `tangential_speed` | Wall speed, positive counterclockwise |
| `cp` | Pressure coefficient |
| `analytic_cp` | Exact inviscid value, for comparison. Blank for an airfoil given by points. |

## boundary_layer.csv

One row per station, starting at stagnation on each side.

| Column | Meaning |
|---|---|
| `branch` | `upper` or `lower` |
| `s` | Distance from stagnation along the surface |
| `contour_arc` | Distance around the whole contour |
| `edge_speed` | Speed at the edge of the layer |
| `momentum_thickness`, `displacement_thickness`, `shape_factor` | $\theta$, $\delta^{\ast}$ and $H$ |
| `cf` | Skin friction coefficient, based on the local edge speed |
| `regime` | `laminar`, `transition` or `turbulent` |
| `intermittency` | Turbulent fraction, 0 to 1 |
| `energy_shape`, `shear_coefficient` | $H^{\ast}$ and $c_\tau$, with the `energy_shear_lag` model only |
| `amplification` | $N$, with `one_way_transition` only. Filled up to and including the onset row. |
| `amplification_shape_factor` | The $H$ fed to the growth rate, on the same rows. It differs from `shape_factor`, which is Thwaites' fit ([chapter 6](../theory/06-boundary-layers.md#the-shape-factor-fed-to-the-rate)). |

A laminar-only case has fewer columns. `boundary_layer.json` gives the stagnation point and
the state at the end of each side. Its `termination` says where the march stopped.

## transition.json

With `one_way_transition` only. It is written before the turbulent march, so it is there even
when the case later fails. `boundary_layer.json` repeats the same keys for each side, together
with the trailing-edge state.

| Field | Meaning |
|---|---|
| `transition_cause` | `amplification` ($N$ reached $N_{\text{crit}}$), `trip`, `laminar_separation` or `trailing_edge` (none of them before the end) |
| `transition_s_over_c`, `transition_x_over_c` | Where the layer switches, as distance from stagnation and as chordwise position |
| `predicted_transition_s_over_c`, `predicted_transition_x_over_c` | Where $N$ reaches $N_{\text{crit}}$. Null if it does not before separation or the trailing edge. |
| `laminar_separation_s_over_c`, `laminar_separation_x_over_c` | Where $\lambda$ reaches $-0.09$, or with `amplification_shape: finite_difference` where the finite-difference layer ends, if that is earlier. Null if neither happens. |
| `finite_difference_separation_s_over_c`, `finite_difference_separation_x_over_c` | With `finite_difference` only: where that layer separates, if it does before the trailing edge, even past Thwaites' separation ([chapter 6](../theory/06-boundary-layers.md#a-laminar-layer-with-history)). |
| `amplification_at_transition`, `amplification_at_laminar_separation` | $N$ at those points. The second shows how close the race between them was. |
| `amplification_clamped_at_transition` | The part of $N$ gained where $H$ was held at a table end. A large value means the clamp, not the correlation, set the onset. Always 0 with `finite_difference`, which takes $H$ from its own layer. |
| `trip_s_over_c`, `trip_beyond_branch` | The trip on this side, if given; `true` if it lies past the trailing edge and was ignored |

`boundary_layer.json` also has `intermittency_at_trailing_edge`, below 1 when the blend has not
finished, and `blend_cut_s_over_c` when the blend was ended at laminar separation.
`shape_held_from_s_over_c` appears when the laminar layer accelerated beyond the displacement
fit ($\lambda>0.1$), and says where its shape factor was first held.

With `one_way_transition`, `result.json` may carry these flags: `transition_at_laminar_separation`,
`transition_forced_at_trailing_edge`, `transition_incomplete_at_trailing_edge`,
`transition_blend_cut_at_laminar_separation` and `laminar_shape_held_above_fit`.

## diagnostics.json

| Field | Meaning |
|---|---|
| `circulation`, `contour_circulation` | Imposed jump, and the same value integrated around the body |
| `cl_from_circulation` | Lift from circulation. Compare it with `coefficients.lift`. |
| `wall_mass_flux`, `viscous_wake_mass_flux`, `farfield_mass_flux` | Mass entering through each boundary |
| `analytic_circulation`, `cp_rms` | Exact circulation and pressure error. Joukowski airfoil only. |
| `trailing_edge_angle_deg` | Angle between the last panels. Airfoil given by points only. |
| `refined_cells`, `interface_mass_imbalance`, `refined_region_solved` | Cells in the refined region, a bound on the largest mass error of a large cell around it, and the box solved: the region widened to lines of the large grid, in the solve frame. With `"frame": "trailing_edge_bisector"` that box holds the region turned with the section. With `grid.refined_region` only. |
| `farfield_updates`, `farfield_change` | Passes of the `free_air` boundary, and the last change in its potential |

## Other files

| File | Written when | Contents |
|---|---|---|
| `viscous_wake.json` | Trip and both sides reach the trailing edge | Wake inlet state, stations and drag |
| `laminar_layer.csv`, `laminar_layer.json` | A `one_way_fixed_trip` or `one_way_transition` layer stops | The laminar layer of `one_way_thwaites` on the same wall speeds, in its `boundary_layer.csv` and `boundary_layer.json` format: the edge speeds, and where a laminar layer separates, without solving the flow again |
| `field.csv`, `mesh.json` | `--field` | Potential, velocity and pressure in every cell, and the grid. With `grid.refined_region`, only the cells inside it. With `"frame": "trailing_edge_bisector"` the grid, the body and the velocities are in the turned frame, and `mesh.json` adds `frame_angle_deg` and `frame_pivot` to turn them back ([chapter 3](../theory/03-lift.md#sides-that-cross-the-chord-line)) |
| `reconstruction.csv`, `leading_stencils.csv`, `nose_stencil.csv` | `--check-reconstruction` | Wall speeds recovered from exact potentials, and the cells used |
| `prescribed_wall_flux.csv` | `wall_normal_speed` is given | Flux through each wall piece. With `"frame": "trailing_edge_bisector"` the cells are those of the turned solve |
| `wake_path.csv`, `wake_deposits.csv` | `wake.displacement` is given | Wake line and the sources placed on it. With `"frame": "trailing_edge_bisector"` in the turned frame, which `frame_angle_deg` and `frame_pivot` in `diagnostics.json` give |

## How much should I trust it?

A converged solve means the equations were solved, not that the answer is accurate. Two
cheap tests help:

1. **Move the grid.** Run again with `translation_fraction` set to `[0.37, -0.23]`. The
   change in a coefficient is the least uncertainty you should quote.
2. **Refine the grid.** Compare 160, 240 and 320 cells.

![Error against resolution](../figures/convergence.png)

The [verification report](../verification.md) lists the accuracy of every checked quantity.
