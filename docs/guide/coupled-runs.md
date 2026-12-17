# Coupled runs

A coupled run repeats the outer flow and the boundary layers until they agree. A Python
driver does the repeating. The method is in [chapter 8](../theory/08-coupling.md).

```mermaid
stateDiagram-v2
    [*] --> Solve
    Solve --> Compare: edge speeds, layers, wake
    Compare --> Mix: residual above limit
    Mix --> Solve: new normal speeds
    Compare --> Converged: all limits met three times
    Compare --> StepLimit: --steps reached
    Solve --> Failed: solver or layer failure
    Converged --> [*]
    StepLimit --> [*]
    Failed --> [*]
```

## Recommended command

```powershell
python verification/joukowski/attached_feedback.py `
    build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/my-coupled-run `
    --grid 320 --widths 0 --transition-length 0.01 `
    --surface-transport --wake-transport --wake-intervals 32 `
    --wall-fit focal_nose --anderson-depth 16 --steps 70 --require-convergence
```

It runs the airfoil of `verification/joukowski/fixed-trip.json` (1°, Reynolds number
4 million) at two grid placements side by side. Expect 14 updates on the centered grid and
16 on the shifted one. The output folder must be new.

## An airfoil with a sharp trailing edge

The command above is for the Joukowski airfoil, whose trailing edge is a cusp. For a case written by
`aero airfoil`, four settings matter. The full command is in
[Your own airfoil](own-airfoil.md#couple-the-layer-and-the-outer-flow).

| Setting | Why |
|---|---|
| `aero airfoil … --tail-panel 0.004` | The default panels become very short at the tail, and the iteration then diverges or crawls |
| `--wall-fit focal_edges` | Gives the right wall speed at the edge. With `focal_nose` the coupled lift moves by more than 1% with the grid position |
| `--start-fit focal_nose` | The first 4 solves use a smoother speed. On the correct one the uncoupled layer may separate at the edge |
| `--wake-intervals` | At least 1.5 cells each: up to 20 at 160² and 40 at 320² for a wake of half a chord in the default box |

The lift of such a run depends on the tail panel. On NACA 0012 at 320² it loses another 0.4% of the inviscid lift between 0.004 and
0.001 ([chapter 8](../theory/08-coupling.md#what-the-lift-loss-depends-on)). Tails of 0.002 and shorter need
a finished run to start from:

```text
attached_feedback.py … build/my-finer-run … --wall-fit focal_edges --start-from build/my-coupled-run
```

NACA 0012 at 6 million converges from 0° to 4° in 13 to 19 updates with a trip at $x/c=0.05$. At 320² that takes
2 to 5 minutes per run.

A section whose sides cross its chord line, such as NLF(1)-0416, is written by `aero airfoil` in the
trailing-edge frame and couples with the same settings. Its wake leaves the edge along the bisector
of the two walls. At 6 million it converges in 15 to 18 updates
([chapter 3](../theory/03-lift.md#nlf1-0416-coupled)).

## Options

| Option | Meaning | Default |
|---|---|---|
| `--case FILE` | Case file to couple | the Joukowski airfoil |
| `--grid N` | Cells in each direction, in place of the case file's | 320 |
| `--alpha A` | Incidence in degrees | the case file's |
| `--trip S`, `--trip-x X` | Trip by distance from stagnation, or by $x/c$ on both sides | the case file's, or `--trip 0.1` |
| `--wall-fit` | Wall speed recovery, see [chapter 4](../theory/04-wall-speed.md#available-fits) | the case file's |
| `--start-fit`, `--start-steps N` | Another wall speed recovery for the first N solves | off, 4 |
| `--start-from DIR` | Start from the wall and wake speeds of a converged run. Its panels, grid and incidence may differ, but its wake must have the same length | off |
| `--widths` | Filter widths in cells. Use `0` for no filter. | `0 1 0.5` |
| `--transition-length L` | Transition length in chords. An abrupt trip converges poorly. | 0 |
| `--surface-transport` | Energy and shear-lag model on the surface | off |
| `--wake-intervals N` | Feed the wake back to the outer flow with N intervals | 0, off |
| `--wake-transport` | Energy and shear-lag model in the wake | prescribed decay |
| `--wake-length L` | Wake length in chords | 0.5 |
| `--align-wake` | Let the wake follow the flow | off |
| `--anderson-depth N` | Number of earlier updates used for mixing | 0 |
| `--steps N` | Largest number of updates | 15 |
| `--coupling-tolerance` | Residual limit over freestream speed, at most 1e-4 | 1e-4 |
| `--require-convergence` | Exit with an error unless every run converges | off |
| `--plot FILE` | Draw the residual history | none |

## Read the result

The run folder holds one folder per placement, such as `centered-320-w0`. In it:

| File | Contents |
|---|---|
| `history.json` | Settings, final `status` and one record per update |
| `step-NN.json` | The case that was solved at update NN |
| `step-NN/` | Its full output, as in [Results](results.md) |

| `status` | Meaning |
|---|---|
| `criteria_met` | Converged |
| `filtered_only` | Agrees only after filtering. Do not use as a converged result. |
| `iteration_limit` | Reached `--steps` first. Raise it, or see [troubleshooting](troubleshooting.md#coupled-runs). |
| `layer_failure` | A boundary layer stopped before the trailing edge. `failure` gives the reason. |

Quote drag from the last wake station, `drag_extrapolated` in the final `viscous_wake.json`.

## What a good run looks like

![Surface drag against wake drag, and convergence](../figures/drag-budget.png)

The residual falls steadily, and pressure plus friction on the surface agrees with the wake
drag to a few percent. A large gap points to the pressure recovery at the nose.

## Known limits

- The laminar layer must reach the trip. On NACA 0012 at 6 million it separates ahead of a trip at 5% chord
  from about 6°.
- The trip position is an input. Predicted transition (`one_way_transition`) is one way only:
  the coupled driver does not move the onset yet.
- The Reynolds number has a lower limit. At 1 million and 4°, NACA 0012 with a trip at 5% chord stops after a few
  updates, when the layer separates at the trailing edge.
- Compared with one experiment so far: NACA 0012 lift and drag up to 4°
  ([chapter 10](../theory/10-validation.md#naca-0012-with-displacement-feedback)).
