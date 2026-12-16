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
18 on the shifted one. The output folder must be new.

## Options

| Option | Meaning | Default |
|---|---|---|
| `--grid N` | Cells in each direction | 320 |
| `--wall-fit` | Wall speed recovery, see [chapter 4](../theory/04-wall-speed.md#available-fits) | `tapered_shared_nose` |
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

- Incidence is 1° in all published runs. The 5° case, which has laminar separation, did not converge.
- The trip position is an input. Predicted transition (`one_way_transition`) is one way only:
  the coupled driver does not move the onset yet.
- Results have not been compared with experiments.
