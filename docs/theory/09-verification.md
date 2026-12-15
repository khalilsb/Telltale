# 9. Verification

Verification asks whether the code solves its equations correctly. Validation asks
whether those equations describe real flow. **Telltale has been verified in the cases
below. It has not been validated against experiments.**

```mermaid
flowchart TB
    A["Exact solutions<br/>manufactured field, cylinder, Joukowski,<br/>Kármán–Trefftz, Falkner–Skan"] --> V["Verification report"]
    B["Independent reimplementation<br/>Python replays of C++ results"] --> V
    C["Conservation<br/>mass, circulation, momentum"] --> V
    D["Refinement and grid shift<br/>observed order, placement spread"] --> V
    E["Golden outputs<br/>shipped cases unchanged"] --> V
```

## What each kind of test catches

| Test | Finds |
|---|---|
| Exact solution | Wrong equation, sign or scale |
| Refinement | Lost order of accuracy |
| Grid shift | Results that depend on where the body sits on the grid |
| Independent replay | Coding errors that a plausible answer would hide |
| Conservation | Flux lost between cells, panels or stations |
| Golden output | Unintended change |

## Observed order

If the error behaves like $E\approx Ch^p$, two grids give

$$
p=\frac{\ln(E_1/E_2)}{\ln(h_1/h_2)} .
$$

The report fits $p$ over all grids.

![Error against resolution](../figures/convergence.png)

The square solver reaches order two. Surface quantities near a cut wall converge more
slowly, between first and second order, and not always smoothly. That is why each study
also shifts the grid by a fraction of a cell: the spread between positions shows how far
a single result can be trusted.

## Known gaps

- No comparison with wind-tunnel data or with another solver on the same airfoil.
- Flow around a body is incompressible and uses a uniform grid.
- Airfoils given by points are checked inviscidly, at 5° and a 16° trailing edge. Standard
  sections such as NACA 0012 have not been compared with another solver yet.
- Pressure in the last cell before a trailing edge with a finite angle is not resolved.
- Coupled runs use the Joukowski airfoil only.
- Coupled runs cover 1° only. Coupling through laminar separation at 5° did not converge.

## Running the checks

```powershell
aero verify    # both test suites, recording every number
aero report    # rewrite docs/verification.md
```

Each accuracy check records its value, reference and limit. See the latest
[verification report](../verification.md).
