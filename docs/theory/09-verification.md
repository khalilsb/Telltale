# 9. Verification

Verification asks whether the code solves its equations correctly. Validation asks
whether those equations describe real flow. **This chapter covers verification.** The first
comparison with experiments, NACA 0012 against wind-tunnel data, is in
[chapter 10](10-validation.md).

```mermaid
flowchart TB
    A["Exact solutions<br/>manufactured field, cylinder, Joukowski,<br/>Kármán–Trefftz, Falkner–Skan"]
    P["Panel method<br/>NACA 0012"] --> V --> V["Verification report"]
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

## An independent panel method

General sections have no exact flow. For those, `python/aeroflow/panel.py` solves the same
problem a different way: there is no grid, only a vortex sheet on the wall. It shares no code with
the cut-cell solver.

The sheet strength $\gamma$ varies linearly along each panel. Its stream function is

$$
\psi(z)=U_\infty\,(y\cos\alpha-x\sin\alpha)+\frac{1}{2\pi}\oint\gamma(s)\,\ln|z-z(s)|\,ds ,
$$

with the integrals over each panel done exactly. Three conditions fix the $N+1$ node strengths
and the constant $\psi_0$:

$$
\psi(z_i)=\psi_0\ \text{at every node},\qquad \gamma_0+\gamma_N=0,\qquad
\mathbf u(z_b)\cdot\mathbf e_b=0 .
$$

The first makes the wall a streamline and leaves the flow inside at rest, so the speed just
outside the wall equals $\gamma$ and $C_p=1-(\gamma/U_\infty)^2$. The second is the Kutta
condition. The first and last nodes are both the trailing edge, so one more condition is needed.
The third provides it: no flow along the bisector $\mathbf e_b$ at a point $z_b$ just inside the
trailing edge. XFOIL uses the same three conditions.

Before it is trusted, the panel method must reproduce exact flows:

| Section, 5° | Panels | Circulation | $C_p$ RMS, 2 to 95% chord |
|---|---:|---:|---:|
| Kármán–Trefftz, 16°, symmetric | 512 | $7\times10^{-6}$ | $6\times10^{-5}$ |
| Kármán–Trefftz, 16°, cambered | 512 | $4\times10^{-5}$ | $6\times10^{-5}$ |
| Joukowski, cusped | 512 | $8\times10^{-6}$ | – |

Its pressure error falls at second order, and at 1024 panels it is about 60 times smaller than
the cut cells' on a 320 × 320 grid. That makes it a sound reference for
[NACA 0012](../guide/own-airfoil.md#naca-0012-against-the-panel-method).

## Known gaps

- No comparison with wind-tunnel data or with another solver on the same airfoil.
- Flow around a body is incompressible and uses a uniform grid.
- NACA 0012 is compared with a panel method, not with experiments or another research code.
- The suction peak at high incidence needs more than two cells per nose radius. At 8° on 320²
  it is 2 to 2.6% too weak.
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
