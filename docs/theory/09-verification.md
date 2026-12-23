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
trailing edge. XFOIL uses the same three conditions. With layers its third one leaves out the sources of the wake, and this one does
not ([chapter 12](12-wing-strips.md#one-section-with-its-layers)).

Before it is trusted, the panel method must reproduce exact flows:

| Section, 5° | Panels | Circulation | $C_p$ RMS, 2 to 95% chord |
|---|---:|---:|---:|
| Kármán–Trefftz, 16°, symmetric | 512 | $7\times10^{-6}$ | $6\times10^{-5}$ |
| Kármán–Trefftz, 16°, cambered | 512 | $4\times10^{-5}$ | $6\times10^{-5}$ |
| Joukowski, cusped | 512 | $8\times10^{-6}$ | – |

Its pressure error falls at second order, and at 1024 panels it is about 60 times smaller than
the cut cells' on a 320 × 320 grid. That makes it a sound reference for
[NACA 0012](../guide/own-airfoil.md#naca-0012-against-the-panel-method).

## Predicted transition on cut-cell wall speeds

The envelope method of [chapter 6](06-boundary-layers.md#predicted-transition) integrates a
growth rate that depends on $H$ and $Re_\theta$. Both come from the Thwaites march on the edge
speed the solver puts at each station. `verification/joukowski/transition_prediction.py` measures how
far the cut-cell wall-speed error moves $N$ and the onset, on sections whose flow is exact:

- the Joukowski airfoil of `free-transition.json`;
- the symmetric and the cambered Kármán–Trefftz sections, with a 16° trailing edge
  ([chapter 3](03-lift.md#check-against-exact-sections)).

All three are at 1° and $Re=4\times10^6$, with $N_{\text{crit}}=9$.

**How each run is compared.**

- **Reference:** $N(s)$ from the exact edge speed on 20,000 stations, through
  `aero-verify --envelope`.
- **Each run:** its own stations and edge speeds are replayed the same way. That gives $N$ at
  the exact onset $s_N$ even when the run's onset comes earlier. The replay reproduces the
  run's own onset to $10^{-12}$.
- **Arc length:** $s$ runs from each run's own stagnation point. The stagnation point moves by
  $1.3\times10^{-4}c$ or less.
- **Runs that stop:** on the cambered section at 320² and finer, every run stops in the turbulent
  march, with `Head entrainment shape outside attached model` on the upper side near the 16°
  trailing edge, where the exact edge speed falls to zero. That happens after both onsets, and
  `transition.json` is already written. A stopped run also writes the laminar layer of
  `one_way_thwaites` on the same wall speeds, as `laminar_layer.csv`, and the study takes the edge
  speeds from it. In a one-way run the edge speeds do not depend on the layer method, and the
  replay matches the stopped run's onsets to $10^{-12}$ and its $N$ at laminar separation to
  $10^{-9}$. In
  [transition-prediction.csv](../../verification/joukowski/transition-prediction.csv), the
  `edges` column marks these runs `laminar layer`.

**Sampling floor.** On the exact edge speed at the solver's own stations, at strides 1 and 2,
$|N-N_{\text{crit}}|$ at $s_N$ is below $10^{-3}$. The panel layout and the station stride are
not the limit.

**Margin.** On the reference, $N$ at laminar separation exceeds $N_{\text{crit}}$ by 5.6 to 11.9
on every side, so the race between amplification and separation is never close. No run
reversed it. No station before the onset had $\lambda>0.1$, or $\lambda$ outside the
Falkner–Skan table.

### Limits and results

The limits were committed with the script, before the first study run:

- On the reference, $N$ at laminar separation exceeds $N_{\text{crit}}$ by at least 1 on every
  side. A run or side with a margin below 0.3 is marginal and kept out of pass/fail. Since the
  reference margins turned out to be 5.6 or more, a marginal run would itself be a change, so the
  script now fails when it has to skip one.
- $|N-N_{\text{crit}}|$ at $s_N$ below 0.1 on the fine grid, at both placements, on each side.
  The fine grid is 320² for Joukowski and 480² for Kármán–Trefftz.
- On the fine grid, the spread in $N$ between the two placements no larger than the change from
  240² to the fine grid, or 0.01 when that change is smaller.

At the exact onset, $dN/d(s/c)$ is 59 to 80, so an error of 0.1 in $N$ moves the onset by about
0.15% of chord.

**Three limits are not met:**

| Section, side, fine grid | Measured | Limit |
|---|---:|---:|
| Joukowski, lower, 320² shifted, stride 1: $N-N_{\text{crit}}$ | −0.130 | 0.1 |
| Joukowski, lower, 320² shifted, stride 2: $N-N_{\text{crit}}$ | −0.132 | 0.1 |
| Kármán–Trefftz cambered, upper, 480²: spread between placements | 0.052 | 0.01 (grid change 0.007) |

The other 27 of the 30 limits are met: the six margins and 21 of the 24 limits on the runs. The
script keeps the three unmet ones with their values. It fails if another limit is not met, if
one of the three becomes met, or if one of their values moves by more than 0.01. The
[verification report](../verification.md) marks them "not met, known".

![N error along the surface](../figures/transition-prediction.png)

**Why they fail.** The error depends on where the body sits on the grid more than on the grid
size:

- On the Joukowski lower side at 320², the centred grid is off by −0.03 and the shifted grid by
  −0.13.
- On the cambered upper side at 480², the two placements differ by 0.05, while each changed by
  less than 0.01 from 240².

Comparing the spread with the grid change assumes the error falls steadily with refinement,
and here it does not.

### Resolution needed

After that run, `--extended` added a third placement on every grid, and grids up to 640², to
see how the error falls. These runs have no limits. The figure shows the largest error over the
placements at each grid.

![Largest N error over placements against resolution](../figures/transition-resolution.png)

| Section | Side | ~130 cells per chord | ~190 | ~255 |
|---|---|---:|---:|---:|
| Joukowski | upper | 0.031 | 0.014 | 0.018 |
| Joukowski | lower | 0.130 | 0.073 | 0.038 |
| Kármán–Trefftz, symmetric | upper | 0.058 | 0.024 | 0.015 |
| Kármán–Trefftz, symmetric | lower | 0.057 | 0.046 | 0.040 |
| Kármán–Trefftz, cambered | upper | 0.082 | 0.050 | 0.022 |
| Kármán–Trefftz, cambered | lower | 0.142 | 0.063 | 0.056 |

At about 130 cells per chord (320²), two sides exceed 0.1. At about 190 cells per chord or
more, every side is within 0.1 at all three placements tried. That is a measurement on three
placements, not a bound.

### How wall-speed error reaches the onset

The $N$-error figure under [Limits and results](#limits-and-results) shows the mechanism. $N$ is
exactly zero until $Re_\theta$ passes the
critical $Re_{\theta0}(H)$. Most of the error then appears as a step where amplification
starts, and $N$ carries it to the onset.

Take the Joukowski lower side at 240², centred:

1. Near $s/c=0.12$ to $0.14$, the interval gradient from the cut-cell speeds makes $\lambda$ up
   to 0.004 too large.
2. The default shape then gives $H$ about 0.02 too small.
3. Near $H=2.54$, $d\log_{10}Re_{\theta0}/dH\approx-4.6$, so $Re_{\theta0}$ rises by about 24%.
   That is 0.09 in $\log_{10}$, more than half the 0.16 width of the ramp that switches the
   rate on.
4. Amplification starts at $s/c=0.130$ instead of 0.120.
5. $N$ trails by about 0.17 from there. Later noise takes the error to 0.20 at the onset.

Noise later in the run moves $N$ by a few hundredths, because the rate there is no longer
switching on.

So the onset is most sensitive to the edge speed where $Re_\theta$ crosses $Re_{\theta0}$, well
upstream of the onset itself. For a comparison with experiments, $N_{\text{crit}}$ is uncertain
by about ±2 (7.2 to 11), which is far more than 0.1. The 0.1 limit asks whether the code
reproduces the model, not whether the model is right.

## Known gaps

- No comparison with wind-tunnel data or with another solver on the same airfoil.
- Flow around a body is incompressible and uses a uniform grid.
- NACA 0012 is compared with a panel method, not with experiments or another research code.
- The suction peak at high incidence needs more than two cells per nose radius. At 8° on 320²
  it is 2 to 2.6% too weak.
- Pressure in the last cell before a trailing edge with a finite angle is not resolved.
- Coupled runs use the Joukowski airfoil only.
- Coupled runs cover 1° only. Coupling through laminar separation at 5° did not converge.
- Predicted transition needs about 190 cells per chord to keep $N$ within 0.1 of the exact
  edge speed's. Three limits of its study are not met at the planned fine grids
  ([above](#limits-and-results)).
- On the cambered Kármán–Trefftz section at 320² and finer, free-transition runs stop in Head's
  turbulent march near the 16° trailing edge.

## Running the checks

```powershell
aero verify              # both test suites, recording every number
aero verify --jobs 16     # the same, up to 16 tests at once
aero report               # rewrite docs/verification.md
```

Each test's numbers depend only on its inputs, so running tests together changes none of
them: every flow solve is single-threaded, the threads of `aero-wing`'s strip layers each own
their result, and each process writes its checks to its own file. The one shared resource that
does matter is numpy's BLAS, whose sums depend on its thread count; `--jobs` gives each process
one thread. See [running the tests at once](../guide/developer.md#run-the-tests-at-once).

Each accuracy check records its value, reference and limit. See the latest
[verification report](../verification.md).
