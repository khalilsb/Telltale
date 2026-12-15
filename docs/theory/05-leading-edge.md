# 5. Leading-edge reconstruction

With the quadratic fit, the inviscid airfoil at 1° showed a pressure drag of about
0.005. The exact value is zero, and the whole viscous drag is only 0.008. This chapter
explains the cause and the fix, `focal_nose`.

## The field was right and the fit was wrong

The exact potential can replace the computed one at every cell center before fitting.
The drag error barely changes, from 0.0050 to 0.0049. So the error comes from recovering
the wall speed, not from solving the flow.

## Why polynomials fail at the nose

Let $F(z)$ be the complex potential, with $\phi=\mathrm{Re}\,F$. A polynomial fit is in
effect a truncated Taylor series of $F$ about the panel. That series converges only
inside a circle reaching to the nearest singularity of $F$, including singularities of
its continuation into the body.

For the Joukowski airfoil the map gives

$$
z+2b=\frac{b\,(\zeta+1)^2}{\zeta}
\quad\Longrightarrow\quad
\zeta+1=\sqrt{\zeta}\,\sqrt{\frac{z+2b}{b}} .
$$

$F$ is smooth in $\zeta$, so in $z$ it has a square-root branch point at $z=-2b$. The
leading edge is at $-2.0333b$. The singularity therefore lies only $0.033b$ inside the
nose, about one cell on the 320 × 320 grid.

![The nose in physical and square-root coordinates](../figures/focal-theory.png)

The shaded disk at top left is where a Taylor series about that panel converges. Most
samples lie outside it. Raising the polynomial order does not help, as the lower left
plot shows: the error stalls near 5%. Refining the grid does help, but only once $h$ is
well below the nose radius.

## A coordinate that removes the singularity

This is not special to Joukowski airfoils. Any smooth nose looks locally like a parabola,

$$
x=\frac{y^2}{2R},
$$

with $R$ the nose radius and $x$ measured inward. Its focus $z_f$ lies at distance
$R/2$ inside the nose. Let $e$ be the unit direction into the body and define

$$
\omega(z)=\sqrt{-\frac{z-z_f}{e\,h}} .
$$

On the line $\mathrm{Re}\,\omega=\sqrt{R/2h}$, with $\eta=\mathrm{Im}\,\omega$, inverting
the definition gives

$$
\frac{z-z_f}{e\,h}=\eta^2-\frac{R}{2h}-i\,\eta\sqrt{\frac{2R}{h}} ,
$$

which is exactly that parabola. The curved wall becomes a straight line and the branch
point at the focus disappears. The potential is then smooth in $\omega$, and a low-order
polynomial represents it well.

## The fit

For the panel at $z_p$ with tangent $T$, shift and scale the coordinate:

$$
s(z)=\frac{\omega(z)-\omega(z_p)}{h\,\omega'(z_p)\,T} .
$$

Moving a distance $h$ along the panel changes $s$ by one at the panel, so the real part
of $s$ runs along the wall. Expand

$$
\phi(z)\approx a_0+\sum_{k=1}^{3}\left[a_k\,\mathrm{Re}\,s^k+b_k\,\mathrm{Im}\,s^k\right],
\qquad
u_t=\frac{a_1}{h} .
$$

The seven coefficients minimize two sums, one over cells and one over wall panels:

$$
\sum_i W_i\left[\phi(z_i)-\phi_i\right]^2
+\sum_q V_q\left[h\,\frac{\partial\phi}{\partial n}(z_q)-h\,u_{n,q}\right]^2 ,
$$

$$
W_i=\frac{S(3.5-r_i)}{1+r_i^2},\qquad
V_q=10\,\frac{\ell_q}{h}\,S(3.5-r_q) .
$$

The second sum applies the wall condition at every panel in reach, not only at the one
being evaluated. Its normal derivatives follow from

$$
\frac{\partial}{\partial n}\left(\mathrm{Re}\,s^k+i\,\mathrm{Im}\,s^k\right)
=k\,s^{k-1}\,s'(z_q)\,N_q .
$$

Weighting by panel length $\ell_q$ keeps the result independent of how finely the wall is
paneled. Keeping $u_{n,q}$ on the right-hand side lets boundary-layer displacement enter
correctly. Setting it to zero when it should not be gives about a 20% error in a test
with a known source.

## Finding the focus

The solver passes a circle through the nose vertex and its two neighbors. If $a$ and $b$
are the neighbors relative to the nose vertex, the circle's center is at

$$
C=\frac{|a|^2\,b-|b|^2\,a}{\bar a\,b-a\,\bar b},\qquad
z_f=z_{\text{nose}}+\frac C2,\qquad e=\frac{C}{|C|} .
$$

For this airfoil the estimate is $0.026h$ from the true branch point. The lower right
plot shows what that costs: the largest speed error is 0.4% of $U_\infty$ instead of
0.01% with the exact point.

```mermaid
flowchart LR
    A["Three nose vertices"] --> B["Focus and axis"]
    B --> C["Panel in the first 10% chord"]
    C --> D["Cells within 3.5h<br/>potential"]
    C --> E["Panels within 3.5h<br/>normal speed"]
    D --> F["Seven-term least squares in s"]
    E --> F
    F --> G["Blend with the quadratic fit<br/>between 5% and 10% chord"]
```

## Results

![Wall speed, error, placement and refinement for three fits](../figures/focal-nose.png)

Inviscid pressure drag at 1° (exact value zero) and RMS surface pressure error:

| Grid | Placement | Quadratic | Constrained cubic | Square root | $C_p$ error, square root |
|---|---|---:|---:|---:|---:|
| 240² | centered | 0.00678 | −0.00143 | 0.00017 | 0.0021 |
| 240² | shifted | 0.00740 | −0.00150 | 0.00037 | 0.0024 |
| 320² | centered | 0.00502 | −0.00073 | 0.00010 | 0.0015 |
| 320² | shifted | 0.00510 | −0.00060 | 0.00015 | 0.0015 |
| 400² | centered | 0.00347 | −0.00042 | 0.00005 | 0.0011 |
| 400² | shifted | 0.00376 | −0.00029 | 0.00015 | 0.0013 |

The parameters were chosen on the two 320² cases. The other grids and four further
placements were held back as a check. Across all six 320² placements the drag lies
between 0.00005 and 0.00020.

The fit also holds at other incidences and on coarser grids. Pressure error is the
better measure here, because the older fits sometimes show a small drag when errors of
opposite sign cancel.

| Incidence | Grid | Quadratic $C_p$ error | Constrained cubic | Square root |
|---:|---|---:|---:|---:|
| 1° | 80² | 0.067 | 0.064 | 0.015 |
| 1° | 160² | 0.041 | 0.020 | 0.0038 |
| 5° | 160² | 0.056 | 0.018 | 0.0057 |
| 5° | 320² | 0.024 | 0.0066 | 0.0023 |
| 8° | 320² | 0.032 | 0.014 | 0.0038 |

These are centered grids. The shifted ones are in
`verification/joukowski/focal-incidence.csv`.

## Limits

- **The field error now dominates.** With exact potentials the drag at 320² is about
  0.00001. With computed potentials it is 0.00005 to 0.00020. On the shifted grid it
  did not improve from 320² to 400². The next gain has to come from the cut-cell
  equations near the wall.
- **Grid placement still matters.** The spread across placements, 0.00015, is slightly
  larger than with the constrained cubic (0.00012). The fit removed the bias, not the scatter.
- **The nose must be smooth and finely paneled.** The focus estimate uses three
  neighboring vertices. Imported sections take those from a spline, and the result is then
  insensitive to the paneling: on NACA 0012 and 4412 at 4° and 320², going from 256 to 2048
  panels changes peak pressure by less than 0.001, and moving the grid changes it by up to
  0.004. A sharp nose has no focus.

## Code and checks

| Part | Location |
|---|---|
| Fit | `src/airfoil.cpp` (`nose_focus`, `focal_velocity`) |
| Independent replay, source test, ten-case study | `verification/joukowski/focal_nose.py` |
| Saved results | `focal-nose.csv`, `focal-incidence.csv` in `verification/joukowski` |

The replay rebuilds the fit in Python from the exported field, using a different linear
algebra method. Its wall speeds match the C++ to better than $10^{-9}$.
