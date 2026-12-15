# 3. Lift and the Kutta condition

A single-valued potential has no circulation and therefore no lift. Lift enters as a
jump in $\phi$ across a cut behind the airfoil, and the Kutta condition sets its size.

![Conformal map, potential jump and Kutta condition](../figures/theory/circulation.png)

## The test airfoil and its exact flow

The symmetric Joukowski airfoil is the image of a circle. With scale $b$ and offset $d$,

$$
z=b\left(\zeta+\frac1\zeta\right),\qquad \zeta=w-d,\qquad |w|=R=1+d .
$$

The circle passes through the critical point $\zeta=1$, which becomes the cusped
trailing edge at $x=2b$. With $d=0.1$ the section is about 12% thick. The exact
potential is

$$
\phi=\mathrm{Re}\left[U_\infty b\left(we^{-i\alpha}+\frac{R^2e^{i\alpha}}{w}\right)\right]
+\Gamma\left(\frac12-\frac{\arg w}{2\pi}\right),\qquad 0\le\arg w<2\pi .
$$

Finite speed at the trailing edge requires

$$
\Gamma=4\pi U_\infty b\,(1+d)\sin\alpha,\qquad C_L=\frac{2\Gamma}{U_\infty c} .
$$

This solution provides the far-field data and the reference for every airfoil test.

## Jump across the cut

Upper minus lower potential equals $\Gamma$ along the whole cut. Velocity is
continuous there, so the cut carries no force. A cell link that crosses the cut sees

$$
F=g\left(\phi_{\text{upper}}-\phi_{\text{lower}}-\Gamma\right).
$$

The correction $g\Gamma$ goes to the right-hand side of both cells with opposite signs,
so mass is still conserved. The cut may point in any downstream direction. Between two
cut directions the potential changes by exactly $\Gamma$, and the solver applies that
shift as an integer number of jumps. Turning the cut by ±20° changes the reported loads
by less than $10^{-6}$.

## Two solves instead of an iteration

The equation is linear, so the solution splits into

$$
\phi=\phi_0+\Gamma\,\phi_1 .
$$

$\phi_0$ has no jump. $\phi_1$ is the response to a unit jump with zero freestream. Both
use the same matrix. One scalar equation then gives $\Gamma$.

```mermaid
flowchart LR
    M["Cut-cell matrix"] --> A["Solve φ₀<br/>freestream, wall and wake flux"]
    M --> B["Solve φ₁<br/>unit jump"]
    A --> K["Kutta condition<br/>Γ = −A₀ / A₁"]
    B --> K
    K --> P["φ = φ₀ + Γφ₁"]
    P --> Q["Check: circulation around<br/>a closed grid contour"]
```

## Kutta condition at a cusp

Let $s$ be the distance behind the cusp. If $\Gamma$ is wrong, the vertical velocity
there behaves like

$$
v(s)=\frac{A}{\sqrt s}+B\sqrt s+\dots
\quad\Longrightarrow\quad
\sqrt s\,v=A+Bs+\dots
$$

The Kutta condition is $A=0$. Two samples at $s_1$ and $s_2$ eliminate $B$:

$$
A=\frac{s_2\sqrt{s_1}\,v(s_1)-s_1\sqrt{s_2}\,v(s_2)}{s_2-s_1} .
$$

$A$ is linear in $\phi$, so evaluating it on both solutions gives $\Gamma=-A_0/A_1$. The
right-hand plot above shows $\sqrt s\,v$ for three circulations. Only the correct one
passes through zero.

When the wake carries a displacement source, $v$ jumps across the cut. The condition
then applies to the mean of the two sides ([chapter 7](07-viscous-wake.md)).

## Results

At 5° and 320 × 320 cells, $\Gamma$ is 1.2041 against an exact 1.2048. The solver also
integrates velocity around a closed contour and compares the result with the imposed
jump. The two must agree to $10^{-10}$ of the reference circulation $U_\infty c$.

![Airfoil pressure against the exact solution](../figures/joukowski-pressure.png)

![Lift, circulation and drag under refinement](../figures/joukowski-loads.png)

## Code and checks

| Part | Location |
|---|---|
| Exact flow | `src/joukowski.cpp` (`potential_basis`), `verification/joukowski/focal_nose.py` (`Airfoil`) |
| Jump bookkeeping and Kutta condition | `src/joukowski.cpp` (`branch_offset`, `solve_joukowski`) |
| Refinement, cut rotation, symmetry, domain size | `verification/joukowski/sweep.py` |
