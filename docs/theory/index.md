# Theory manual

These chapters derive every equation the solver uses and show how each one is
discretized. They assume undergraduate aerodynamics and numerical methods.
Each chapter ends with the source files that implement it and the tests that check it.

```mermaid
flowchart LR
    A["Case file<br/>geometry, grid, flow"] --> B["Cut-cell equations<br/>chapters 1 and 2"]
    B --> C["Two linear solves and<br/>Kutta condition<br/>chapter 3"]
    C --> D["Wall speed and pressure<br/>chapters 4 and 5"]
    D --> E["Lift and pressure drag"]
    D -- edge speed --> F["Boundary layers<br/>chapter 6"]
    F --> G["Viscous wake<br/>chapter 7"]
    G --> H["Displacement flux<br/>and mixing<br/>chapter 8"]
    H -- "wall and wake normal speed" --> B
    G --> I["Profile drag"]
```

Chapters 11 and 12 stand apart: a finite wing as a vortex lattice, with its own program,
`aero-wing`, and the layers of chapter 6 on each of its strips. Chapter 13 puts several such
surfaces into one flow, with `aero-aircraft`. Chapter 14 puts the wing of `aero-wing` in round jets
of higher speed, such as the slipstream of a propeller.

| Chapter | Question it answers |
|---|---|
| [1. Governing equations](01-governing-equations.md) | What is solved, and when is it valid? |
| [2. Cut-cell discretization](02-cut-cells.md) | How does a Cartesian grid represent a curved body? |
| [3. Lift and the Kutta condition](03-lift.md) | How does a potential flow carry circulation? |
| [4. Wall speed and loads](04-wall-speed.md) | How are surface pressure and forces recovered? |
| [5. Leading-edge reconstruction](05-leading-edge.md) | Why did pressure drag depend on the nose, and what fixed it? |
| [6. Boundary layers](06-boundary-layers.md) | How are laminar, transitional and turbulent layers marched? |
| [7. Viscous wake and profile drag](07-viscous-wake.md) | What happens behind the trailing edge? |
| [8. Viscous coupling](08-coupling.md) | How do the layers and the outer flow agree? |
| [9. Verification](09-verification.md) | How do we know the code solves these equations? |
| [10. Comparison with measurements](10-validation.md) | How close is the model to a real airfoil? |
| [11. Finite wings](11-finite-wings.md) | How does a wing of finite span carry and shed its lift? |
| [12. Profile drag of a wing](12-wing-strips.md) | What do the boundary layers add to a wing's drag, and where is that answer doubtful? |
| [13. Several surfaces](13-several-surfaces.md) | What do wing, tail and fin do to each other? |
| [14. A wing in a slipstream](14-slipstream.md) | What does a faster jet, such as a propeller's slipstream, add to a wing's load? |

## Symbols

| Symbol | Meaning |
|---|---|
| $\phi,\ \mathbf u=\nabla\phi$ | Potential and velocity |
| $U_\infty,\ \rho,\ \alpha,\ c$ | Freestream speed, density, incidence, chord |
| $h$ | Grid spacing |
| $z=x+iy$ | Position as a complex number |
| $T,\ N=-iT$ | Unit tangent (counterclockwise) and unit normal (body to fluid), as complex numbers |
| $u_t,\ u_n$ | Wall speed along $T$ and along $N$ |
| $\Gamma$ | Circulation, positive for positive lift |
| $U_e,\ s$ | Edge speed and downstream surface distance |
| $\delta^{\ast},\ \theta,\ H=\delta^{\ast}/\theta$ | Displacement thickness, momentum thickness, shape factor |
| $m=\rho U_e\delta^{\ast}$ | Mass defect per unit span |
| $S(x)$ | Smoothstep $3x^2-2x^3$, with $x$ limited to $[0,1]$ |
