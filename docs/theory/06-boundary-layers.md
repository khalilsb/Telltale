# 6. Boundary layers

Each side of the airfoil has one layer, marched from the stagnation point to the
trailing edge. The outer flow supplies the edge speed $U_e(s)$. The march returns
thickness, skin friction and the displacement that feeds back to the outer flow.

```mermaid
flowchart LR
    S["Stagnation point<br/>uₜ changes sign"] --> L["Laminar<br/>Thwaites"]
    L --> T["Trip at a given s/c<br/>optional transition length"]
    T --> H["Turbulent<br/>Head"]
    T --> E["Turbulent<br/>energy and shear lag"]
    H --> X["Trailing-edge state"]
    E --> X
    L -. "λ ≤ −0.09" .-> F["Stop: laminar separation"]
    H -. "outside closure range" .-> F2["Stop: layer failure"]
    E -. "outside closure range" .-> F2
```

## Momentum integral

Integrating the incompressible boundary-layer equations across the layer gives

$$
\frac{d\theta}{ds}=\frac{C_f}{2}-(2+H)\,\frac{\theta}{U_e}\frac{dU_e}{ds} .
$$

This holds for laminar and turbulent flow. It has three unknowns, $\theta$, $H$ and
$C_f$, so each model adds closure relations fitted to data.

![Closure relations](../figures/theory/closures.png)

## Laminar: Thwaites' method

Thwaites observed that the momentum integral is nearly linear in
$\lambda=(\theta^2/\nu)\,dU_e/ds$. It then integrates in closed form:

$$
\theta^2=\frac{0.45\,\nu}{U_e^6}\int_0^s U_e^5\,ds' .
$$

Edge speed is linear between stations, so each interval is integrated exactly. At the
stagnation point both integral and speed vanish, and the limit is
$\theta^2=0.075\,\nu/(dU_e/ds)$. Shape factor and friction follow from $\lambda$:

$$
H=\begin{cases}
2.61-3.75\lambda+5.24\lambda^2, & 0\le\lambda\le0.1\\[2pt]
2.088+\dfrac{0.0731}{\lambda+0.14}, & -0.1\le\lambda<0
\end{cases}
\qquad
\frac{C_f}{2}=\frac{0.225+(H-1)\lambda}{Re_\theta} .
$$

The march stops at $\lambda=-0.09$, taken as laminar separation.

Compared with exact Falkner–Skan profiles, Thwaites' momentum thickness is 1% high on a
flat plate and 6% low at a stagnation point. That is model error, and refining the
stations does not reduce it.

![Thwaites against Falkner–Skan profiles](../figures/falkner-skan.png)

## Trip and transition

The trip position is an input. The code does **not** predict transition. $\theta$ and
$\delta^{\ast}$ are continuous across the trip.

A sudden switch of closure puts a spike in the displacement gradient, which stalls the
coupled iteration. A transition length $L$ spreads it out. The turbulent fraction, or
intermittency, is

$$
\gamma(s)=1-\exp\left[-0.412\left(\frac{s-s_{\text{trip}}}{L}\right)^2\right],
$$

so $L$ is the distance from 25% to 75% turbulent. Within it, $H$ and $C_f$ are blended as
$(1-\gamma)\,(\cdot)_{\text{lam}}+\gamma\,(\cdot)_{\text{turb}}$ in a single momentum
equation. This blend is a modeling choice and has not been compared with measurements.

![Effect of transition length](../figures/transition-response.png)

## Turbulent: Head's method

Turbulent layers grow by entraining outer fluid. Let $Q=U_e\theta H_1$ be the volume
flow inside the layer. Then

$$
\frac{dQ}{ds}=0.0306\,U_e\,(H_1-3)^{-0.6169},
\qquad
C_f=0.246\times10^{-0.678H}\,Re_\theta^{-0.268} ,
$$

$$
H_1=3.3+\begin{cases}0.8234\,(H-1.1)^{-1.287}, & H\le1.6\\ 1.5501\,(H-0.6778)^{-3.064}, & H>1.6\end{cases}
$$

As $H_1\to3.3$ the layer approaches separation, and the march stops.

## Turbulent: energy and shear lag

Head's method assumes turbulence adjusts at once to the local shape. The second model
carries its own history. It follows MFOIL, specialized to incompressible flow, and
marches $\theta$ together with

$$
\frac{1}{H^{\ast}}\frac{dH^{\ast}}{ds}=(H-1)\frac{1}{U_e}\frac{dU_e}{ds}+\frac{1}{\theta}\left(D-\frac{C_f}{2}\right),
$$

$$
\frac{1}{c_\tau}\frac{dc_\tau}{ds}
=\frac{5.6\left(\sqrt{c_{\tau,eq}}-\sqrt{c_\tau}\right)}{0.75\,\delta\,(1+U_s)}
+2\left(u_q-\frac{1}{U_e}\frac{dU_e}{ds}\right).
$$

$H^{\ast}$ is kinetic-energy thickness over $\theta$, $c_\tau$ the peak shear stress, and
$D=2c_D/H^{\ast}$ the dissipation. The first lag term pulls $c_\tau$ toward its local
equilibrium value over a few layer thicknesses $\delta$. The remaining relations are

$$
U_s=\frac{H^{\ast}}{2}\left(1-\frac{H-1}{0.75H}\right),\qquad
c_{\tau,eq}=\frac{H^{\ast}\,(H-1)\,r_c^2}{2\,(6.7)^2\,(0.75)\,H\,(1-U_s)} ,
$$

$$
r_c=\frac{H-1}{H}-\frac{18}{Re_\theta H},\qquad
u_q=\frac{1}{0.75\,H\theta}\left(\frac{C_f}{2}-\frac{r_c^2}{(6.7)^2}\right),
$$

$$
\delta=\theta\,\min\left(12,\ 3.15+\frac{1.72}{H-1}+H\right) .
$$

At the trip, $\sqrt{c_\tau}=1.8\,e^{-3.3/(H-1)}\sqrt{c_{\tau,eq}}$. The full friction,
dissipation and $H^{\ast}(H)$ fits are in `src/turbulent.hpp`.

![Skin friction from both turbulent models](../figures/surface-match.png)

## Integration

Both models use fourth-order Runge–Kutta with steps no longer than $\theta$. The energy
model also limits steps to $\theta/4$ and to a 0.2% change in edge speed. A coarse set of
stations therefore does not reduce accuracy within an interval.

## Code and checks

| Part | Location |
|---|---|
| Thwaites and stagnation search | `src/laminar.cpp` |
| Trip, transition, both turbulent marches | `src/fixed_trip.cpp` |
| Energy and shear-lag closures | `src/turbulent.hpp` |
| Falkner–Skan comparison | `verification/attached/similarity.py` |
| Independent ODE integration | `verification/attached/channel.py`, `transition.py`, `surface_transport.py` |

## Sources

- [Thwaites' method and separation criterion](https://www.cambridge.org/core/journals/flow/article/an-extension-of-thwaites-method-for-turbulent-boundary-layers/A372BFAC4896C1E126A6BC75664DBF69)
- [Head entrainment and Ludwieg–Tillmann friction, equations 51–53](https://elth.ucv.ro/fisiere/anale/2011/14.pdf)
- [Intermittency curve](https://link.springer.com/article/10.1007/s00348-015-1977-8)
- [MFOIL integral equations and closures](https://websites.umich.edu/kfid/codes/mfoil/mfoil.pdf)
