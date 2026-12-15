# 7. Viscous wake and profile drag

The two surface layers merge at the trailing edge and continue as a wake. The wake
displaces the outer flow, and its momentum deficit gives the profile drag.

This viscous wake is separate from the lifting cut of [chapter 3](03-lift.md). The cut
carries a potential jump. The viscous wake carries mass and momentum defects.

```mermaid
flowchart LR
    U["Upper layer exit<br/>Uₑ, θ, δ*"] --> J["Join<br/>mass and momentum"]
    L["Lower layer exit<br/>Uₑ, θ, δ*"] --> J
    J --> M["March θ, H*, cτ<br/>along the wake"]
    E["Edge speed on the<br/>wake line"] --> M
    M --> D["Profile drag<br/>Squire–Young"]
    M --> S["Displacement source<br/>to the outer flow"]
    S --> O["Outer flow"]
    O --> E
```

## Joining the two layers

Mass defect, momentum defect and displacement thickness add across the cusp:

$$
m_w=\rho\sum_i U_i\delta^{\ast}_i,\qquad
P_w=\rho\sum_i U_i^2\theta_i,\qquad
\delta^{\ast}_w=\sum_i\delta^{\ast}_i .
$$

A common edge speed and momentum thickness follow,

$$
U_w=\frac{m_w}{\rho\,\delta^{\ast}_w},\qquad \theta_w=\frac{P_w}{\rho\,U_w^2} .
$$

With the energy model on both surfaces, the shear stress is joined as a
thickness-weighted mean of its square root:

$$
\sqrt{c_{\tau,w}}=\frac{\theta_u\sqrt{c_{\tau,u}}+\theta_l\sqrt{c_{\tau,l}}}{\theta_u+\theta_l} .
$$

## Marching the wake

With no wall, $C_f=0$, and the equations of chapter 6 become

$$
\frac{d\ln\theta}{ds}=-(2+H)\,g,\qquad
\frac{d\ln H^{\ast}}{ds}=(H-1)\,g+\frac{D}{\theta},\qquad
g=\frac{d\ln U_e}{ds} .
$$

The equation for $c_\tau$ keeps its form with wake values of the constants. A simpler
option prescribes the shape factor instead, with decay length $L_d$:

$$
H=1+\frac{H_0-1}{\sqrt{1+s/L_d}} .
$$

It is kept as a control. Its result depends on the assumed $L_d$.

![Wake shape factor and drag for both models](../figures/wake-transport.png)

## Profile drag

Far downstream the wake returns to $U_\infty$ with $H\to1$, and its momentum thickness
gives the drag. The Squire–Young formula extrapolates to that state from any station:

$$
C_D=\frac{2\theta}{A_{\text{ref}}}\left(\frac{U_e}{U_\infty}\right)^{(H+5)/2} .
$$

$A_{\text{ref}}$ is the reference area per unit span. **This is the total profile drag.**
It already includes pressure drag and skin friction, so adding either would count them twice.

| Output | Station |
|---|---|
| `drag_wake_momentum` in `result.json` | Trailing edge |
| `drag_extrapolated` in `viscous_wake.json` | Each wake station |

The two differ by under 1%. Coupled results should quote the last wake station.

![Wake drag under grid refinement](../figures/viscous-wake.png)

## Displacement in the outer flow

The wake's growing or shrinking mass defect acts as a line source. Over an interval of
length $\Delta s$ its strength, the sum of outward speeds on both sides, is

$$
v_i=\frac{m_{i+1}-m_i}{\rho\,\Delta s} .
$$

![Displacement on the body and in the wake](../figures/theory/displacement.png)

The wake runs along a grid line, so each source is shared between the cells above and
below. With center distances $h_+$ and $h_-$, the upper cell receives the fraction
$h_-/(h_++h_-)$. This keeps the total and its first moment exact.

A source makes the normal velocity jump by $J$ across the line. Three quantities sampled
there need a correction for that jump:

| Quantity | Correction |
|---|---|
| Normal velocity in the Kutta condition | Add $\left(\dfrac{h_-}{h_++h_-}-\dfrac12\right)J$ to recover the mean of both sides |
| Edge speed on the wake | Remove $\dfrac{h_+h_-}{h_++h_-}J$ from the interpolated potential before differencing |
| Cell velocities | Use each side's own normal velocity |

Without them, moving a 240² grid by a fraction of a cell changed lift by 0.0084. With
them the change is 0.0007.

## Following the streamline

The wake can also follow the local flow direction. Its height satisfies

$$
\frac{dy}{ds}=\frac{v}{\sqrt{u^2+v^2}} ,
$$

and the driver applies 65% of each correction until the path settles. Sources are then
split at every column face and row center along the path. At 1° the wake rises by only
0.35% of chord and drag changes by less than $5\times10^{-8}$.

![Wake path and its effect on loads](../figures/wake-alignment.png)

## Code and checks

| Part | Location |
|---|---|
| Joining, prescribed decay, drag | `src/viscous_wake.cpp` |
| Transported wake | `src/wake_transport.cpp` |
| Sources and sampling on the grid | `src/joukowski.cpp` (`apply_wake_flux`, `sample_wake`, `WakeLine`) |
| Independent ODE integration | `verification/joukowski/wake_transport.py` |
| Source response, cut rotation, momentum audit | `verification/joukowski/downstream_wake.py` |
