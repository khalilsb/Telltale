# 6. Boundary layers

Each side of the airfoil has one layer, marched from the stagnation point to the
trailing edge. The outer flow supplies the edge speed $U_e(s)$. The march returns
thickness, skin friction and the displacement that feeds back to the outer flow.

```mermaid
flowchart LR
    S["Stagnation point<br/>uₜ changes sign"] --> L["Laminar<br/>Thwaites"]
    L --> T["Onset: N = N_crit, trip or λ = −0.09,<br/>whichever comes first<br/>optional transition length"]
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

With `one_way_fixed_trip` the trip position is an input. With `one_way_transition` the
code predicts the onset (next section), and a trip can only move it upstream. In both,
$\theta$ and $\delta^{\ast}$ are continuous across the onset.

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

## Predicted transition: the envelope $e^N$ method

Small disturbances in a laminar layer grow or decay as they travel downstream. Linear
stability theory gives their growth rate, and the $e^N$ method says transition begins
where the most amplified disturbance has grown by a factor $e^{N_{\text{crit}}}$ since it
first became unstable. The *envelope* method does not follow individual frequencies.
It uses a fit to the largest growth rate over all frequencies, as a function of the local
shape factor and momentum-thickness Reynolds number. This is the method in XFOIL.

### Growth rate

The rate is XFOIL 6.99's routine `DAMPL` (Drela, March 1991), copied exactly. With
$\hat H=1/(H_k-1)$ and $Re_\theta=U_e\theta/\nu$:

$$
\log_{10}Re_{\theta0}=2.492\,\hat H^{0.43}+0.7\left[\tanh(14\hat H-9.24)+1\right],
$$

$$
\frac{dN}{dRe_\theta}=0.028\,(H_k-1)-0.0345\,e^{-(3.87\hat H-2.52)^2},\qquad
A(\hat H)=-0.05+2.7\hat H-5.5\hat H^2+3\hat H^3,
$$

$$
\frac{dN}{ds}=\frac{A(\hat H)}{\theta}\,\frac{dN}{dRe_\theta}\,f(r),\qquad
r=\frac{\log_{10}Re_\theta-(\log_{10}Re_{\theta0}-0.08)}{0.16},\qquad
f=\begin{cases}0&r<0\\3r^2-2r^3&0\le r<1\\1&r\ge1 .\end{cases}
$$

$Re_{\theta0}$ is the critical Reynolds number: below it nothing grows. The cubic $f$
switches the growth on smoothly over $\pm0.08$ in $\log_{10}Re_\theta$. The rate is never
negative for $2.05\le H_k\le4.03$, so $N(s)=\int_0^s (dN/ds)\,ds'$ only rises. The
incompressible kinematic shape factor $H_k$ is just $H$.

### Which $H$ feeds the rate

The correlations are fits to Falkner–Skan profiles, so they expect a Falkner–Skan $H$.
Thwaites' method supplies $\lambda$ and a shape fit that is not exactly Falkner–Skan:
it gives $H=2.61$ on a flat plate where Blasius has $2.591$. The rate is very sensitive to
$H$. Near Blasius, $d\ln Re_{x,\text{tr}}/dH\approx-9$, so that 0.7% difference moves
flat-plate transition by about 20%.

The code therefore looks $H$ up in a table of exact Falkner–Skan profiles. There are three
choices (`transition.amplification_shape`):

| Choice | $H$ fed to the rate | Notes |
|---|---|---|
| `falkner_skan_wedge` (default) | Falkner–Skan $H$ of the wedge $U_e\propto s^m$ whose Thwaites $\lambda$, $0.45m/(1+5m)$, equals the local $\lambda$ | Exact $H$ in every wedge flow |
| `falkner_skan_lambda` | Falkner–Skan $H$ at the same value of $\lambda=\theta^2U_e'/\nu$ | Falkner–Skan's own $\lambda$ differs from Thwaites' |
| `thwaites_fit` | The march's own $H(\lambda)$ fit | Puts flat-plate transition about 20% early |

The table has 600 profiles from separation ($\beta=-0.19884$, $H=4.0292$) to
$\beta=1.957$. It is generated by `verification/attached/falkner_skan_table.py`, which
solves the Falkner–Skan equation with the wall shear $f''(0)$ as the parameter. That
parameter passes smoothly through the fold at separation and clusters rows where $H$
changes fastest. $H$ is interpolated linearly. A fresh solve at row midpoints differs by
at most $2\times10^{-5}$.

Outside the table $H$ is held at its end value, and the gain in $N$ made there is reported
as `amplification_clamped`. With the default choice the separation end is
$\lambda=-0.0743$, so between that and Thwaites' separation at $-0.09$ the shape is held
at $4.03$. An onset reached mostly inside that band is set by the clamp, not the
correlations.

### Integration

Edge speed is linear between stations, and Thwaites' integral is exact on each interval.
The code samples $\theta(s)$ and $\lambda(s)$ inside each interval from the state at its
start, with that interval's own gradient, and integrates $dN/ds$ with adaptive 15-point
Gauss–Kronrod quadrature to $10^{-12}$ per interval. Where $N$ passes $N_{\text{crit}}$,
60 bisections find the crossing. Because the integrand is the same piecewise-linear edge
the march sees, only the edge data limit the accuracy.

### Onset rule

On each side, transition starts at the first of three points:

$$
s_{\text{tr}}=\min\left(s_N,\ s_{\text{trip}},\ s_{\text{sep}}\right),\qquad
N(s_N)=N_{\text{crit}},\qquad \lambda(s_{\text{sep}})=-0.09 .
$$

A trip therefore moves transition upstream but never downstream, as in XFOIL (`TRCHEK2`
and its manual: "free transition can occur upstream of the trip").

| Cause | When | What happens |
|---|---|---|
| `amplification` | $N$ reaches $N_{\text{crit}}$ first | Trip inserted at $s_N$; same switch and blend as a fixed trip |
| `trip` | The trip comes first | As a fixed trip |
| `laminar_separation` | $\lambda$ reaches $-0.09$ first | `fail` (default): stop with "laminar separation before predicted transition". `transition`: abrupt switch at the separation point |
| `trailing_edge` | None of them on the surface | Abrupt switch at the last station, so the wake always starts turbulent |

Under `transition` the turbulent layer starts from the last attached Thwaites state:
at the separation point ($H=3.55$), or, when the march separates at a station because
the gradient jumps there, at that station with the incoming gradient ($H<3.55$). This is
a zero-length separation bubble, which biases the onset upstream. The code has no bubble
model. Somers (NASA TP-1861) notes the same of the Eppler code.

A transition length $L$ blends the closures as for a fixed trip. Two things differ from a
fixed trip. The blend may still be running at the trailing edge, and the intermittency
there is reported. And if the laminar part of the blend reaches $\lambda=-0.09$, the blend
ends there with $\gamma=1$, and `blend_cut` records where. A fixed trip fails instead.

### Choosing $N_{\text{crit}}$

$N_{\text{crit}}$ stands for the disturbance level of the free stream, and it has to come
from the user. The XFOIL manual suggests 9 for an average wind tunnel and 10 to 12 for a
clean one. Mack's relation $N_{\text{crit}}=-8.43-2.4\ln T_u$, with $T_u$ as a fraction,
gives 7.2 at $T_u=0.15\%$. It holds only for $T_u$ above about 0.1%. Mack's 1977 report
was not consulted directly; the relation is from van Ingen (AIAA 2008-3830, eq. 30).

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
| Envelope amplification and onset rule | `src/transition.cpp` |
| Falkner–Skan shape table | `src/falkner_skan_table.hpp`, from `verification/attached/falkner_skan_table.py` |
| Energy and shear-lag closures | `src/turbulent.hpp` |
| Falkner–Skan comparison | `verification/attached/similarity.py` |
| Independent ODE integration | `verification/attached/channel.py`, `transition.py`, `surface_transport.py` |

## Sources

- [Thwaites' method and separation criterion](https://www.cambridge.org/core/journals/flow/article/an-extension-of-thwaites-method-for-turbulent-boundary-layers/A372BFAC4896C1E126A6BC75664DBF69)
- [Head entrainment and Ludwieg–Tillmann friction, equations 51–53](https://elth.ucv.ro/fisiere/anale/2011/14.pdf)
- [Intermittency curve](https://link.springer.com/article/10.1007/s00348-015-1977-8)
- [MFOIL integral equations and closures](https://websites.umich.edu/kfid/codes/mfoil/mfoil.pdf)
- [XFOIL 6.99 source, `DAMPL` and `TRCHEK2` in `xblsys.f`, and its manual](https://web.mit.edu/drela/Public/web/xfoil/)
- Drela and Giles, AIAA Journal 25(10), 1987, [doi:10.2514/3.9789](https://doi.org/10.2514/3.9789). `DAMPL` is a 1991 refit of this paper's correlations. The paper itself was not consulted.
- [van Ingen, The e^N method for transition prediction, AIAA 2008-3830](https://repository.tudelft.nl/file/File_f38a71c7-70a8-426c-806f-ef4232f9301f)
- [Schubauer and Skramstad, J. Res. NBS 38:251, 1947](https://nvlpubs.nist.gov/nistpubs/jres/38/jresv38n2p251_A1b.pdf)
- [Somers, NASA TP-1861, 1981](https://ntrs.nasa.gov/api/citations/19810015487/downloads/19810015487.pdf)
