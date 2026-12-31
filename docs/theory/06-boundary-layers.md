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

### Stations

The outer flow gives the wall speed in the middle of each panel. The stations of the march are those
midpoints, every `station_stride`th, plus the stagnation point, where $U_e=0$, and the trailing edge.
No panel midpoint lies there, so the speed at the edge, $U_e(s_{te})$, continues the last two stations in a straight line:

$$
U_{e}(s_{te})=U_N+\left(U_N-U_{N-1}\right)\frac{s_{te}-s_N}{s_N-s_{N-1}} .
$$

If that is not positive, which takes a very steep fall over very long panels, $U_N$ is kept. Until
[issue #49](https://github.com/khalilsb/Telltale/issues/49) the speed was held at $U_N$ always. On a cusp
with the default panels this hardly mattered, because the speed there changes slowly: the stored
Joukowski results moved by at most $2\times10^{-5}$ of themselves. With panels of 0.004 at the cusp the
coupled lift fell by 0.3%. At a sharp trailing edge, where the speed falls steeply, the held
speed left the last panel without its share of displacement growth, and the blowing through the panels
at the edge then zigzagged ([chapter 8](08-coupling.md#what-the-lift-loss-depends-on)).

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

The fit for $H$ ends at $\lambda=0.1$. Stronger acceleration can occur near a trailing edge, or
with rough edge speeds. What happens there depends on the method:

| Method | Beyond $\lambda=0.1$ |
|---|---|
| `one_way_thwaites` | $\delta^{\ast}$ is left empty |
| `one_way_fixed_trip` | Stops with "Thwaites displacement fit out of range" |
| `one_way_transition` and the strips of a wing | $H$ is held at its last value, 2.287, and the place is reported. This includes the laminar part of a transition blend |

Sink flow, $U_e=U_0/(1-s)$, shows what holding costs. Its $\lambda$ tends to $0.45/4=0.1125$, and
the exact layer is known: $\delta^{\ast}=3\sqrt2\,(1-\sqrt{2/3})\sqrt{\nu/U_e'}$ and $H=2.070$. The
held $H$ is 10.5% high, and Thwaites' $\theta$ is 10.8% low. The two nearly cancel, and
$\delta^{\ast}$ is 1.5% low. The cancellation belongs to this flow. At larger $\lambda$ the true
$H$ falls further, and the error grows.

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

## Predicted transition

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

### The shape factor fed to the rate

The correlations are fits to Falkner–Skan profiles, so they expect a Falkner–Skan $H$.
Thwaites' method supplies $\lambda$ and a shape fit that is not exactly Falkner–Skan:
it gives $H=2.61$ on a flat plate where Blasius has $2.591$. The rate is very sensitive to
$H$. Near Blasius, $d\ln Re_{x,\text{tr}}/dH\approx-11$, so that 0.7% difference moves
flat-plate transition by about 20%.

The code therefore looks $H$ up in a table of exact Falkner–Skan profiles, or solves the layer
itself. There are four choices (`transition.amplification_shape`):

| Choice | $H$ fed to the rate | Notes |
|---|---|---|
| `falkner_skan_wedge` (default) | Falkner–Skan $H$ of the wedge $U_e\propto s^m$ whose Thwaites $\lambda$, $0.45m/(1+5m)$, equals the local $\lambda$ | Exact $H$ in every wedge flow |
| `falkner_skan_lambda` | Falkner–Skan $H$ at the same value of $\lambda=\theta^2U_e'/\nu$ | Falkner–Skan's own $\lambda$ differs from Thwaites' |
| `thwaites_fit` | The march's own $H(\lambda)$ fit | Puts flat-plate transition about 20% early |
| `finite_difference` | $H$, and $\theta$, of a finite-difference solution of the laminar layer | Carries the history of the gradient; [below](#a-laminar-layer-with-history) |

The table has 600 profiles from separation ($\beta=-0.19884$, $H=4.0292$) to
$\beta=1.957$. It is generated by `verification/attached/falkner_skan_table.py`, which
solves the Falkner–Skan equation with the wall shear $f''(0)$ as the parameter. That
parameter passes smoothly through the fold at separation and clusters rows where $H$
changes fastest. $H$ is interpolated linearly. A fresh solve at row midpoints differs by
at most $2\times10^{-5}$.

Outside the table $H$ is held at its end value, and the gain in $N$ made there is reported
separately (`n_clamped`). With the default choice the separation end is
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

With `amplification_shape: finite_difference`, $s_{\text{sep}}$ is the earlier of that point and
the end of the finite-difference layer ([below](#a-laminar-layer-with-history)).

A trip therefore moves transition upstream but never downstream, as in XFOIL (`TRCHEK2`
and its manual: "free transition can occur upstream of the trip").

| Cause | When | What happens |
|---|---|---|
| `amplification` | $N$ reaches $N_{\text{crit}}$ first | Trip inserted at $s_N$; same switch and blend as a fixed trip |
| `trip` | The trip comes first | As a fixed trip |
| `laminar_separation` | $\lambda$ reaches $-0.09$ first | `fail` (default): stop with "laminar separation before predicted transition". `transition`: abrupt switch at the separation point |
| `trailing_edge` | None of them on the surface | Abrupt switch at the last station, so the wake always starts turbulent |

Under `transition` the turbulent layer starts from the last attached Thwaites state:
at the separation point ($H=3.55$), at the end of the finite-difference layer when that comes
first ($H<3.55$), or, when the march separates at a station because
the gradient jumps there, at that station with the incoming gradient ($H<3.55$). This is
a zero-length separation bubble, which biases the onset upstream. The code has no bubble
model. Somers (NASA TP-1861) notes the same of the Eppler code.

A transition length $L$ blends the closures as for a fixed trip. Two things differ from a
fixed trip. The blend may still be running at the trailing edge, and the intermittency
there is reported. And if the laminar part of the blend reaches $\lambda=-0.09$, the blend
ends there with $\gamma=1$, and `blend_cut` records where. A fixed trip fails instead.

**Coupled sections and wings** treat this differently since their layers displace the flow. Laminar separation is no cause of transition there: the laminar layer runs on with its
shape factor held at $\lambda=-0.09$, and $N$ alone decides, on a wall speed without the suction of the switch
([chapter 12](12-wing-strips.md#transition-that-does-not-feel-its-own-switch)).

### Choosing $N_{\text{crit}}$

$N_{\text{crit}}$ stands for the disturbance level of the free stream, and it has to come
from the user. The XFOIL manual suggests 9 for an average wind tunnel and 10 to 12 for a
clean one. Mack's relation $N_{\text{crit}}=-8.43-2.4\ln T_u$, with $T_u$ as a fraction,
gives 7.2 at $T_u=0.15\%$. It holds only for $T_u$ above about 0.1%. Mack's 1977 report
was not consulted directly; the relation is from van Ingen (AIAA 2008-3830, eq. 30).

![DAMPL correlations and the three shape choices](../figures/envelope-model.png)

### What the method gives on simple flows

For a power-law edge $U_e=Cs^m$, Thwaites' layer is self-similar: $\lambda=0.45m/(1+5m)$
and $H$ are constant, and $Re_\theta^2=c^2Re_x$ with $c^2=0.45/(1+5m)$. Then
$\theta\,dRe_\theta/ds=c^2(1+m)/2$, and $N$ grows linearly in $Re_\theta$ once past the ramp:

$$
\frac{dN}{dRe_\theta}=K f(r),\qquad K=\frac{2A(\hat H)\,(dN/dRe_\theta)}{(1+m)\,c^2} .
$$

This closed form, derived for this project, gives the onset without any march.

| Flat plate, $N=9$ | Onset $Re_x$ |
|---|---|
| Default shape ($H=2.5911$) | $3.09\times10^6$ |
| Falkner–Skan $H$ at the same $\lambda$ | $3.09\times10^6$ |
| Thwaites' fit ($H=2.61$) | $2.50\times10^6$ |
| Default shape, $N=7.2$ and $N=11$ | $2.22\times10^6$ and $4.22\times10^6$ |
| Schubauer and Skramstad, transition region (low turbulence) | $2.8$ to $3.9\times10^6$ |

With the default shape, $N$ at $Re_x=2.8\times10^6$ and $3.9\times10^6$ is 8.43 and 10.47.
van Ingen's full (not envelope) $e^N$ calculation on the exact Blasius profile gives 8.22
and 10.30 there. These are consistency checks, not validation: $N_{\text{crit}}=9$ was
itself calibrated on flat-plate data of this kind.

In wedge flows the comparison can be made with exact Falkner–Skan profiles, whose
$\theta$ and $H$ are known exactly. Over $-0.19\le\beta\le1$, Thwaites' layer with the
default shape puts the onset at 0.998 to 1.107 times the exact $Re_x$. The remaining
difference comes from Thwaites' $\theta$. With the same-$\lambda$ shape the ratio is 0.52 to
1.01, and with Thwaites' fit 0.31 to 2.48. That is why the default is the wedge mapping.
These are model errors of a similarity flow. They say nothing about non-similar flows,
where every mapping is a heuristic.

![Flat plate and wedge flows](../figures/envelope-plate.png)

### The shape rules on an airfoil

On an airfoil the pressure gradient changes along the surface, and the profile lags behind it.
A rule that reads $H$ from the local $\lambda$ has no lag. How much that matters was measured by
solving Prandtl's equations by finite differences on the same inviscid edge speeds, and
feeding the resulting $H$ and $\theta$ to the same growth rate
(`verification/airfoil/shape_rules.py`). There are 8 edge speeds and 20 cases: the upper side of
NACA 0012 at 0° to 3° and 1 million, and of NLF(1)-0416 at four lift coefficients, each at 1, 2, 3 and 4 million.

![Shape factor and amplification from each rule and from finite differences](../figures/shape-rules.png)

Where the finite-difference layer reaches a given $N$, the rules give:

| Rule | $N$, median (range) | Shift of that point, median (range) |
|---|---|---|
| **Where $N$ should be 3 (16 cases)** | | |
| `falkner_skan_wedge` (default) | 4.1 (3.5 to 7.2) | −0.034c (−0.068 to −0.014) |
| `falkner_skan_lambda` | 4.2 (3.7 to 7.8) | −0.037c (−0.078 to −0.019) |
| `thwaites_fit` | 4.1 (2.7 to 6.4) | −0.029c (−0.074 to +0.013) |
| **Where $N$ should be 6 (12 cases)** | | |
| `falkner_skan_wedge` (default) | 7.8 (6.8 to 9.7) | −0.040c (−0.090 to −0.020) |
| `falkner_skan_lambda` | 8.7 (7.5 to 11.0) | −0.052c (−0.117 to −0.030) |
| `thwaites_fit` | 6.3 (5.0 to 7.7) | −0.007c (−0.044 to +0.033) |
| **Where $N$ should be 9 (9 cases)** | | |
| `falkner_skan_wedge` (default) | 11.7 (10.6 to 13.1) | −0.040c (−0.102 to −0.026) |
| `falkner_skan_lambda` | 13.0 (12.2 to 14.8) | −0.061c (−0.156 to −0.038) |
| `thwaites_fit` | 9.1 (7.3 to 10.0) | −0.001c (−0.028 to +0.123) |

**The default rule overpredicts $N$ by about 30% on these airfoils, and puts transition about
0.04c too far upstream for a given $N_{\text{crit}}$.** At 6 and 9 the shift is largest, 0.07c to 0.10c, on NLF(1)-0416 at a lift
coefficient of −0.3, where $N$ grows slowly over a long stretch. In three more cases the default
reaches 9 and the finite-difference layer stops near separation before that, so the rule turns a separation
into a natural transition.

On NACA 0012 the reason shows in the left panel: in a rising pressure the default's $H$ climbs to the
separation value well before the real profile does. `thwaites_fit` comes out right at the
median at 6 and 9, but not for a good reason: at 3 it is as high as the default, on a flat plate its onset is
20% early, in wedge flows it is off by up to a factor of 3, and here its error has either sign. None of the
three local rules is right in both kinds of flow. The cure is a laminar layer that carries its history. XFOIL's
second integral equation carries some of it, but not enough on these edges
([below](#a-laminar-layer-with-history)).

The default has not been changed. It was frozen before the NLF(1)-0416 comparison. The layer with
history that #45 added is the next section.

The finite-difference solver (`verification/attached/laminar_reference.py`) is second order across
the layer. It reproduces the stagnation and flat-plate profiles to 0.05% and Howarth's
separation point, 0.1199, to $3\times10^{-4}$. Halving or doubling the 400 stations on an airfoil moves $N$ at 0.55c by less than 0.01.
The equations are singular at separation, and the march usually ends a little ahead of it, where it finds no
solution. That last point moves with the stations: on NACA 0012 at 0° it is at 0.578c with 400 and 0.591c with
1600. The table uses only points where $N$ is reached before it, and `shape-rules.csv` gives each case's last
station, its wall shear and the reason it is the last.

### A laminar layer with history

`amplification_shape: finite_difference` feeds the rate from a solution of Prandtl's laminar
equations by finite differences, on the same edge speeds
([issue #45](https://github.com/khalilsb/Telltale/issues/45)). It replaces the shape rule and
Thwaites' $\theta$ in the rate. Thwaites' states still go downstream of the onset.

With $\eta=y\sqrt{U_e/(\nu s)}$ and $f'=u/U_e$, the layer obeys

$$
f'''+\frac{m+1}{2}ff''+m\left(1-f'^2\right)=s\left(f'\frac{\partial f'}{\partial s}-f''\frac{\partial f}{\partial s}\right),
\qquad m=\frac{s}{U_e}\frac{dU_e}{ds},
$$

with $f=f'=0$ at the wall and $f'\to1$ at the edge. In wedge flows the right-hand side is zero and
$f$ is the Falkner–Skan profile. Elsewhere it carries the upstream history: the profile lags the
gradient, as the real layer does.

**Discretization.** It is that of the reference layer above: 480 intervals across the layer up to
$\eta=10$, each 1% longer than the one before, central differences across the layer and
second-order backward differences in $\ln s$. Each station is solved by Newton's method for $f$ and
$f'$ together, a banded system with three diagonals on each side. The two layers differ in their stations.
The native layer uses the edge stations, subdivided so that no step is longer than 0.25% of
the branch or 0.05 in $\ln s$. The speed is linear on each segment, so $m$ is exact there. The
first station is at 0.1% of the first edge interval, with the similar profile of a stagnation
point (speed 0 at $s=0$) or of a flat plate.

**The end.** Near separation the equations become singular, and Newton's method stops
converging a little ahead of zero wall shear. A step that finds no solution, or a wall shear
that is not positive, is halved until it is shorter than $10^{-7}$ of the branch. The layer
then ends at its last good station, with a wall shear $f''(0)$ of about $10^{-4}$: the point
is converged, not set by the station spacing. The branch ends where either layer separates
first, the finite-difference one or Thwaites' at $\lambda=-0.09$. If the finite-difference
layer comes first, the onset rule sees a laminar separation there, and Thwaites' state at that
point starts the turbulent march. Whenever the finite-difference layer separates on the surface,
`transition.json` has `finite_difference_separation_s_over_c` and `_x_over_c`, even when
Thwaites' layer separated first and the point lies past the end of the branch.

**Amplification.** $dN/ds$ is evaluated at every station from that station's $H$, $\theta$ and
$Re_\theta$, and taken as linear between stations, so $N$ is a trapezoidal sum. Nothing is
clamped: $H$ never leaves the rate's range before separation. The output column
`amplification_shape_factor` holds the layer's $H$.

A branch of 300 to 700 edge stations takes about half a second.

**Against the reference layer.** On the 20 airfoil cases of the previous section, where the
reference reaches a given $N$:

| Layer | $N$, median (range) | Shift of that point, median (range) |
|---|---|---|
| **Where $N$ should be 3 (16 cases)** | | |
| `finite_difference` | 2.98 (2.87 to 3.00) | +0.0006c (+0.0001 to +0.0020) |
| Two equations, Falkner–Skan closures | 3.40 (3.28 to 4.04) | −0.014c (−0.033 to −0.004) |
| **Where $N$ should be 6 (12 cases)** | | |
| `finite_difference` | 5.98 (5.97 to 6.01) | +0.0006c (−0.0003 to +0.0008) |
| Two equations, Falkner–Skan closures | 6.74 (6.50 to 8.03) | −0.017c (−0.067 to −0.012) |
| **Where $N$ should be 9 (9 cases)** | | |
| `finite_difference` | 9.00 (8.96 to 9.02) | 0.0000c (−0.0009 to +0.0007) |
| Two equations, Falkner–Skan closures | 10.09 (9.70 to 11.91) | −0.016c (−0.103 to −0.014) |

The limit is 5% in $N$ at every point, set in the issue before the layer was written. The
largest difference is 4.4% at 3, 0.55% at 6 and 0.47% at 9. The 4.4% is NLF(1)-0416 at a lift
coefficient of 0.2 and 4 million: $N$ reaches 3 at 0.400c, just ahead of separation, where it
rises steeply, so a shift of 0.002c is 4.4% in $N$. The two layers share their discretization
across the layer but not their stations or edge: the reference reads a cubic spline through
the edge speeds, the native layer the straight segments between them. That accounts for the
small, mostly negative, remainder.

On flat-plate, stagnation and wedge edges ($U_e=s^m$, $m$ = 0, 0.1, 0.3, 0.6 and 1), the
onset Reynolds number is within 0.15% of the closed form with the exact Falkner–Skan $H$ and
$\theta$ for the plate and stagnation flow, and within 0.5% for the three wedges, whose
first, linear, interval starts them as stagnation flow (`envelope.py`). Howarth's
$U_e=1-s$ separates at 0.1197 against 0.1199.

**Why not two integral equations.** XFOIL's laminar layer is an integral method with a
second equation, for the kinetic-energy thickness, so $H$ has history too. Its closures give
$H$, $C_fRe_\theta$ and $2C_DRe_\theta$ as functions of $H^*=\theta^*/\theta$ alone, fitted to
Falkner–Skan profiles. `two_equation_reference.py` does the same with exact Falkner–Skan
closures, so it is exact on every wedge. On the airfoils it is still about 12% high in $N$
at the median and up to 35% at one point, because the profiles there are not Falkner–Skan
profiles:

![The reference layer's closures against the Falkner–Skan ones](../figures/shape-closures.png)

At the same $H^*$, the reference layer has a larger $H$ and less wall friction than the
Falkner–Skan profile. At the 37 points where it reaches $N$ = 3, 6 or 9, the Falkner–Skan $H$
is low by 2.9% at the median and by 1.0% to 11.3% in all, and the Falkner–Skan friction is high
by 25% at the median, from 7% to a factor of 4 next to separation. On NLF(1)-0416 at a lift coefficient of −0.3, the
stations at 0.70c and 0.90c have almost the same $H^*$ (1.5371 and 1.5368), but $H$ is 3.108
against 3.063 and the friction differs from the Falkner–Skan value by 14% and 1%. No closure
in $H^*$ alone can give both. The rate is steep in $H$, so a 3% error in $H$ is a 10 to 30%
error in $N$.

**The default** is still `falkner_skan_wedge`, and the comparisons with experiment were frozen
with it. Rerun with `finite_difference`, they move as #45 expected: transition moves aft
([chapter 10](10-validation.md#with-a-laminar-layer-with-history)).

### Verification

`verification/attached/envelope.py` compares the native march with
`envelope_reference.py`. That file was written separately, from the XFOIL source and the
equations above, without the native code.

| Check | Largest difference | Limit |
|---|---|---|
| `DAMPL` against the separate transcription, 101 points, 20 in the ramp | $3.9\times10^{-15}$ relative | $10^{-12}$ |
| Shape lookup, three choices, 650 values of $\lambda$ | $4.4\times10^{-16}$ | $10^{-13}$ |
| Flat plate and stagnation flow, onset against the closed form, two station sets | $5.8\times10^{-12}$ relative | $10^{-9}$ |
| Same, $N$ above the ramp | $3.4\times10^{-11}$ | $10^{-9}$ |
| Howarth $U=1-s$, separation point $1-2.2^{-1/6}$ | $8.7\times10^{-15}$ | $10^{-12}$ |
| Howarth, $N$ at separation against split quadrature | $8.5\times10^{-11}$ | $10^{-8}$ |
| Howarth, onset against a tight `solve_ivp` march | $2.3\times10^{-10}$ relative | $10^{-8}$ |
| `finite_difference`: flat plate and stagnation flow, onset against the closed form, 200 and 800 intervals | $1.5\times10^{-3}$ relative | $2\times10^{-3}$ |
| Same, wedges with $m$ = 0.1, 0.3 and 0.6 | $4.7\times10^{-3}$ relative | $10^{-2}$ |
| Same, $H$ at $s=1$ against Falkner–Skan, all five | $1.9\times10^{-4}$ | $2\times10^{-3}$ |

Speed is linear between stations, so Thwaites' $\theta$ is exact on a flat plate, at a
stagnation point and on Howarth's edge. Station spacing changes nothing there, and the
checks above, all but the three `finite_difference` rows, test only the quadrature and the
bookkeeping. Those three measure the finite-difference layer's own discretization error. On curved edges the
piecewise-linear speed is an approximation. On $U_e=2\sin s$ and $U_e=se^{-s}$, the
largest error in $N$ before the onset falls at second order: observed orders 1.98 and
1.97 with Thwaites' fit, 2.13 and 1.93 with the default shape, over 400 to 6400
intervals. The table's linear interpolation puts kinks in $H(\lambda)$ at every row, which
makes the default shape converge less regularly. With 6400 intervals the onset is within
$3.3\times10^{-8}$ of the reference, relative.

![Native march against the references](../figures/envelope-checks.png)

The left panel is Howarth's edge at $\nu=10^{-7}$. $N$ reaches 9 at $s=0.0866$ with the
same-$\lambda$ shape, 0.0900 with the default and 0.1023 with Thwaites' fit, all ahead of
separation at $s=0.1231$, where $N$ is 19.0, 17.4 and 12.6. The default holds $H$ at its
separation value for the last 12% of the run, from $s=0.108$ to $0.123$ (shaded). That band
is where the choices differ most. At $\nu=10^{-6}$ the layer separates before any $N$
reaches 9: $N$ at separation is then 3.09, 4.70 and 5.23 in the same order as above
(Thwaites' fit, default, same-$\lambda$).

### On an airfoil

`verification/joukowski/free-transition.json` is the Joukowski airfoil at 1° and
$Re=4\times10^6$, on a coarse 160² grid. The upper side reaches $N=9$ at $x/c=0.27$, ahead
of the point where Thwaites would separate ($x/c=0.38$). The lower side reaches it at
$x/c=0.39$. A trip at $x/c=0.33$ lies between the two. It changes nothing on the upper
side, where free transition comes first, and moves the lower side's onset forward to the
trip. Both sides would otherwise separate laminar well downstream, with $N$ above 18 there,
so the onset is set by amplification with a wide margin.

![Predicted transition on the Joukowski airfoil](../figures/free-transition.png)

The case's results are stored in `tests/golden/free-transition/` and must not change when
the code is refactored. The edge speeds come from the coarse grid. On it, $N$ on the lower
side is 0.20 low at the exact onset, which moves the onset 0.3% of chord downstream. How far
the grid moves $N$ and the onset is measured in [chapter 9](09-verification.md#predicted-transition-on-cut-cell-wall-speeds).
At 130 cells per chord, $N$ at the exact onset can be off by up to 0.14. From about 190 cells
per chord, it is within 0.1 at every grid placement tried. That is an onset shift of about
0.15% of chord.

How well the onset matches a real airfoil is measured in
[chapter 10](10-validation.md#nlf1-0416-transition), against the NLF(1)-0416.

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
| Finite-difference laminar layer for the rate | `src/difference_layer.cpp`, checked in `tests/cpp/difference_layer.cpp` |
| Falkner–Skan shape table | `src/falkner_skan_table.hpp`, from `verification/attached/falkner_skan_table.py` |
| Energy and shear-lag closures | `src/turbulent.hpp` |
| Falkner–Skan comparison | `verification/attached/similarity.py` |
| Envelope march against independent references | `verification/attached/envelope.py`, `envelope_reference.py` |
| Finite-difference laminar layer, and the shape rules against it | `verification/attached/laminar_reference.py`, `verification/airfoil/shape_rules.py` |
| Two equations with exact Falkner–Skan closures | `verification/attached/two_equation_reference.py` |
| Onset rule and trip, plumbing checks | `tests/cpp/transition.cpp` |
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
