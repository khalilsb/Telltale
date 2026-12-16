# Attached fixed-trip verification

This benchmark checks the boundary-layer march and wall-flux feedback
without a moving separation endpoint. The one-metre plate has an imposed
trip at 0.2 m. The inlet speed is 40 m/s, kinematic viscosity is 10⁻⁵ m²/s,
density is 1.2 kg/m³ and length Reynolds number is four million. These are
verification inputs. No transition location is inferred from the flow here; predicted
transition is checked in `envelope.py` (see [chapter 6](../../docs/theory/06-boundary-layers.md#predicted-transition)).

![Fixed-trip plate and channel](../../docs/figures/attached-channel.png)

## What the native model computes

`aero::march_fixed_trip` accepts ordered distance and edge-speed samples,
kinematic viscosity and trip distance. It inserts a linearly interpolated
trip if necessary. The upstream Thwaites calculation retains the original
laminar separation and shape-fit limits. Combining its momentum-thickness
derivative with the incompressible momentum balance gives
`Cf/2 = (0.225 + (H−1) λ) / Re_θ`. The origin has no reported local friction.

The trip preserves momentum thickness θ and displacement thickness δ*.
By default the trip sample reports the downstream skin friction. This is an abrupt
model switch. The dip in δ* just after the trip reflects rapid adjustment
of the shape factor and needs physical validation.

Downstream, the native solver advances θ and volume flow Q with fourth-order
Runge–Kutta substeps no longer than the current θ. It uses the
[Head entrainment and Ludwieg–Tillmann correlations, equations 51–53](https://elth.ucv.ro/fisiere/anale/2011/14.pdf#page=7)
and the incompressible momentum balance, with H = δ*/θ and H₁ = Q/(Uθ).

```text
dθ/ds = Cf/2 − (H+2) θ (dU/ds)/U
dQ/ds = 0.0306 U (H₁−3)^−0.6169
Cf    = 0.246 × 10^(−0.678 H) Re_θ^−0.268
```

The two fitted H₁(H) branches leave a narrow gap. The inverse uses H = 1.6
in that gap. The solver rejects H₁ ≤ 3.3, invalid edge data, pre-trip
separation and missing laminar displacements. These numerical limits do
not establish physical attachment. The model cannot predict a separated
wake, transition onset or compressibility effects.

## Independent checks

- Compare the pre-trip plate against the existing Blasius reference. Relative
  tolerances are 1.1% for θ and Cf, 1.8% for δ* and 0.8% for H.
- Integrate θ and H₁ directly with SciPy DOP853 for downstream edge-speed
  slopes of 0, +5 and −3 s⁻¹. This uses the same empirical relations but a
  different state vector and integrator. Across four grids the maximum
  relative difference in θ, δ*, H and Cf was 2.88 × 10⁻⁷ or less.
- For the flat plate, integrate the singular laminar Cf analytically and
  the downstream Cf by trapezoids. Compare with twice the exit momentum
  thickness divided by plate length. The table reports the relative error.

## Laminar pressure gradients

The [Falkner–Skan comparison](../../docs/figures/falkner-skan.png) separates
numerical integration error from the bias of the Thwaites approximation.
The reference uses the [Falkner–Skan similarity equation](https://brennen.caltech.edu/fluidbook/basicfluiddynamics/Boundarylayers/falknerskansolutions.pdf)
for U = xᵐ with β = 2m/(1+m). SciPy solves the boundary-value problem
with zero velocity and stream function at the wall and unit velocity at
the outer boundary. Moving the latter from η = 12 to 16 changes each
reference by less than 10⁻⁷ in similarity units. Integrating the profile
gives θ and δ*. The wall derivative gives Cf. The test checks the integral
momentum balance and recovers the Blasius values at m = 0.

The native march samples the power law at 128, 512 and 2,048 intervals.
For fractional exponents, a constant-speed segment of length 0.01/(1+5m)
supplies the exact integral of U⁵ up to x = 0.01. This avoids evaluating
singular inlet data. Only the endpoint at physical x = 1 is compared.
For m = 1 the native finite stagnation-point limit is used directly.

| Exponent | Momentum thickness | Displacement thickness | Shape factor | Skin friction |
| ---: | ---: | ---: | ---: | ---: |
| −0.05 | +3.08% | +0.69% | −2.32% | +4.23% |
| 0 | +1.01% | +1.75% | +0.73% | +1.01% |
| 0.2 | −3.07% | +1.20% | +4.40% | −1.47% |
| 1 | −6.32% | −0.32% | +6.41% | −3.17% |

These are signed differences relative to the similarity solution. The
regression checks the native calculation against the continuous Thwaites
power-law limit, with θ√(U/νx) = √[0.45/(1+5m)]. The finest grid must
agree within 10⁻⁶ relative for θ and 10⁻³ for all four quantities.
The larger discrepancies in the table remain model errors. In particular,
the small displacement error in stagnation flow masks opposing errors in
momentum thickness and shape factor.

```powershell
python verification/attached/similarity.py build/msvc/Release/aero-verify.exe --plot docs/figures/falkner-skan.png
```

## Two-way channel

The slip upper wall is at height A(s). The bottom layer supplies mass
defect D = ρUδ*. Each fluid control volume receives wall flux Dᵢ − Dᵢ₊₁.
The native driver blends the previous and new defects equally and solves
one-dimensional continuity for the next edge speed. At convergence
`ρU(A−δ*)` equals the inlet mass flow per unit span. The maximum wall-flux
mismatch and local mass imbalance must each fall below 10⁻¹⁰ when divided
by ρ Uᵢₙ Δs. The tests also check every face and the total flux.

For the manufactured case choose A = 0.15 m + δ* from the independent
uniform-speed reference. Starting from the inviscid area solution, the
coupled iteration must recover 40 m/s. Maximum relative speed error stayed
below 4 × 10⁻¹⁰. A straight 0.15 m channel instead accelerates as the
boundary layer grows.

| Intervals | Plate drag error | Manufactured iterations | Straight iterations | Straight exit speed (m/s) |
| ---: | ---: | ---: | ---: | ---: |
| 40 | 0.779% | 29 | 27 | 40.523216 |
| 80 | 0.277% | 30 | 28 | 40.523214 |
| 160 | 0.0903% | 31 | 29 | 40.523215 |
| 320 | 0.0261% | 32 | 29 | 40.523217 |

The counts include the initial evaluation. This verifies conservative
feedback for a reduced outer equation. The full-potential airfoil and
viscous wake have separate convergence and validation requirements.

## Reproduce

Use a Release build and the Python test and plot extras. From the project root run

```powershell
python verification/attached/channel.py build/msvc/Release/aero-verify.exe --plot docs/figures/attached-channel.png
ctest --test-dir build/msvc -C Release -R "fixed-trip-interface|attached-channel" --output-on-failure
```

`aero-verify --fixed-trip` reads a JSON object from standard input with
`stations`, `speed`, `trip`, `kinematic_viscosity` and `density`. Supplying
`channel_height` enables feedback and requires the trip on the grid.
It returns `states`, integrated `cv_wall_flux` and the channel residual
`history`. The Python campaign uses this interface for all native solves.

## Prescribed transition length

The optional verification input `transition_length` sets L in metres.
On the airfoil, `boundary_layer.transition_length_over_c` sets L/c for
`one_way_fixed_trip`. Omit it or use zero for the original abrupt switch.
For positive L, the trip sets onset and L is the distance from 25% to 75%
intermittency. The [Dhawan–Narasimha curve](https://link.springer.com/article/10.1007/s00348-015-1977-8)
gives γ = 1 − exp(−0.412 ((s − trip)/L)²) downstream. We take γ = 0
upstream and γ = 1 after six lengths, where the remaining laminar weight
falls below 3.7 × 10⁻⁷. Both branches must accommodate that interval.

This experiment prescribes L. It tests an approximate closure inspired by
[conditional averaging](https://engineering.jhu.edu/zaki/wp-content/uploads/2018/12/Nolan_JFM_2013_sm.pdf#page=10).
Continue an auxiliary Thwaites solution over the transition. Evaluate Head
with the evolving mean θ and Q. At each Runge–Kutta stage use
H = (1 − γ) H_lam + γ H_Head and an analogous blend of Cf in the single
momentum equation. Integrate Q as before and recover δ* = Hθ. The linear
blend of H and use of mean θ in the entrainment model are modeling choices
that need physical validation. Steps inside transition are limited to L/16
and θ. The march fails if either required closure leaves its domain.
The trip row has laminar shear for positive L. Output includes
`intermittency` and the CSV regime is `transition` for 0 < γ < 1.

![Gradient and refinement comparison](../../docs/figures/transition-response.png)

Peak absolute d(Uδ*)/ds divided by inlet speed over 0.20–0.34 m, using
2,560 equal intervals on the full plate, is shown below. Channel height
is 0.15 m. The final column compares integrated plate Cf with 2θ at exit
using the analytic upstream contribution.

| L (m) | Plate | Coupled channel | Relative drag error |
| ---: | ---: | ---: | ---: |
| 0 | 0.095211 | 0.092294 | 4.73 × 10⁻⁶ |
| 0.01 | 0.007420 | 0.007498 | 4.00 × 10⁻⁸ |
| 0.02 | 0.003169 | 0.003170 | 8.39 × 10⁻⁸ |

From 1,280 to 2,560 intervals each finite-length peak changed by less than
0.5%. The abrupt plate peak grew another 18% at 5,120 intervals. The
independent DOP853 plate integration in θ and H₁ agreed with native θ, H,
δ* and Cf within 2 × 10⁻⁷ relative across all sampled grids. This checks
the implementation of the same closures. At 5,120 intervals the abrupt
channel reached the iteration limit and both finite channels reached the
Thwaites separation limit during iteration. The stress run reports these
failures separately. CTest requires success through 2,560 intervals.

```powershell
python verification/attached/transition.py build/msvc/Release/aero-verify.exe --stress --plot docs/figures/transition-response.png
```
