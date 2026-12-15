# Archive: 5° laminar feedback experiments

These runs tried to couple the attached laminar layer to the outer flow at
5° incidence, where the layer separates. None of them converged. The fixed-trip
studies in [the live notes](../../joukowski/README.md) replaced them. The scripts
still run, and their tests run with `python -m pytest tests/archive`.

## Successive attached-layer updates

Run the shared-nose C++ outer solve and Thwaites march repeatedly at fixed
panel resolution. The Python driver starts all three relaxation weights from
the same unforced field for each placement. On each panel it applies the old
wall speed plus a fraction of the difference between the new displacement-flux
target and the old speed. A moving separation point changes the target's
support. Previously applied flux beyond that point decays with relaxation.

```powershell
python verification/archive/exchange/relaxation.py build/msvc/Release/aero-solve.exe build/fit-run/tapered_shared_nose --out build/relaxation-run --steps 40 --plots
python verification/archive/exchange/endpoint_probe.py build/msvc/Release/aero-solve.exe build/relaxation-run --out build/endpoint-control
```

The study measures the full target-minus-applied speed on the fixed panel mesh
before multiplying by the relaxation weight. Its convergence criteria require
a maximum mismatch below or equal to 1e−4 U∞, a lift-coefficient change at most
1e−5 and both endpoint movements at most 0.001c for three consecutive updates.
At a slope jump, the terminal station can be outside the displacement fit. In
that case the flux uses the connected history through the last valid upstream
station. An interior displacement gap ends that run. The driver records each
branch's coverage and excludes the undefined target from residual statistics.

| Placement | Relaxation | First upper criterion s/c | Updates | Outcome | Last available max mismatch / U∞ |
| --- | ---: | ---: | ---: | --- | ---: |
| Centered | 5% | 0.1771 | 40 | Step limit | 0.0304 |
| Centered | 10% | 0.1771 | 6 | Lower displacement gap | 0.1360 |
| Centered | 25% | 0.1594 | 3 | Lower displacement gap | 0.0944 |
| Shifted | 5% | 0.1697 | 40 | Step limit | 0.1293 |
| Shifted | 10% | 0.1671 | 40 | Step limit | 0.0262 |
| Shifted | 25% | 0.1243 | 5 | Lower displacement gap | 0.1260 |

The unforced upper criterion was at 0.1784c centered and 0.1639c shifted,
measured along the surface from stagnation. On the centered 5% run, the last
lift change was −9.32e−6 while the speed mismatch was still 0.0304 U∞. All
134 feedback solves met the native outer tolerances. At the last evaluable
update of every chain the peak mismatch lay within 0.0014c of an attached
branch endpoint. [Relaxation histories](../../../docs/figures/archive/relaxation.png)

For each of the three interior gaps, the endpoint control replays that one
update from the same applied field. It averages the proposed speed increment
over the five panel midpoints within one Cartesian grid spacing on either
side of the **previous lower** endpoint, weighting by panel length to preserve
net mass flux. The centered 10% and shifted 25% replays recover a contiguous
attached displacement history. Their remaining maximum mismatches are 0.1152
and 0.0919 U∞. The centered 25% run still has an interior gap at s/c ≈ 0.616,
upstream of the previous lower endpoint at 0.688. This control diagnoses
local sensitivity. A physical displacement continuation through separation
remains open.

`comparison.csv` summarizes each chain and locates its peak residual.
Per-weight JSON histories and native case outputs are retained. To continue
chains that reached the step limit, reuse the same binary and case files and
pass `--extend` with a larger `--steps` value.

## Conservative continuation at a moving endpoint

The C++ library's `continued_displacement_wall_flux` takes an attached
mass-defect history, fixed wall-face edges, and a prescribed downstream
plateau location and value. Over the intervening interval it uses a cubic
Hermite polynomial. The value and slope at the upstream join come from the
last station and the last secant of the attached history. The downstream
join has the prescribed plateau value and zero slope. Each fluid-cell wall
flux is the defect at the left edge minus the defect at the right edge,
including when a face straddles a join.

```powershell
python verification/manufactured/endpoint_flux.py build/msvc/Release/aero-verify.exe --out build/endpoint-test --plots
python verification/archive/exchange/endpoint_probe.py build/msvc/Release/aero-solve.exe build/relaxation-run --continuation-verify build/msvc/Release/aero-verify.exe --width-cells 2 --out build/endpoint-2h
```

The manufactured surface coordinate spans [0,1]. The attached defect is
0.12 + 0.7s + 0.35s² + 0.12s³. A bridge of width 3/16 joins a plateau
equal to the terminal defect or greater by 0.045. An independent reference
integrates the prescribed quadratic derivative on each piece. The sweep uses
17 endpoint positions and two panel alignments. Both the attached stations
and the wall panels are refined. With a fixed nonzero bridge width, matching
the last secant gives approximately first-order accuracy on the finest grids.

| Wall panels | Maximum panel-mean flux error | Maximum error in flux change as endpoint moves |
| ---: | ---: | ---: |
| 32 | 9.74e−3 | 2.57e−3 |
| 128 | 3.12e−3 | 1.96e−3 |
| 512 | 8.33e−4 | 8.69e−4 |
| 2,048 | 2.11e−4 | 2.28e−4 |

The largest absolute mass imbalance across the sweep was 4.17e−17 or less.
In the equal-plateau test the cutoff also preserves total mass. It sets the
flux to zero immediately downstream, leaving a maximum local error of 1.038
on the finest grid. The cubic's positive and negative downstream fluxes
integrate to zero in this control. [Local flux and grid refinement](../../../docs/figures/moving-endpoint-flux.png)

The airfoil replay uses the last two valid lower-branch defect stations from
the update preceding each interior gap. The native verification runner
computes the extension on the polygon panel edges. The test changes only the
lower downstream contribution, keeps the terminal defect as its plateau and
uses the original relaxation weight. The two trial widths are two and four
Cartesian grid spacings (0.0155c and 0.0310c). Each replay has the same net
wall flux as its cutoff control to roundoff.

| Placement and weight | Update replayed | Interior gap after 2h / 4h | First gap position relative to bridge start, 2h |
| --- | ---: | --- | ---: |
| Centered, 10% | 6 | Yes / Yes | 0.0031c upstream |
| Centered, 25% | 3 | Yes / Yes | 0.0691c upstream |
| Shifted, 25% | 5 | Yes / Yes | 0.0025c upstream |

The gap positions use the same polygon contour coordinate in both states.
All six outer solves converged; the largest absolute lift change from the
corresponding cutoff update was 0.000157. The prescribed extension is a
numerical control. Its width and plateau do not supply a separated-flow or
wake closure.

### Lower-surface gradients at the first gap

The three failed relaxation chains supply a fixed polygon station for each
comparison. In the raw update, the edge speed rises across the panel interval
that ends at the first interior displacement gap. The resulting Thwaites
parameter exceeds the shape-factor fit limit of +0.1. Decomposing its change
as Δλ = q_new Δg + g_old Δq, with q = θ²/ν and g = dUe/ds, assigns
99.6% to 99.9% of the increase to the edge-speed gradient in these cases.
The station comparison uses the polygon arc because the stagnation point moves.

The upstream control averages the proposed wall-speed increment over a
radius of one or two Cartesian spacings about the incoming interval midpoint.
Only whole panels within the previous lower attached interval are eligible.
The length-weighted mean preserves integrated flux. The windows contained
4–6 panels at radius h and 6–10 at radius 2h. The largest difference in
net prescribed wall flux from the raw update was 1.8 × 10⁻¹⁸ or less.

| Placement, weight | Raw λ | Downstream 2h λ | Upstream h / 2h λ | Original station on next ordinary update, both radii |
| --- | ---: | ---: | ---: | --- |
| Centered, 10% | 0.149 | 0.166 | 0.012 / 0.011 | Inside attached interval |
| Centered, 25% | 0.138 | 0.138 | −0.034 / −0.035 | Separation 0.0829c upstream |
| Shifted, 25% | 0.230 | 0.259 | 0.040 / 0.037 | Separation 0.0828c upstream |

All six upstream replays recovered displacement at the original station.
All six subsequent ordinary updates produced continuous input through their
own separation criterion, but only the centered 10% pair still covered the
original station. The experiment locates the immediate fit failure. The
upstream window was selected from the failed update, so its performance as a
predictive coupling rule remains open.

The figure shows the incoming outer velocity gradient even beyond the BL
endpoint. The λ and displacement curves use only emitted BL states, and a
displacement secant requires valid thickness at both stations. The vertical
line marks the original gap and the dotted horizontal line marks λ = +0.1.
The separation station can use the outgoing velocity gradient.
[Matched gradient profiles](../../../docs/figures/archive/gap-gradient.png)

With the archived relaxation chains and downstream 2h control available,
run the two windows in fresh output directories and render the comparison.
The plotting command also writes `matched-stations.json` under `build/upstream-gap`.

```powershell
python verification/archive/exchange/endpoint_probe.py build/msvc/Release/aero-solve.exe build/attached-relaxation --out build/upstream-gap/1h --gap-radius-cells 1
python verification/archive/exchange/endpoint_probe.py build/msvc/Release/aero-solve.exe build/attached-relaxation --out build/upstream-gap/2h --gap-radius-cells 2
python verification/archive/exchange/gap_gradient.py build/attached-relaxation build/endpoint-continuation/2h build/upstream-gap docs/figures/archive/gap-gradient.png
```

### Conservative filtering of the lower-surface update

The two 25% restarts identify an adverse velocity gradient on the interval
leaving the panel where the native laminar march first reports separation.
At that panel the ordinary update drives the outgoing Thwaites parameter
below −0.09. The table uses the same two panel centers in all three states,
starting from the radius-h replay. Flux increments are integrated over each
panel, in the fluid control-volume outward convention.

| Placement and weight | Outgoing λ before / ordinary / filtered | Ordinary panel flux increments × 10⁵ | Filtered panel flux increments × 10⁵ | Lower separation s/c before / ordinary / filtered |
| --- | --- | --- | --- | --- |
| Centered, 10% | −0.241 / −0.226 / −0.225 | +2.22, −0.01 | +2.22, −0.01 | 0.543 / 0.543 / 0.543 |
| Centered, 25% | −0.028 / −0.091 / −0.023 | +1.40, +7.68 | −0.61, −0.77 | 0.638 / 0.533 / 0.543 |
| Shifted, 25% | −0.047 / −0.158 / −0.051 | −6.42, +9.78 | −0.70, +0.41 | 0.555 / 0.469 / 0.555 |

Filtering kept both 25% cases above the separation threshold at the traced
panel. The centered case separated three panels farther downstream. The
shifted case recovered its previous attached extent. On both grids the
ordinary restart from the radius-2h replay triggered separation on the
same panel as its radius-h counterpart.

The C++ kernel solves a one-dimensional finite-volume Helmholtz equation
for the proposed increment, with smoothing length equal to one Cartesian
spacing and zero diffusive flux at each end of the patch. The verification
driver selects whole panels from the current lower stagnation point through
the last valid attached station. The length-weighted speed integral is
conserved. The coupling residual is measured against the original displacement
target. A nonuniform three-panel manufactured test checks the native solve.

With a 40-update budget from identical unforced states, ordinary 25%
feedback first lost lower-surface displacement on updates 3 and 5. The
filtered iteration first lost it on updates 20 and 22. The centered run
exceeded the positive shape-fit limit at s/c = 0.5271 and 0.5302. The
shifted run exceeded it at s/c = 0.5609. Net flux differences between the
filtered and ordinary proposals at the same state stayed below 2.2 × 10⁻¹⁹.
Across the 40 complete filtered updates, the largest wall-speed mismatch lay
within one Cartesian spacing of its branch's last valid station 36 times.
Upper-branch panels accounted for 23 of the 40 maxima. Both runs ended with
incomplete displacement. [Residual, separation and lift histories](../../../docs/figures/archive/filtered-relaxation.png)

Reducing only the final proposed increment produced complete displacement in
all four retries. The maximum and length-weighted RMS mismatches both fell
from the preceding complete state. These are single-step retries.

| Grid | Maximum mismatch before | At 12.5% | At 6.25% | Lower separation s/c at both reduced weights |
| --- | ---: | ---: | ---: | ---: |
| Centered | 0.1507 | 0.0375 | 0.0402 | 0.5333 |
| Shifted | 0.1560 | 0.0887 | 0.0972 | 0.5640 |

To repeat the restarts and the 25% histories from the unforced airfoil, use
a fresh output directory. The driver saves the separation traces and the
panel with the largest mismatch at every complete update. The failed-step
replays include both residual norms and the attached extent on each surface.

```powershell
python verification/archive/exchange/filtered_relaxation.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/attached-relaxation build/upstream-gap build/filtered-relaxation-40 --steps 40 --plot docs/figures/archive/filtered-relaxation.png
```

### Adaptive step reduction from the unforced airfoil

Both 320² grids start from the saved unforced solution with 1,024 panels at
5° incidence. Each feedback update proposes a 25% step using the same native
lower-surface filter. If the new BL profile has incomplete displacement input,
the driver halves the increment and solves again from the last accepted state.
Each new update starts at 25%. A trial needs continuous displacement on both
attached branches, with the existing exception for a terminal separation
station. The acceptance rule allows the true wall-speed mismatch to rise.

Three consecutive accepted updates must each meet all three established
convergence limits: maximum mismatch ≤ 10⁻⁴ U∞, absolute lift change ≤ 10⁻⁵
and maximum endpoint movement ≤ 10⁻³ chord. The trial floor is 25% / 256.
An invalid trial at the floor, or three consecutive accepted floor steps
outside tolerance, ends the run with a stall status. The histories retain
every trial, its weight and its accepted parent.

| Grid placement | Accepted updates | Updates requiring 12.5% | Final max mismatch / U∞ | Final RMS / U∞ | Final upper / lower separation s/c | Final lift coefficient |
| --- | ---: | --- | ---: | ---: | --- | ---: |
| Centered | 40 | 20 | 0.1090 | 0.00613 | 0.0824 / 0.4508 | 0.59838 |
| Shifted | 40 | 22, 37 | 0.0748 | 0.00296 | 0.0680 / 0.4750 | 0.59847 |

All three rejected 25% trials recovered at 12.5%, and each retry reduced the
maximum mismatch from its parent. Both histories reached the iteration limit.
On each grid, 36 of the 40 accepted states had their largest mismatch within
one Cartesian spacing of the last valid displacement station on the affected
branch. At update 40 the centered lower endpoint moved 0.0826 chord, while
the shifted endpoints moved less than 0.000001 chord. Both maximum residuals
were still above tolerance. [Full iteration histories](../../../docs/figures/archive/adaptive-relaxation.png)

Four independent probes from each final state sampled weights of 25%, 12.5%,
6.25% and 3.125%. All eight had continuous displacement. On the shifted
grid, 25% raised the maximum mismatch from 0.0748 to 0.1370 and the RMS
from 0.00296 to 0.00724. At 12.5% both fell, to 0.0654 and 0.00276.
On the centered grid all four weights reduced both norms, with 25% giving
the lowest maximum mismatch (0.0349). Probe states are recorded separately
from the 40 accepted updates.

```powershell
python verification/archive/exchange/adaptive_relaxation.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/attached-relaxation build/adaptive-relaxation --steps 40 --plot docs/figures/archive/adaptive-relaxation.png
```

### Step acceptance by residual decrease

Two comparison runs retain the filter, the 25% starting weight, the eight
allowed halvings and the 40-update budget. A complete trial must reduce
either the maximum panel mismatch or its length-weighted RMS, depending on
the run. A trial meeting all three existing convergence tolerances can also
be accepted so the solver can check three consecutive small updates.

| Grid | Acceptance rule | Accepted updates | Native trial solves | Final maximum / U∞ | Final RMS / U∞ |
| --- | --- | ---: | ---: | ---: | ---: |
| Centered | Maximum decrease | 0 | 9 | 0.029133 | 0.005056 |
| Centered | RMS decrease | 0 | 9 | 0.029133 | 0.005056 |
| Shifted | Maximum decrease | 0 | 9 | 0.028046 | 0.004940 |
| Shifted | RMS decrease | 3 | 29 | 0.030240 | 0.004911 |

All 56 native trial solves produced complete attached displacement. Each
chain exhausted the tested weights. The shifted RMS run accepted 3.125%,
0.1953125% and 0.1953125%. Its lower separation station moved from 0.75679
to 0.76207 chord, the upper from 0.16387 to 0.16961, and lift changed from
0.59615 to 0.59637. At the same third update, the coverage-only control had
maximum mismatch 0.14419 and RMS 0.00797. The coverage-only controls reached
40 updates on both grids. None of the three rules reached coupled convergence.

At startup a 25% joint step would reduce the centered maximum mismatch from
0.02913 to 0.02185 if the target were held fixed. Recomputing the outer
flow and boundary layer instead gives 0.09352. The corresponding shifted
values are 0.02805 initially, 0.02103 with a fixed target, and 0.13239 with
the recomputed target. The plot uses 1 for the initial value of each norm.
[Startup response and single-surface trials](../../../docs/figures/archive/residual-acceptance.png)

The single-surface probes apply the existing proposed increment only on panels
whose centers lie on the selected side of the unforced stagnation point.
Each probe has its own net prescribed wall flux. At 1.5625%, the centered
upper-only step raised the maximum by 23.36%, while the lower-only step
raised it by 0.058%. On the shifted grid the lower-only step reduced the
maximum by 1.00% and RMS by 0.20%. These local responses depend on grid
placement and do not establish a convergent direction on the centered grid.

```powershell
foreach ($norm in 'maximum','rms') {
    python verification/archive/exchange/adaptive_relaxation.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/attached-relaxation "build/residual-acceptance/$norm" --acceptance $norm
}
python verification/archive/exchange/residual_acceptance.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/attached-relaxation build/residual-acceptance/maximum build/residual-acceptance/startup docs/figures/archive/residual-acceptance.png
```

### Joint correction from signed surface responses

The residual vector is the recomputed target wall speed minus the applied
speed on every panel, normalized by freestream speed. Split the existing
filtered update at stagnation and perturb the upper and lower directions
separately. At each of two probe sizes, half the positive-minus-negative
residual difference gives one response column per surface. A bounded
two-variable least-squares fit minimizes the predicted length-weighted RMS,
allowing each surface coefficient to range from minus to plus its probe size.
The maximum mismatch is an independent check. The experiment reuses the
archived positive probes and solves the negative probes, joint updates and
half-length checks with the native executable.

| Grid | Probe size | Fitted upper / lower weight | Predicted / measured RMS change | Measured maximum change |
| --- | ---: | ---: | ---: | ---: |
| Centered | 1.5625% | +0.0970% / +0.1034% | −0.0046% / +0.0379% | +0.0308% |
| Centered | 0.09766% | −0.09766% / +0.09766% | −0.0895% / −0.0710% | −0.0236% |
| Shifted | 1.5625% | +1.5625% / +1.1953% | −0.5059% / −0.4934% | +2.3703% |
| Shifted | 0.09766% | −0.09766% / +0.09766% | −0.1024% / −0.0846% | −1.0186% |

Small probes kept both separation points and the last valid displacement
stations on their original panels for both placements. At the larger size,
the centered lower endpoint moved three panels under the negative lower
probe. Some shifted probes moved an endpoint by one panel. The half-length
joint checks at the smaller size also reduced both norms on both grids.
[Predicted and measured joint corrections](../../../docs/figures/archive/joint-correction.png)

Refitting at the first small correction produced another RMS reduction on
the centered grid (0.0366%). On the shifted grid, the fit predicted a
0.00086% reduction and the native solve measured a 0.0311% increase, even
as the maximum fell by 0.1093%. Both endpoints stayed on the same panels.
Over 99.6% of the length-weighted squared error in the refitted residual
vector on each grid lay within one Cartesian spacing of the panel containing
the lower branch's last valid station. The largest contribution was on
panel 866 for both grids (zero-based). This is the error of the local
response model, measured against the fresh coupled solve.

Replaying the baseline and both small joint inputs with the outer residual
and mass-balance tolerances tightened tenfold reproduced the signs of all
eight changes in RMS and maximum mismatch. After two trials the maximum
mismatches at the tighter tolerance were 0.02912 (centered) and 0.02773
(shifted), compared with the coupling tolerance of 0.0001.

```powershell
python verification/archive/exchange/joint_correction.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/attached-relaxation build/residual-acceptance/startup build/joint-correction --plot docs/figures/archive/joint-correction.png
```

### Resolving the separation event within a panel

The first small joint correction supplies the parent state on both grids.
The shifted lower branch ends on panel 867 in all three cases below.
The negative probe meets the separation criterion at the panel midpoint
when the march evaluates the outgoing velocity gradient. The parent and
positive probe cross the criterion inside the outgoing interval, adding a
terminal station. The following fluxes are integrated outward from the fluid
control volume. Each equals the signed change in interpolated mass defect
between the two panel edges, with the defect held constant past separation.

| Shifted lower probe | Fraction along panel 867 | Last segment length | Last mass-defect slope | Flux on 866 / 867 (×10⁻⁴) |
| --- | ---: | ---: | ---: | ---: |
| Negative | 0.50000 | 0.011156 | 0.02139 | −1.7125 / −1.1911 |
| Parent | 0.50076 | 0.00000847 | 11.034 | −1.2287 / −1.6239 |
| Positive | 0.69241 | 0.002143 | 0.04741 | −1.2772 / −1.7347 |

The parent's large terminal slope acts over a very short segment. Its
integrated defect increment is 0.00009343. Predicting the signed tangential
velocity from the four axis probes, then replaying the native stagnation
search and Thwaites march, lets the separation criterion select the segment
for each trial. Replaying the five input velocity fields on each grid
reproduced the panel targets from the original wall-piece transfer.

For the prior shifted refit, the RMS error of the predicted residual vector
fell from 1.98 × 10⁻⁴ to 2.07 × 10⁻⁹ U∞. On a fresh mixed trial, the errors
were 5.13 × 10⁻⁵ and 2.45 × 10⁻⁹ U∞. The new predictor correctly anticipated
the RMS increase in both cases. The error on the fresh centered mixed trial
fell from 1.48 × 10⁻⁵ to 4.50 × 10⁻⁹ U∞.
[Endpoint motion, panel fluxes and prediction errors](../../../docs/figures/archive/endpoint-response.png)

The search sampled 64 mixed inputs per grid, admitting predicted decreases
in both maximum and RMS mismatch and ranking these by RMS. On the centered
grid 26 qualified. The selected input repeated the earlier refit and reduced
RMS by 0.03665% and maximum by 0.02368%. On the shifted grid none qualified.
Of 80 additional smaller inputs including single-surface directions, four
qualified. The selected input used an upper weight of −0.01221% and zero
lower weight. The coupled solve measured an RMS decrease of only 0.000014%
and a maximum decrease of 0.11938%. Tightening both outer tolerances tenfold
kept both signs. The final maximum mismatch was 0.02773, versus the 0.0001
coupling tolerance. The trials test a local predictor and a bounded search.

```powershell
python verification/archive/exchange/endpoint_response.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/joint-correction build/endpoint-response-refined --plot docs/figures/archive/endpoint-response.png
```

### Conservative panel exchanges on both surfaces

Each local perturbation transfers the same integrated mass flux between
two neighboring panels. Wall speeds have opposite signs and magnitudes
inversely proportional to panel length. The lower pair spans the last
valid displacement panel and its upstream neighbor. The upper pair starts
at the largest absolute upper mismatch and extends one panel upstream.
Panel numbering follows the contour from the upper trailing edge.

The comparison starts at the first small joint correction on both grids.
The upper branch accounts for 67.1% of the length-weighted squared mismatch
on the centered grid and 65.8% on the shifted grid. The initial upper pairs
are 427–428 and 384–385 respectively. The lower pairs are 865–866 and
866–867. Each pair's peak perturbation speed is capped at the largest speed
of the corresponding surface probe on those panels.

Signed C++ runs measure the edge-velocity response to each exchange. The
search replays the native boundary layer, requires a predicted decrease in
both mismatch norms, and ranks the candidates by RMS. The two-surface
control uses the same surface coefficients available to the exchange search.
The table reports reductions from the common starting state in fresh solves.

| Grid | RMS reduction, two surfaces | Best with lower exchange | Best with upper exchange | Both exchanges, bounded search |
| --- | ---: | ---: | ---: | ---: |
| Centered | 0.03665% | 0.05800% | 0.03673% | 0.05809% |
| Shifted | 0.000014% | 0.00047% | 0.01418% | 0.01464% |

On the shifted grid, turning off the selected lower exchange while keeping
its surface weights raised the RMS by 0.00119% relative to the starting
state. The small positive reduction in the table required resolving exchange
amplitudes as small as 1/32 of the lower probe.
[Lower exchange and matched controls](../../../docs/figures/archive/panel-exchange.png)

The paired search combines exchange amplitudes at the surface weights
selected by the controls and single-pair searches. With those surface
weights fixed, the four on/off combinations preserve total wall flux to
roundoff. The figure's first row compares those matched controls. The
second row tests larger steps along the chosen direction, beyond the initial
speed cap. Multiplying by 8 on the centered grid and 16 on the shifted grid
reduced both norms. Doubling those multipliers increased both norms above
their starting values. These are discrete samples of the step response.

For subsequent updates, the predictor starts from the latest accepted
velocity field and tests each signed direction and each signed pair at ten
scales. A candidate needs a complete attached profile and a decrease in
both norms in a fresh native solve. If the search exhausts its candidates
after the peak shifts, it can remeasure the upper pair once. The common
convergence limits still apply.
[Matched controls, step size and accepted updates](../../../docs/figures/archive/paired-exchange.png)

| Grid | Accepted updates after scaling | Final maximum / U∞ | Final RMS / U∞ | Maximum reduction | RMS reduction |
| --- | ---: | ---: | ---: | ---: | ---: |
| Centered | 14 | 0.028062 | 0.0050373 | 3.654% | 0.304% |
| Shifted | 40 | 0.026900 | 0.0049098 | 3.101% | 0.524% |

Reductions include the scaled step and use the common starting state for
each grid. On the centered grid the search found no further joint decrease
after 14 follow-up updates. On the shifted grid the maximum moved from panel
384 to 423. The fixed directions gave one follow-up improvement. Moving the
upper exchange to panels 423–424 enabled another 39 accepted updates. Six
shifted proposals failed the native acceptance test and were discarded.
The final maximum mismatches exceed the 0.0001 tolerance on both grids.

Tightening the outer residual and mass-balance tolerances by a factor of ten
preserved the signs of both changes on the last accepted step. The final
centered RMS improvement was only 9.8 × 10⁻¹³ and the shifted maximum
improvement only 4.4 × 10⁻¹². At the tighter tolerance the upper branch
accounted for 67.4% and 66.1% of the final length-weighted squared mismatch.
The two panels at the maximum accounted for just 3.3% and 3.5% respectively.

Run these commands from the repository root with the archived joint
correction inputs. Use fresh output directories for each new campaign.

```powershell
python verification/archive/exchange/panel_exchange.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/joint-correction build/panel-exchange-refined --plot docs/figures/archive/panel-exchange.png
python verification/archive/exchange/panel_exchange.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/joint-correction build/upper-panel-exchange --location upper-peak
python verification/archive/exchange/paired_exchange.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/joint-correction build/panel-exchange-refined build/upper-panel-exchange build/paired-exchange-40 --plot docs/figures/archive/paired-exchange.png
```

### Distributed upper-surface corrections

The last accepted paired-exchange states on the two 320 × 320 grids supply
the starting fields. Keep the peak pair (427–428 centered, 423–424 shifted)
and divide each remaining attached upper arc into thirds by length. Exclude
the panel containing stagnation. Each additional patch uses the local speed
mismatch minus its length-weighted mean. The seven disjoint directions
preserve integrated wall flux separately. Their support accounts for 67.39%
and 66.04% of the initial length-weighted squared mismatch.

Each direction has a peak speed cap of 1% of the initial upper peak mismatch.
Fourteen signed C++ solves per grid estimate the edge-speed response.
Replaying the native BL at zero and signed powers of two from 1/256 to 1
found no single-pair step that reduced both predicted norms. The table shows
the positive full-cap pair as a nonzero control. Negative reductions mean an
increase. Each entry comes from a fresh flow and BL solve.

| Correction | Centered peak reduction | Centered RMS reduction | Shifted peak reduction | Shifted RMS reduction |
| --- | ---: | ---: | ---: | ---: |
| Peak pair | 1.556% | −0.00131% | 0.795% | −0.02432% |
| Distributed, RMS priority | 0.150% | 0.783% | 0.0179% | 0.874% |
| Distributed, balanced | 0.830% | 0.783% | 0.864% | 0.858% |
| Balanced scaled to pair RMS speed | 0.272% | 0.316% | 0.237% | 0.277% |

The RMS search makes up to four coordinate sweeps while requiring the
maximum to decrease. The balanced variant then varies just the pair
coefficient to maximize the smaller fractional reduction. The last row
scales that direction to match the pair's length-weighted RMS wall-speed
change, 1.0252 × 10⁻⁵ centered and 1.0019 × 10⁻⁵ shifted. The unscaled
balanced directions use about 3.1 and 3.6 times that budget.

The balanced step moved upper separation from 0.178560c to 0.178875c
centered and from 0.1633011c to 0.1633013c shifted. Both lower endpoints
moved less than 0.000001c. The separation panels stayed fixed, the absolute
lift change stayed below 0.000004 and the wall flux changed by less than
10⁻¹². Tightening the nonlinear and mass tolerances tenfold preserved the
signs of the measured reductions.
[Patch locations, wall speeds and measured reductions](../../../docs/figures/archive/distributed-exchange.png)

Run from the repository root with the paired-exchange outputs above and
a fresh output directory.

```powershell
python verification/archive/exchange/distributed_exchange.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/paired-exchange-40 build/distributed-controls --plot docs/figures/archive/distributed-exchange.png
```

### Smooth branch flux updates

After the balanced patch step, the length-weighted mean of the signed
speed mismatch is 0.0027305 U∞ centered and 0.0026741 U∞ shifted. With the
BL target held fixed, preserving total applied flux preserves that mean.
Its absolute value bounds both RMS and peak mismatch from below. A fresh
flow solve can move the target, so this bound applies only at a fixed state.

For each branch, integrate the mismatch over the attached interior panels,
excluding the stagnation and terminal panels. Spread that integral over the
same arc with a constant profile tapered by a squared sine over the first
and last 10% of arc length. Scale both profiles together so the largest
speed increment is at most 1% of the current peak mismatch. The driver
checks the signed change in integrated wall flux against the C++ result
to 10⁻¹². It also checks that the signed mean agrees with the difference
between the applied and target fluxes divided by density, freestream speed
and perimeter, using the fluid control volume convention.

The first step tests each surface separately and both together. Upper-only
updates reduced all three mismatch measures on both grids. Lower-only
updates reduced RMS and absolute mean but increased the peak by about
0.07% on both. Updating both surfaces reduced the peak by 1.18% centered
and 1.24% shifted. Tenfold tighter nonlinear and mass tolerances preserved
each sign. The following histories use these tighter settings throughout,
starting from the re-solved balanced input.

| Grid | Accepted steps | Peak reduction | RMS reduction | Absolute mean reduction | Final peak / U∞ | Final RMS / U∞ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Centered | 12 | 13.22% | 17.46% | 23.83% | 0.024148 | 0.0041254 |
| Shifted | 3 | 3.01% | 3.24% | 4.49% | 0.025865 | 0.0047100 |

Each trial needs complete displacement data and simultaneous decreases in
peak, RMS and absolute mean mismatch. Try both surfaces, then upper only,
at full, half, quarter and eighth scale. Recompute the directions after each
accepted step. The centered run reached the 12-step limit at full scale.
Its upper and lower endpoints moved from 0.178875c and 0.754137c to
0.176791c and 0.741821c. Panel 427 remained the peak.

The shifted run accepted two full steps and a half step. Upper separation
remained on panel 384 near 0.163301c. Lower separation moved from 0.759349c
to 0.756789c. On step three, the mismatch at panel 385 reached 0.0258654 U∞,
overtaking panel 423 at 0.0258457 U∞. All eight fourth-step trials lowered
RMS and absolute mean but raised the new maximum. All had complete inputs.

Neither grid met the coupling criteria. Peak mismatch must fall to 0.0001 U∞,
absolute lift-coefficient change to 0.00001 and both endpoint movements to
0.001c for three consecutive updates. The last lift changes were 0.0000969
centered and 0.0000528 shifted. These are numerical coupling experiments
on truncated attached profiles. Separated-flow and wake closure remain open.
[Residual, endpoint and lift histories](../../../docs/figures/archive/branch-flux.png)

Run with the distributed campaign above and a fresh output directory.

```powershell
python verification/archive/exchange/branch_flux.py build/msvc/Release/aero-solve.exe build/distributed-controls build/branch-flux-verified --steps 12 --plot docs/figures/archive/branch-flux.png
```

### Local exchanges near upper separation

The starting points are the last accepted smooth updates, number 12 on
the centered grid and number 3 on the shifted grid. At each new step the
driver first tries a full smooth update on both branches. If that fails,
it adds local exchanges on the eight panels immediately upstream of the
last valid upper panel. Seven adjacent pairs span this patch. The two
speeds in each pair have opposite signs and equal integrated magnitude,
so the proposed branch totals are preserved. The combined speed change
on any panel cannot exceed 1% of the current peak mismatch in speed units.

One C++ probe per pair estimates its edge-velocity response. The driver
reuses that response while the same pair remains in the patch. It replays
the native boundary layer at signed one-eighth probe amplitudes around the
proposed smooth field. A linear program minimizes the predicted absolute
peak across the whole contour with a small penalty on the sum of absolute
pair weights. Each pair weight lies between −1 and 1. The smooth fraction
can fall from 1 to 1/8 by successive halvings. A fresh C++ solve must
produce complete displacement input and reduce the peak, RMS and absolute
mean mismatch together.

| Grid | Additional updates | With exchange | Peak reduction | RMS reduction | Absolute mean reduction | Final peak / U∞ | Final RMS / U∞ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Centered | 12 | 10 | 10.06% | 10.37% | 20.55% | 0.021718 | 0.0036978 |
| Shifted | 12 | 11 | 10.94% | 11.72% | 19.08% | 0.023035 | 0.0041578 |

The shifted grid restarted at full scale. The first smooth proposal raised
the peak on panel 385 from 0.025865 to 0.026506. Adding the exchange lowered
the global peak to 0.025523 on panel 423. Over the run the peak also visited
panels 392, 388, 386 and 389 before returning to 385. The centered peak
moved from 427 to 379. The figure follows the initial two competing panels
as well as the global peak, which can move off both.

The last six centered and last three shifted updates used half the smooth
increment. For every accepted exchange the audit removes just the local
term, retaining the same smooth amplitude and integrated branch flux.
All 21 matched controls raised the peak. The applied wall flux agreed to
within 2 × 10⁻¹⁸. Re-solving both ends of the last update at tenfold tighter
nonlinear and mass tolerances preserved all three decreases on both grids.

Six centered full-scale proposals predicted a decrease but raised the
measured maximum. A retrospective check reran the BL on each combined
edge field before comparing with the fresh flow result. Across all 27
local proposals, the largest absolute peak prediction error fell from
3.28 × 10⁻⁴ to 1.21 × 10⁻⁹ in freestream units. This check used the
measured smooth-flow response and cached pair responses. It correctly
identified the sign of the peak change on these cases.

Both runs reached their step limit. Final upper and lower separation
locations were 0.174787c and 0.734352c centered, 0.163298c and 0.745675c
shifted. The final endpoint movements were under 0.001c, but the absolute
lift changes of 0.0000427 and 0.0000454 exceed the 0.00001 limit. Both
peak mismatches exceed 0.0001 U∞. Coupling remains unconverged.
[Mismatch, competing peaks, separation and lift history](../../../docs/figures/archive/local-exchange.png)

The Python campaign uses SciPy for the linear program and Matplotlib for
the figure (the `coupling` and `plots` extras). Use the saved branch-flux
inputs above and fresh output and audit directories.

```powershell
python verification/archive/exchange/local_exchange.py build/msvc/Release/aero-solve.exe build/msvc/Release/aero-verify.exe build/branch-flux-verified build/local-exchange --steps 12 --width 8 --audit build/local-exchange-verified --plot docs/figures/archive/local-exchange.png
```

