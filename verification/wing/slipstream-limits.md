# Limits for the slipstream of a propeller

Agreed with the owner on 21 December 2026 ([issue #81](https://github.com/khalilsb/Telltale/issues/81)) and committed
before any of the code was written. The developer proposed them from trials outside the repository, and the owner approved them.

The work comes in two pieces, each with its own pull request, both in `aero-wing`:

1. A round slipstream of uniform speed, with its edge. The tube lies along the free stream, without swirl or contraction.
2. The propeller: an actuator disc with thrust and torque, or with measured profiles of total pressure rise and swirl. The slipstream
   contracts, and the swirl changes the incidence. Then the comparison with PROWIM.

The boundary layers in the slipstream (higher speed and Reynolds number on the strips behind a propeller) are left for a later issue.

## The model of the edge

Inside the slipstream the onset speed is $U_j$, and outside it is $U$. Write $\psi = U\varphi$ with the local onset speed, so that
$\psi = -p/\rho$ on both sides. Then the two linear conditions at the edge are:

- the pressure is the same on both sides, so $\psi$ is continuous;
- the flow is parallel to the edge on both sides, so $\psi_n/U^2$ is continuous.

That is a dielectric with permittivity $1/U^2$, and one layer of sources on the tube is enough. The wing's vortex lattice is solved in
$g = U\Gamma$, the lift per unit density and span, with $\psi_n = -U^2\alpha$ at its control points. The strengths of the wing's panels
and of the tube's panels are the unknowns of one linear system. With $U_j = U$ the sources vanish, and the lattice is that of today.
Wherever the wing crosses the edge, a strip edge lies on the cut.

Trials before these limits (a flat wing through a tube, semispan 3 radii, chord 1 radius, $(U_j/U)^2 = 1.6$): equal speeds gave the
same lift to 4e-13; a tube 16 spans wide around the wing gave the lift times $(U_j/U)^2$ within 4e-5; a small wing in a round jet gave
the classic corrections of a circular open jet and closed tunnel within 2.0% and 1.1%; the lift added by the slipstream was 23.68% to
23.90% over nine choices of strips, tube panels, chordwise panels and tube length.

## Supported layouts

- Round tubes along the free stream, crossing the wing. Several tubes, if they do not overlap.
- Refused: tubes that overlap or touch, and a tube whose edge crosses the wing within one strip width of a tip.

## Piece 1: the edge of the slipstream

| Check | Limit |
|---|---|
| Cases without a slipstream: output of `aero-wing` | byte-identical |
| Equal speeds inside and outside | lift equal to that without a tube within 1e-12, sources zero |
| A wing deep inside a tube 16 spans wide: lift over $(U_j/U)^2$ times the lift without the tube, minus 1 | below 1e-3 |
| A small wing in the middle of a round jet: correction of the incidence, against $-1/8$ (open jet, $\lambda = 1$) and $+1/8$ (closed tunnel, $\lambda = -1$), finest panels | within 3% |
| A wing through a tube, $D/c = 2$: lift added by the slipstream, with strips, tube panels, chordwise panels and tube length each doubled | spread of at most 1% |
| The same on Lan's case, $D/c = 0.6$ | spread of at most 2% |
| Lan's case against fig. 5.3 of Lan (1974): $\Delta l/\Delta l_{st}$ at $y/R_j$ = 0.14, 0.5, 2.0, 2.67 and 3.5 | within 0.015 absolute |
| The same at $y/R_j$ from 0.85 to 1.45, where the curve falls steeply | reported, no limit |

Here $\lambda = (U_j^2 - U^2)/(U_j^2 + U^2)$.

**Lan's case.** C. E. Lan, *An analytical investigation of wing-jet interaction*, NASA CR, University of Kansas, April 1974
(NTRS 19740013520), section 5.3, case 1, fig. 5.3. A wing of aspect ratio 5.25 with a centred jet, $D/c = 0.6$,
$\mu = V_0/V_s = 0.735$, so $(U_j/U)^2 = 1.851$. There is no rotation, and the jet lies along the free stream. Lan's jet runs from 30 chords ahead
of the wing to 10 behind it. $\Delta l_{st} = 2\pi\alpha(q_s - q_0)c$ is the increment of strip theory. Lan's method and Rethorst's
solution agree in the figure, to about 0.005 to 0.01. The limit allows for that, for the reading of the scan (about 0.003), and for the
planform. That planform is not stated in the pages read, and **a rectangular wing is assumed**, as the owner agreed. The points are read
from the scan and committed, with Lan's definition of $\Delta l$ checked, before the first run against them.

## Piece 2: PROWIM

L. L. M. Veldhuis, *Propeller Wing Aerodynamic Interference*, thesis, TU Delft, 2005, section 5.3.1 and fig. 6.11: section lift on
the free-stream dynamic pressure at 18 rows of taps, propeller on, at 0°, 4° and 8°. The table is in issue #81.

Our wing alone already carries about 7% too much load on the measured semispan wing, for a reason not yet known. There are no span
loads with the propeller off. So the comparison is of the slipstream's effect, not of the absolute section lift (option ii, chosen by the
owner):

- The rows at 40.8% and 53.0% of the semispan lie beside the nacelle, which is not modelled. They are reported, without a limit.
- **Jump across the slipstream:** $J$ = mean section lift of the rows at 31.4%, 34.4% and 37.7%, minus that of the rows at 56.1%,
  59.3% and 62.3%. Measured: 0.162 at 0°, 0.185 at 4°, 0.181 at 8°.
- At 4° and 8° the computed section lift is first scaled by the measured mean of the outboard rows at 74.8% to 91.8%, over the
  computed one. This takes the error of the wing alone out. At 0° the outboard lift is close to zero, so there is no scaling.

| Check | Limit |
|---|---|
| Thrust found from the profiles of total pressure rise, against the stated $T_c = 0.168$ | reported |
| $J$ at 0°, 4° and 8° | within 20% of the measured value |
| Every row, scaled as above | reported, no limit |

The profiles of total pressure rise and swirl (fig. 6.60) were measured at 4° only. Using them at 0° and 8° is an assumption, and the
results will say so. The open circles there are the measurements, and the solid ones a fitted function. Only the measurements are used,
read from the scan and committed before the first run. No swirl recovery factor or other tuned number is used.

Every result is reported whether or not it meets its limit, and nothing is tuned to it.
