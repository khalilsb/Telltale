# Limits for the Mach number in `aero-wing`

Set on 20 December 2026 ([issue #79](https://github.com/khalilsb/Telltale/issues/79)) and committed before the change was run. The
developer set them, and the owner has not reviewed them.

The case file takes a `mach` below 1. The loads then follow linear subsonic theory, the Prandtl–Glauert equation, by Göthert's rule: with
$b=\sqrt{1-M^2}$, the incompressible wing that is solved has its $y$, $z$, twist, camber, thickness and incidence multiplied by $b$, and its
pressures are divided by $b^2$.

| Check | Limit |
|---|---|
| No `mach` in the case: output of `aero-wing` | byte-identical |
| `mach` of 0: every load, against the case without it | identical |
| Middle of a very long flat wing, unswept, at Mach 0.3, 0.5 and 0.7: lift slope, against $2\pi/b$ | within 0.1% |
| The same swept by 30°: against $2\pi\cos\Lambda/\sqrt{1-M^2\cos^2\Lambda}$ | within 0.5% |
| Elliptic wing of aspect ratio 50 at the same Mach numbers: lift slope over its value at Mach 0, against the lifting line, $(A+2)/(bA+2)$ | within 0.5% |
| Elliptic wing of aspect ratio 8: span efficiency, against its value at Mach 0 | within 0.005 |
| A cranked wing with camber, twist and dihedral: loads, against the rule applied outside the program in Python | relative difference below 1e-10 |

The swept check is the one that a wrong transformation cannot pass, because sweep changes under it.

The lifting line is a theory for large aspect ratio, so the ratio is compared and not the slope. A Mach number makes a wing act like a
shorter one, of aspect ratio $bA$. At aspect ratio 20 the lifting line's own error would use up the limit: the lattice is already known to lie 1.2%
below it there, and 4.7% at 8. The limit is therefore set at 50, and aspect ratio 20 is reported without one.

Thickness with a Mach number has no reference in this repository. Its effect on the lift is reported without a limit. So is the
estimate of where the flow reaches the speed of sound, which linear theory gives only roughly.

Boundary layers with a Mach number are refused, because the layers are incompressible.

Every result is reported whether or not it meets its limit, and nothing is tuned to it.
