# Incompressible cylinder verification

`aero-solve --case verification/cylinder/case.json --out NEW_DIR` solves for
total potential. The checked-in case has unit speed, density and radius,
diameter as the reference length, unit span, and analytic Dirichlet data on
the outer box. Initial potential is uniform flow. The interior field and the
surface velocity are computed. Translation fractions move the cylinder by
the specified fraction of a cell in each direction with the box fixed.

Open lengths on Cartesian faces and wall arcs are taken from circle/grid
intersections. Each shared interior face uses one flux proportional to open
length and the difference between background cell-centre potentials. Cut-cell
unknowns use the same Cartesian spacing, including offsets whose nominal
centres lie inside the solid. Integrated steady mass balance avoids division
by small cut volumes. The implementation rejects a face with two separated
fluid intervals. IC(0)-preconditioned conjugate gradients solve the resulting
symmetric system. The iteration limit applies to linear iterations in this
constant-density case. Both the maximum absolute integrated cell residual
and the absolute net boundary flux use the case tolerances.

At each wall-arc midpoint, a local harmonic quadratic fit uses fluid-side
samples and the prescribed normal speed to recover tangential velocity.
Pressure uses Bernoulli's equation. Arc normals are integrated exactly with
piecewise constant pressure. The comparison uses angle-weighted RMS error
against the unbounded cylinder solution and analytic data at the farfield.
With uniform Dirichlet farfield selected, those errors also include domain
truncation. Forces are per unit span.

## MSVC Release results

The shift is (+0.37, -0.23) cells. All six runs had net mass imbalance below
1e-12. Pressure drag in the centered runs cancels by symmetry to roundoff.

| Cells per axis | Centered Cp RMS | Shifted Cp RMS | Shifted tangential speed RMS | Shifted pressure CD |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 0.75621 | 0.84231 | 0.27024 | +0.04108 |
| 128 | 0.34053 | 0.36170 | 0.10892 | +0.00638 |
| 256 | 0.12209 | 0.11718 | 0.03383 | -0.00265 |

The sweep increases the cap to 1500 iterations for the refined grids.
These values establish refinement and placement trends for a circle.
The remaining errors matter for interpreting small load increments.

## Prescribed transpiration check

`--injection-speed 0.03` prescribes uniform radial injection for verification.
A linear displacement mass defect along the unwrapped circumference produces
that wall flux through the same station-to-face transfer used by the coupling
library. The analytic farfield includes the corresponding logarithmic source
potential. On the shifted 128 grid the outward farfield mass flow is 0.18849556
per unit span, balancing an inward fluid-CV wall flux of equal magnitude.
This exercises the feedback boundary condition with known input. A
pressure-driven BL model will supply physical surface histories in a later stage.
