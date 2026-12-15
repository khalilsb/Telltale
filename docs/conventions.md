# Numerical conventions

These conventions are part of the solver contract.  A case file may transform
input geometry into them, but numerical kernels do not infer or silently change
them.

## Coordinates and aerodynamic signs

- Solver axes are right-handed Cartesian axes.
- The initial 2D verification plane is `(x, y)`, with freestream in `+x` at
  zero incidence and positive incidence producing positive lift in `+y`.
- Geometry import for the program convention (`+X` aft, `+Y` starboard) will use
  an explicit transform once `+Z` and the simulator force/moment convention are
  confirmed.  That unresolved program convention is not guessed here.
- Two-dimensional force is force per unit span.  Every dimensional result
  records its reference density, speed, length, and moment origin.

## Surface and control-volume normals

- The physical wall normal `n_body` points from solid body into fluid.
- The outward normal of the adjacent fluid control volume at that wall is
  `n_cv = -n_body`.
- The boundary-layer interaction law uses the body-to-fluid normal:

  `rho*u_n_body = d(rho_e*U_e*delta_star)/ds`.

- Therefore the integrated wall flux added to the fluid control-volume
  residual is the negative of the displacement-mass-flow change.

## Potential and mass flux

- Total potential is `Phi`; velocity is `u = grad(Phi)`.
- Positive integrated face flux leaves the control volume whose outward normal
  defines that face contribution.
- One geometric face owns one mass flux.  Adjacent cells consume the same value
  with opposite signs.
- An all-Neumann potential problem requires both compatible net flux and one
  explicit potential reference.  A Dirichlet farfield fixes the additive
  constant.

## Wake states

- The lifting wake is an oriented zero-thickness sheet carrying the jump in
  potential/circulation. Upper potential minus lower potential equals
  clockwise-positive circulation on the downstream cut. The positive-incidence
  Joukowski case verifies positive lift with this sign.
- The viscous wake carries displacement and momentum defect initialized from
  both surface boundary layers.
- For the sharp, thin trailing edge, combine the two positive downstream
  contributions to ρUδ* and ρU²θ before defining a common wake speed.
  The inlet preserves the sum of displacement thicknesses. Coefficients
  use freestream dynamic pressure and reference area per unit span.
- The one-way wake momentum drag estimate already represents an extrapolated
  profile drag. Do not add pressure drag or skin friction to this estimate.
- These states are never combined merely because their geometric paths overlap.

## Compressible closure and admissibility

For a perfect gas with uniform upstream stagnation enthalpy and entropy:

`a^2 = a_inf^2 + (gamma - 1)/2 * (U_inf^2 - |u|^2)`

`rho/rho_inf = (a^2/a_inf^2)^(1/(gamma - 1))`.

Every nonlinear trial state must keep `a^2 > 0`, density positive, and all
boundary-layer thickness/shape variables inside their model domain.  A failed
line search produces a diagnostic failure record rather than clipped physics.

An explicit incompressible mode uses finite `rho_inf` and `U_inf`.  A Mach-zero
table coordinate is an export convention and is not a stationary physical flow
from which coefficients can be normalized.
