# 2. Cut-cell discretization

The grid is Cartesian and ignores the body. Where the wall crosses a cell, the
solver keeps only the open part of each face. No body-fitted mesh is needed.

![Cut cells at the nose and the balance of one cell](../figures/theory/cut-cells.png)

## Mass balance of a cell

Integrate $\nabla^2\phi=0$ over the fluid part of a cell. The divergence theorem
leaves a flux through each open face and through the wall:

$$
\sum_{f}a_f\,\frac{\phi_{f}-\phi_P}{d_f}\;-\;\sum_{w}u_{n,w}\,\ell_w=0 .
$$

Here $\phi_P$ is the potential of the cell, $\phi_f$ that of the neighbor across
face $f$, $a_f$ the open length of the face and $d_f$ the distance between cell centers.
Wall piece $w$ has length $\ell_w$ and blows fluid outward at speed $u_{n,w}$. The
wall term is negative because fluid entering through the wall counts against the
outward flux. With $g_f=a_f/d_f$,

$$
\Big(\sum_f g_f\Big)\phi_P-\sum_f g_f\,\phi_f=-\sum_w u_{n,w}\,\ell_w .
$$

Three choices follow from this form:

- **Conservation.** A face has one $g_f$, shared by both cells with opposite sign.
  Summing all cells leaves only the outer boundary and the wall.
- **Small cells are harmless.** The equation uses integrated flux and never divides
  by the cut-cell volume. A cell with every face closed receives an identity row.
- **Solid walls need no extra equation.** With $u_n=0$ the wall simply closes part of a face.

Each cell unknown sits at the center of the full Cartesian cell, even where that
point lies inside the body. This simplifies the geometry. It also leaves the largest
field errors next to the wall.

If the body splits one face into two open pieces, the solver stops and asks for a
finer or shifted grid.

## Open lengths

A grid line crosses the airfoil polygon at zero or two points. These bound the solid
interval $[s_0,s_1]$ on that line. For a face on $[a,b]$,

$$
a_f=(b-a)-\max\left(0,\ \min(s_1,b)-\max(s_0,a)\right).
$$

The cylinder uses exact circle intersections. The airfoil also needs a grid line along
its chord, to keep upper and lower cells apart at the thin trailing edge. If the body
position does not already provide that line, the grid inserts one.

## Outer boundary

Boundary potentials $\phi_b$ are known. They connect to the first cell center over half
a cell, so the coefficient is $2\Delta y/\Delta x$ on a vertical side. The exact
Joukowski or cylinder flow can supply $\phi_b$. The alternative is a uniform stream
with the leading circulation term, which shows the effect of the finite box.

## Two cell sizes

The cells can be halved in a rectangle around the airfoil. The large cells at its edge then use
the sum of the small fluxes, so no mass is lost. The wake needs extra care there, which is the
subject of [chapter 3](03-lift.md#refined-region).

## Linear solver

The matrix is symmetric and positive definite. Conjugate gradients solve it,
preconditioned by an incomplete Cholesky factorization without fill:

$$
p_k=D_k-\frac{g_{W,k}^2}{p_{k-1}}-\frac{g_{S,k}^2}{p_{k-n_x}} .
$$

$D_k$ is the diagonal and $p_k$ the factored pivot. Iteration stops when the largest
cell residual and the net mass imbalance are both below their tolerances. The two
tests are separate, because many small residuals of one sign can add up to a real
imbalance.

## How accurate is it?

The cylinder has an exact solution, $u_t=-2U_\infty\sin(\vartheta-\alpha)$, where
$\vartheta$ is the polar angle. Surface pressure error falls with order 1.3 to 1.4
on centered and shifted grids.

![Cylinder pressure on three grids](../figures/cylinder-pressure.png)

The mesh around the airfoil at 320 × 320 cells:

![Cartesian mesh and cut cells around the airfoil](../figures/airfoil-mesh.png)

## Code and checks

| Part | Location |
|---|---|
| Matrix rows and conjugate gradients | `src/cut_graph.cpp` |
| Circle intersections and the cylinder case | `src/cylinder.cpp` |
| Airfoil polygon intersections and chord line | `src/airfoil.cpp` (`grid`, `intersect_line`, `open_length`) |
| Sections turned about the trailing edge | `src/airfoil.cpp` (`solve_airfoil`, `point_section`, `SightLine`) |
| Refinement and placement sweep | `verification/cylinder/sweep.py` |
| Wall-flux ownership by cell | `python/aeroflow/airfoil.py` (`check_ownership`) |
