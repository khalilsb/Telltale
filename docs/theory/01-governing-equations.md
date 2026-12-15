# 1. Governing equations

The outer flow is steady, inviscid and irrotational, so one scalar potential
describes it. Viscous effects enter later through the boundary
([chapter 8](08-coupling.md)).

## Full-potential equation

Irrotational flow allows $\mathbf u=\nabla\phi$. Conservation of mass then gives

$$
\nabla\cdot\left(\rho\,\nabla\phi\right)=0 .
$$

Constant total enthalpy and entropy fix the sound speed and density at every point:

$$
a^2=a_\infty^2+\frac{\gamma-1}{2}\left(U_\infty^2-|\nabla\phi|^2\right),
\qquad
\frac{\rho}{\rho_\infty}=\left(\frac{a^2}{a_\infty^2}\right)^{1/(\gamma-1)} .
$$

With $q=|\nabla\phi|/U_\infty$ this becomes

$$
\frac{\rho}{\rho_\infty}=\left[1+\frac{\gamma-1}{2}M_\infty^2\left(1-q^2\right)\right]^{1/(\gamma-1)} .
$$

The code evaluates it as $\exp[\ln(1+\epsilon)/(\gamma-1)]$, where $\epsilon$ is the
small term in brackets. This keeps full precision as $M_\infty\to0$.

## Where the equation changes type

Linearizing the mass flux about a velocity $\mathbf u$ gives

$$
\frac{\partial(\rho\mathbf u)}{\partial\mathbf u}
=\rho\left(I-\frac{\mathbf u\,\mathbf u^{T}}{a^2}\right).
$$

Its eigenvalues are $\rho$ across the stream and $\rho\,(1-M^2)$ along it. Both are
positive while the flow is subsonic, so the problem is elliptic and has a unique
solution for given boundary data. At $M=1$ the streamwise eigenvalue vanishes. Mass
flux has its maximum there, as the right-hand plot shows.

![Density and mass flux in isentropic flow](../figures/theory/density.png)

The solver rejects any trial velocity at or above sonic speed. Transonic flow needs
an upwinded density and shock treatment, which are not implemented.

## Incompressible limit

As $M_\infty\to0$ the density is constant and the equation becomes Laplace's equation,

$$
\nabla^2\phi=0,
\qquad
C_p=1-\frac{|\nabla\phi|^2}{U_\infty^2} .
$$

**Flow around a body currently uses this limit.** The compressible form is verified
on a square without a body.

## Compressible solver on a square

`solve_square` stores $\phi$ at grid nodes. On the face between nodes $(i,j)$ and
$(i+1,j)$ it uses

$$
u=\frac{\phi_{i+1,j}-\phi_{i,j}}{h},\qquad
v=\frac{\phi_{i,j+1}-\phi_{i,j-1}+\phi_{i+1,j+1}-\phi_{i+1,j-1}}{4h},
$$

evaluates $\rho(u,v)$ there, and balances the four face fluxes against a source $f$:

$$
\frac{F^x_{i+1/2}-F^x_{i-1/2}+F^y_{j+1/2}-F^y_{j-1/2}}{h}=f_{i,j},\qquad F^x=\rho u .
$$

Neighboring cells share each face flux, so mass cancels exactly between them.
A Picard iteration freezes $\rho$, applies four Gauss–Seidel passes, and repeats.

```mermaid
flowchart LR
    A["Current φ"] --> B["Face velocity<br/>and density"]
    B --> C{"Largest residual<br/>below tolerance?"}
    C -- yes --> D["Done"]
    C -- no --> E["Freeze density,<br/>four Gauss–Seidel passes"]
    E --> A
```

The check uses a manufactured solution. Choose
$\phi=x+0.06\sin\pi x\sin\pi y$, compute the source that makes it exact, and
measure the error on successive grids. The observed order is 2.005 at both
$M_\infty=0$ and $M_\infty=0.4$.

## Code and checks

| Part | Location |
|---|---|
| C++ density and square solver | `src/potential.cpp` |
| Python reference closure and Jacobian | `python/aeroflow/potential.py` |
| Order of accuracy | `verification/manufactured/order.py` |
| Independent residual at Mach 0.4 | `verification/manufactured/check_native.py` |
