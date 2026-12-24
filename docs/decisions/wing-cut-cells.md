# A wing on cut cells

**Status: step 1 of 3 done on 23 December 2026** ([issue #40](https://github.com/khalilsb/Telltale/issues/40)).
The method works on a straight wing. An edge that leaves its grid plane, as with sweep or twist, is step 2 and is still open.

The [plan](../implementation_plan.md#the-wing-on-cut-cells) is to solve the potential flow around an aircraft on a grid that cuts the
surface out of its cells, so that a surface mesh is all it needs. A lifting wing makes that hard in one place: the potential
jumps across the wake, and a jump must not reach the edge of a refined region
([the trial of AMReX](refined-grid.md#the-wake-jump)). In two dimensions Telltale takes the jump out of the problem with a
[known vortex sheet](../theory/03-lift.md#a-wake-without-a-jump). This trial does the same for a wing.

## The method

The chord is 1 and the wing lies along the plane $z=0$. The velocity has three parts:

$$
\mathbf u=\mathbf U_\infty+\mathbf u_s+\nabla r .
$$

$\mathbf u_s$ is the flow of a vortex sheet inside the wing and along the wake. It carries the whole jump of the potential, so $r$ has none
and is solved on grids of different size:

$$
\nabla^2r=0,\qquad \frac{\partial r}{\partial n}=-(\mathbf U_\infty+\mathbf u_s)\cdot\mathbf n\ \text{on the wall},\qquad r=0\ \text{far away}.
$$

### The sheet

The jump across the sheet is $C(x)\,\Gamma(y)$. Along the chord $C$ rises from 0 behind the nose to 1 at the trailing edge, with the strength
$C'\propto(1-q^2)^{5/2}$ of the two-dimensional solver, and stays 1 along the wake. Along the span
$\Gamma(y)=\sum_jc_jB_j(y)$, with quadratic splines $B_j$. With $X$ and $Y$ the distances from the point to a place on the sheet and
$R^2=X^2+Y^2+z^2$, the flow is

$$
u=\frac z{4\pi}\iint\frac{C'\,\Gamma}{R^3},\qquad v=\frac z{4\pi}\iint\frac{C\,\Gamma'}{R^3},\qquad
w=\frac1{4\pi}\iint\frac{C'\,\Gamma\,X+C\,\Gamma'\,Y}{R^3} .
$$

$C'$ is taken as straight between 17 points, so over each rectangle these are integrals of $X^mY^n/R^3$ with $m,n\le2$. All have closed forms,
for example

$$
\iint\frac{X^2Y^2}{R^3}=\tfrac13\Bigl[Y^3\ln(X+R)+X^3\ln(Y+R)-XYR+z^3\arctan\frac{XY}{zR}\Bigr]_{\text{corners}} .
$$

Both $C$ and $\Gamma$ have a continuous slope. The vorticity is then continuous and the velocity is finite everywhere. Lattices do not have this:
near the thin trailing edge the wall comes closer to the sheet than any two of their vortex lines are to each other.

### The Kutta condition

Everything is linear in $\mathbf U_\infty$ and in the $c_j$. One solve for the stream along $x$, one for the stream along $z$ and one for each $B_j$
give the wing at every incidence. Around an edge of angle $\tau$ the flow in the plane of the wake has the vertical speed

$$
w=C_1s^{k-1}+C_3s^{3k-1}+C_5s^{5k-1},\qquad k=\frac{\pi}{2\pi-\tau},
$$

at a distance $s$ behind it. Its first part grows without limit at the edge, and the Kutta condition takes it away. $C_1$ is fitted
in every row of cells along the span, and the $c_j$ are the least-squares solution of $C_1=0$ in all rows but the last two at the tip.

```mermaid
flowchart LR
    A["Wing"] --> B["Nested grids<br/>and cut cells"]
    B --> C["Sheet's flow<br/>at every piece<br/>of wall"]
    C --> D["One solve for each<br/>stream and each<br/>spanwise shape"]
    D --> E["C₁ along<br/>the span"]
    E --> F["Circulation:<br/>C₁ = 0"]
    F --> G["Load, pressure,<br/>any incidence"]
```

### The grids

Cells of half a chord fill a box that reaches 16 chords. Each finer level halves them and keeps six cells around the wing, down to 1/32,
1/64 or 1/128 of the chord. The plane $z=0$ lies on a grid plane of every level, as the trailing edge must.

## Step 1: a straight wing

A NACA 0012 wing of aspect ratio 6 with square tips at 4°, against the [3D panel method](../theory/12-wing-strips.md#thickness-in-the-lift)
of `aeroflow.thick_panel` with its wake in the plane of the wing. The limits were committed before the first finite wing was run, and are
**not reviewed by the owner** ([limits](../../verification/wing/cut-cell-wing-limits.md)).

![Load along the span, error against cells per chord, and pressure on the upper side](../figures/wing-cut-cells.png)

| Against the reference | 32 cells per chord | 64 | 128 | Limit at 128 | Met |
|---|---:|---:|---:|---:|---|
| Section, lift from the circulation | −0.17% | −0.10% | −0.06% | 0.3% | yes |
| Wing, lift from the circulation | −0.69% | −0.30% | −0.12% | 0.5% | yes |
| Wing, load inboard of 90% of the semispan, largest | −1.4% | −0.6% | −0.2% | 1% | yes |
| Wing, load at 95% and 98%, largest | −22% | −6.8% | −2.0% | | |
| Wing, first settings: lift | −0.64% | −0.56% | −0.89% | 0.5% | **no** |
| Wing, first settings: load inboard of 90%, largest | −1.3% | −1.1% | −2.2% | 1% | **no** |

**The first settings missed, and the pieces along the span were changed after that.** They were 12 pieces at the sines of even angles. The load
falls to the tip like a square root, and 12 such pieces cannot follow it. Finer cells look closer to the tip, so the flow around the edge
that the pieces could not take away grew from 0.2% to 9%, and it spoiled the fit along the whole span. Now the last piece is as long
as a cell, and each piece further in is 1.6 times longer, up to half a chord. That is 12 to 14 pieces on the two finer grids. So the wing's rows above
are not a blind test. The section's are: its settings never changed.

At 64 cells per chord, the lift changes by these amounts with the numerical choices, against a limit of 0.2% for the first four:

| Change | Lift |
|---|---:|
| Box half as large | −0.04% |
| 1.5 times the pieces along the chord | 0.00% |
| 1.5 times the pieces along the span | +0.04% |
| Leading edge at another place in its cell | +0.04% |
| Last piece at the tip half a cell long | +0.29% |

The last row has no limit of its own. It is as large as the error on that grid, so **the tip is where most of the remaining error comes from**.
At 128 cells the length of the last piece matters less, and the limits are met with all three:

| Last piece at 128 cells per chord | Lift | Load inboard of 90%, largest |
|---|---:|---:|
| Two cells | −0.23% | −0.5% |
| One cell, as in the results above | −0.12% | −0.2% |
| Half a cell | −0.01% | 0.0% |

**Pressure.** The lift from the pressure on the cut cells is 0.5% below that from the circulation at 128 cells (limit 2%). The drag from the pressure is
less good: 0.0051, where the circulation gives an induced drag of 0.0054. At 0°, where it should be 0, it is −0.0014.
In two dimensions such an error came from the nose ([chapter 5](../theory/05-leading-edge.md)). Whether it does here was not looked at.

**Cost.** The grids have 2.5 million cells at 128 cells per chord. The 15 solves took 4 to 8 minutes on 8 processes of a laptop
that was doing other work, and 5.7 GB. Most of that is one solve for each spanwise shape.

All numbers are in [the results table](../../prototypes/amrex-wing/results.csv).

## What this does not show

- **A trailing edge that leaves its grid plane,** from sweep, twist or dihedral. This is the largest known risk, and step 2.
- A wing from a surface mesh, which is step 3, or a body beside the wing.
- Any measurement. The reference is another solution of the same equations.
- A wake along the stream. Here it lies in the plane of the wing. In the panel method that changes the lift by 0.04% at 4°.
- Compressible flow around a body ([#9](https://github.com/khalilsb/Telltale/issues/9)), and boundary layers on the wing.
- Other incidences, aspect ratios or thicknesses. The lift at 0° is 0, but the symmetry of the grid makes sure of that.

## What comes next

By the rule in the limits file, step 2: the same wing with twist, and with sweep.
