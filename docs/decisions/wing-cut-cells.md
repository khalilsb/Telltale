# A wing on cut cells

**Status: all three steps done on 24 December 2026** ([issue #40](https://github.com/khalilsb/Telltale/issues/40)).
The method works on a straight wing, and on a wing with sweep, twist and dihedral whose trailing edge is a straight line, from formulas or from a surface mesh. A bent trailing edge and camber are still open. It is a trial, and not part of the programs.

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
are not a blind test. The section does not use these pieces, and its settings did not change, apart from one early run with a smaller box, given below.

The reference is a limit taken from three grids. Its lift is 0.12% above that on its own finest grid, and its
load inboard of 90% up to 0.18%. So differences of 0.1% in the lift, or 0.2% in the load, say little.

At 64 cells per chord, the lift changes by these amounts with the numerical choices, against a limit of 0.2% each:

| Change | Lift |
|---|---:|
| Box half as large | −0.04% |
| 1.5 times the pieces along the chord | 0.00% |
| 1.5 times the pieces along the span, with the last one unchanged | +0.04% |
| Leading edge at two other places in its cell | +0.04%, +0.02% |

The section feels the box more. With a box half as large it is 0.21% low at 128 cells per chord, where the table above has 0.06%.

**The last piece at the tip matters more than all of these, and shorter is not better.** Its length has a window, from about half a cell to two cells:

| Length of the last piece, in cells | Lift, 64 cells per chord | Load inboard of 90%, largest | Load at 98% | Lift, 128 cells per chord |
|---:|---:|---:|---:|---:|
| 4 | −1.9% | −6.3% | −48% | |
| 2 | −0.53% | −0.9% | −9.6% | −0.23% |
| **1, as used** | −0.30% | −0.6% | −6.8% | −0.12% |
| 0.5 | −0.01% | +0.1% | +2.9% | −0.01% |
| 0.35 | +0.60% | +1.2% | +18% | |
| 0.25 | −0.05% | +1.0% | +19% | |
| 0.125 | −0.44% | +2.0% | +61% | |

Longer pieces cannot follow the load. Shorter ones give far too much load at the tip, and what is left of the flow around the edge does not show it. The likely
reason is that the last two rows of cells are left out of the fit, so nothing holds a piece that short. The
error in the lift changes sign twice below one cell, so neither the −0.01% nor the −0.05% is a better answer. One cell was chosen before these runs, and the program now refuses less than half a cell.
At 128 cells per chord the limits are met from half a cell to two cells. A tip that needs no such choice is still to be found.

**Pressure.** The lift from the pressure on the cut cells is 0.5% below that from the circulation at 128 cells (limit 2%). **The drag from the
pressure could not be used** with the fit of that time:

| Drag coefficient | 32 cells per chord | 64 | 128 | Expected |
|---|---:|---:|---:|---:|
| At 0° | −0.0241 | −0.0155 | −0.0014 | 0 |
| At 4° | −0.0099 | −0.0055 | 0.0051 | 0.0054, the induced drag from the circulation |

At 128 cells the value at 4° looks close, but part of that is cancellation: from 0° to 4° the drag rises by 0.0064, 18% more than the induced drag.
In two dimensions such an error came from the nose ([chapter 5](../theory/05-leading-edge.md)). It was looked into [later](#why-the-pressure-at-the-nose-is-wrong), and [most of it is gone](#a-better-fit-at-the-nose).

**Cost.** The grids have 2.5 million cells at 128 cells per chord. The 15 solves took 6 minutes in the stored run, and 4 to 8 in others, on 8 processes
of a laptop that was doing other work. They used 5.4 GB. Most of that is one solve for each spanwise shape.

All numbers are in [the results table](../../prototypes/amrex-wing/results.csv).

## Step 2: sweep, twist and dihedral

The sharp edge must lie on a grid plane, and with twist or dihedral it climbs along the span. Straight lines join the root section to the tip section,
as on a real wing, so the edge is a straight line $x=1+t\,y$, $z=s\,y$ on each half.

### The slanted grid

The grid climbs with the edge. Its height is $Z=z-s\,y$, so the edge and the wake lie in the plane $Z=0$ on every level. The grid is
sheared, not turned, so $y=0$ stays a grid plane and volumes do not change. In these coordinates

$$
\nabla^2r=\frac{\partial^2r}{\partial x^2}+\frac{\partial^2r}{\partial y^2}+(1+s^2)\frac{\partial^2r}{\partial Z^2}
-2s\,\frac{\partial^2r}{\partial y\,\partial Z} .
$$

AMReX solves the first three terms. The last one is kept as a flux through the faces, $-s\,\partial r/\partial Z$ across $y$ and $-s\,\partial r/\partial y$ across $Z$,
taken from the pass before, and the solve is repeated until the potential changes by less than $10^{-6}$. Each pass gains about a factor $s$, which is 0.1 on the wing with all three angles.
A steeper edge needs more passes, about 17 for 30° of dihedral, and the program stops with an error if 30 are not enough. The flux at the wall stays the
known one, because $\mathbf u\cdot\mathbf n$ in space is the flux through the wall in the slanted grid too. Mass balances as before.

```mermaid
flowchart LR
    A["Root and tip<br/>section"] --> B["Line of the<br/>trailing edge"]
    B --> C["Grid slanted<br/>along it"]
    C --> D["Solve for r"]
    D --> E["Cross terms<br/>from r"]
    E -->|repeat, up to 10 passes| D
    D --> F["Kutta condition<br/>across the edge"]
```

### The sheet and the edge

Each half of the sheet lies in the plane of its edge and wake. A point of it is $a\,\mathbf e_a+b\,\mathbf e_b$ with $\mathbf e_a=(1,0,0)$ and $\mathbf e_b=(t,1,s)$,
its jump is $C(a)\,\Gamma(b)$, and with $\mathbf R$ from the point in the flow to the sheet

$$
\mathbf u_s=\frac1{4\pi}\iint\frac{C\,\Gamma'\,\mathbf e_a\times\mathbf R-C'\,\Gamma\,\mathbf e_b\times\mathbf R}{R^3}\,da\,db .
$$

These are integrals of $X^mY^n/R^3$ with $R^2=X^2+2tXY+(1+t^2+s^2)Y^2+d^2$ over rectangles. They still have closed forms, which follow from each other by integration by parts.

A turned section leaves the plane $Z=0$ ahead of the edge. The sheet then starts further back, where it is still well inside the wing: at 43% of the chord with 4° of twist.
The Kutta condition is applied across the edge: distances are measured square to it, $\tau$ is the angle of the corner seen along it, and the fitted speed is the one square to the bisector
of the corner, because the stream leaves along the bisector and not along the grid.

### Result

The straight wing's section, chord, aspect ratio and incidence, with 20° of sweep, with a tip turned nose down by 4°, and with both and 5° of dihedral. In the last case
the edge climbs by 40 of the finest cells. The limits were committed before the program could solve such a wing, and are **not reviewed by the owner**
([limits](../../verification/wing/cut-cell-wing-sweep-limits.md)). Loads are compared over the largest load of the wing, because the twisted tip carries little.

![The slanted grid, load along the span, and error against cells per chord](../figures/wing-cut-cells-sweep.png)

The sheet was set as on the straight wing first:

| Against the reference | 32 cells per chord | 64 | 128 | Limit at 128 | Met |
|---|---:|---:|---:|---:|---|
| Swept: lift | −0.64% | −0.29% | −0.13% | 0.5% | yes |
| Twisted: lift | −0.35% | −0.12% | −0.12% | 0.5% | yes |
| All three: lift | −0.76% | −0.34% | −0.16% | 0.5% | yes |
| Swept: load inboard of 90%, largest | −0.65% | +0.71% | +0.61% | 1% | yes |
| Twisted: load inboard of 90%, largest | −0.83% | −0.76% | −0.62% | 1% | yes |
| All three: load inboard of 90%, largest | −1.62% | −1.39% | −1.21% | 1% | **no** |
| Swept: the same without the root | −0.65% | −0.44% | −0.40% | | |
| Twisted: the same without the root | −0.27% | +0.19% | +0.19% | | |
| All three: the same without the root | −0.55% | −0.36% | −0.22% | | |
| Swept: lift from the pressure against the circulation | −0.83% | +1.23% | −0.11% | 2% | yes |
| Twisted: lift from the pressure against the circulation | −2.12% | +0.07% | −0.54% | 2% | yes |
| All three: lift from the pressure against the circulation | −1.16% | +0.94% | +0.10% | 2% | yes |

**One limit was missed:** the load at the root of the wing with all three. It hardly fell on the finer grid, so the grid was not the cause.

**The cause was the sheet at the root.** The spline that carries the load along the span is its own mirror image, so it has no slope at $y=0$. On a straight wing that is right, but sweep and twist bend the load there. With pieces
half a chord long the spline rounds that bend off. At 64 cells per chord the load at the root of the wing with all three depends on their length like this, while the lift stays the same to 0.01%:

| Longest piece of the sheet, in chords | 1/2, as used | 1/4 | 1/8 | 1/16 |
|---|---:|---:|---:|---:|
| Load at the root | −1.39% | −0.88% | −0.58% | −0.38% |

Only the root needs short pieces. In the second setting the first piece is 1/16 chord long, and the next ones grow by the factor 1.6 up to half a chord, as they do at the tip. That takes three more solves. It was written into the limits file before its runs at 128 cells:

| Second setting, against the reference | 64 cells per chord | 128 | Limit at 128 | Met |
|---|---:|---:|---:|---|
| Swept: lift | −0.29% | −0.13% | 0.5% | yes |
| Twisted: lift | −0.12% | −0.12% | 0.5% | yes |
| All three: lift | −0.33% | −0.15% | 0.5% | yes |
| Swept: load inboard of 90%, largest | −0.29% | −0.11% | 1% | yes |
| Twisted: load inboard of 90%, largest | −0.16% | −0.13% | 1% | yes |
| All three: load inboard of 90%, largest | −0.41% | −0.35% | 1% | yes |
| Swept: lift from the pressure against the circulation | +1.22% | −0.11% | 2% | yes |
| Twisted: lift from the pressure against the circulation | +0.07% | −0.54% | 2% | yes |
| All three: lift from the pressure against the circulation | +0.94% | +0.10% | 2% | yes |

**With this one setting all the limits are met, so sweep, twist and dihedral work for a straight trailing edge.** The straight wing of step 1 is 0.17% off in lift and
0.15% in load by the same reference. The swept and the twisted wing are as good as that. The wing with all three is as good in lift, but its load at the root is
0.35% off. The figure shows the loads of the second setting. Its lifts are those of the first, which has three grids.

Small changes that should not matter, made with the second setting and compared with its own runs. The first setting gives the same to 0.003%:

| Change, at 64 cells per chord | Lift | Limit |
|---|---:|---:|
| Twisted: grid turned by 2° about the span | −0.06% | 0.2% |
| All three: grid turned by 2° | +0.06% | 0.2% |
| Swept: leading edge at another place in its cell | 0.00% | 0.2% |
| All three: leading edge at another place in its cell | 0.00% | 0.2% |
| All three: two more passes of the cross terms | 0.00% | 0.2% |

The last row only shows that the passes had converged: the extra ones found nothing left to do.

**The slanted grid by itself** was checked with dipoles inside the wing, whose flow is known exactly. At 64 cells per chord the potential around the wing is off by 0.63% on the straight grid,
0.55% on the slanted one, and 4.02% on the slanted one without the cross terms. The two grids hold different wings, the straight one and the one with all three.
The speed on the wall is much less exact than the potential. It should be 0 there, and what is left is 13.5% of the dipoles' own speed on the straight grid and 18.0% on the slanted one.
The dipoles sit about four cells under the surface, so their flow changes over a few cells there. That is harder than the flow around a wing, but it shows that the speed on the wall, and with it the pressure, is the weak part of the method, with or without the slant.

**The reference** is the 3D panel method extended to such wings (`aeroflow.thick_panel.lofted_wing`), with its wake where the trial has it. It is another solution of the same equations, and it took three attempts.
A review found that its first version lost the part of the stream along the climbing strips, an error that grows with dihedral: 0.7% of the load at 5°, and 30% at 30°. The first version had
hidden the missed limit above: against it the root was only 0.78% off. The second attempt refined the chord and the span separately and failed its own check. The third solves all nine grids of 24, 48 and 96 panels by 24, 48 and 96 strips, and takes the limit both ways.
From three of the grids it predicts a tenth one, with 192 strips:

| Reference | Lift: predicted against found, 48 × 192 | Uncertainty, lift | Uncertainty, load inboard of 90% | Trial at 128 cells against the finest grid 96 × 96, lift |
|---|---:|---:|---:|---:|
| Swept | 0.01% | 0.04% | 0.07% | +0.12% |
| Twisted | 0.00% | 0.09% | 0.06% | −0.23% |
| All three | 0.04% | 0.10% | 0.08% | −0.26% |

In the middle of a very long wing its load is 0.61% below that of an endless one with 20° of sweep, 0.64% with 15° of dihedral and
0.66% without either. So the angles add no error of their own there. No limit is met or missed because of the reference's uncertainty.

**The drag from the pressure could not be used** before [the better fit](#a-better-fit-at-the-nose). At 128 cells per chord the coefficient is 0.0038, 0.0009, 0.0010, in the order above. A few pieces of wall at a swept nose are so small that their neighbours do not determine the speed by a quadratic fit.
A plane is fitted there, on 151 pieces in all the runs together. This was changed after the runs at 64 cells: before it, the lift from the pressure of the wing with all three was 3.1% off there.

**Cost.** At most 3.4 million cells and 8.5 GB at 128 cells per chord. One wing took 3 to 4 minutes alone on 8 processes, and about 8 minutes beside other work. Step 1 had wasted most of its
time: AMReX could not make its grids coarser around a thin wing, and iterated on the whole far field instead. It now gets two coarser grids without the wing in them. The twisted wing at 32 cells per chord took 19 s
with them and about 210 s without, with the same lift to 1 part in 100,000.

All numbers are in [the results table](../../prototypes/amrex-wing/sweep-results.csv).

## Step 3: a wing from a surface mesh

The program no longer needs formulas for the wing. It reads triangles, and everything else follows from them ([how to prepare a mesh](../guide/surface-mesh.md)).

```mermaid
flowchart LR
    A["STL file"] --> B["Check for<br/>faults"]
    B --> C["Sharp edge:<br/>slant of the grid"]
    B --> D["Sections: chord,<br/>corner angle"]
    C --> E["Kutta condition"]
    D --> E
    D --> F["Where the sheet<br/>fits inside"]
    B --> G["Distance to<br/>the triangles"]
    G --> H["Cut cells"]
```

### From triangles to the flow

- **Inside or outside.** AMReX asks for a number at each grid point that is positive in the wing and changes sign on its surface. This is the distance to the nearest triangle. With $\mathbf q$ the nearest place on
  the surface, its sign is that of $-(\mathbf p-\mathbf q)\cdot\mathbf N$. On a side or a corner of the triangles $\mathbf N$ is the mean of the normals that meet there, weighted by their angles, which gives the right
  side even at a sharp edge (Baerentzen and Aanaes, *IEEE Transactions on Visualization and Computer Graphics* 11, 2005). More than a hundredth of a chord away from the wing only the sign is given, because AMReX asks at millions of points there.
- **The slant.** The mesh is moved so that the root's trailing edge is at $x=1$, $z=0$, scaled to a root chord of 1, and its height is replaced by $Z=z-s\,y$. Flat triangles stay flat, so nothing is lost. The trailing edge must be
  straight within $10^{-4}$ chords, and each section is then moved so that its tail lies on the line exactly.
- **The corner.** The slope of each side at the tail is the limit of $h/d$ for $d\to0$, with $h$ the height over the chord line at the distance $d$ ahead of the edge. A parabola through the edge is fitted to the heights over the last 5% of the chord, or a line to the nearest point where there are fewer than three. The last triangle alone would
  depend on how the mesh is cut, and on the digits of the file.
- **The sheet.** In every section it must stay within 0.7 of the half thickness $t$ from the middle, and end no nearer to the nose than where $t$ is twice the distance from the nose. For a parabolic nose that is its focus, where the sheet of the formula wing
  starts. A nose of few flat pieces may have no such place, so the focus $t^2/4x$ from the half thickness at $x=0.05$ chords is a second bound. Less than $10^{-4}$ chords of excess is let pass, because next to the edge a section is no thicker than that. The shortest such length along the span is used everywhere, because $C(x)$ is the same at all $y$. A tapered wing therefore has a shorter sheet.

The grid, the sheet, the Kutta condition and the solver are those of step 2, with its second setting.

### Result of step 3

Two questions were asked, with limits committed before any code that reads a mesh. They are **not reviewed by the owner** ([limits](../../verification/wing/cut-cell-wing-mesh-limits.md)). Every mesh was written to a binary STL file and read back.

![A wing as triangles, load along the span, and the effect of the mesh](../figures/wing-cut-cells-mesh.png)

**Does the mesh give the same wing as the formula?** Both were run with the same settings:

| Mesh against formula | Lift | Load inboard of 90%, largest | Lift from the pressure | Limits | Met |
|---|---:|---:|---:|---:|---|
| Straight, 64 cells per chord | −0.003% | −0.003% | −0.02% | 0.1%, 0.1%, 0.5% | yes |
| Swept, twisted, with dihedral, 64 cells | −0.006% | −0.006% | 0.00% | 0.1%, 0.1%, 0.5% | yes |
| The same, 128 cells | −0.004% | −0.005% | −0.01% | 0.1%, 0.1%, 0.5% | yes |
| The same from an irregular mesh, 64 cells | −0.007% | −0.007% | +0.06% | 0.2%, 0.2% | yes |
| The same from 48 panels along each side of the chord instead of 96 | −0.020% | −0.018% | −0.03% | | |
| The same from 24 panels | −0.071% | −0.079% | −0.16% | | |

The difference falls three to four times when the panels are halved. Flat triangles on a curved surface give four, until what else differs, such as where the sheet starts, is as large.

**Does it work on a wing that the program has no formula for?** This one is like the wing of a regional turboprop, without its camber and its kink: aspect ratio 11, tip chord half the root chord, 18% thick at the root and 13% at
the tip, 3° of sweep, 3° of washout and 3° of dihedral. It is compared with the panel method at 4°:

| Turboprop-like wing against the reference | 32 cells per chord | 64 | 128 | Limit at 128 | Met |
|---|---:|---:|---:|---:|---|
| Lift | −0.39% | −0.08% | +0.01% | 0.5% | yes |
| Load inboard of 90%, largest (at the root) | −0.50% | −0.25% | −0.17% | 1% | yes |
| Load at 95% and 98%, largest | −1.58% | −0.39% | −0.08% | | |
| Lift from the pressure against the circulation | −0.41% | −0.08% | −0.57% | 2% | yes |
| Drag coefficient from the pressure | −0.0402 | −0.0107 | 0.0027 | | |

**No setting was changed after the first run.** A review then found mistakes in the reading of meshes, none of which touched these wings, and one correction moves the start of the sheet a little, so all twelve runs were made again. The first ones are in the [limits file](../../verification/wing/cut-cell-wing-mesh-limits.md#the-first-run): at 128 cells no value differs by more than 0.014%. Taper and a thickness that changes along the span were new to the method. The reference is the panel method with nine grids and the rule of step 2. It predicts a tenth grid within 0.006% in lift, and its uncertainty is
0.05% in lift and 0.04% in load. The lift at 128 cells is closer than that, so the 0.01% only says that the error is too small to be seen.

**One limit was missed.** The largest mass imbalance of a cell is $1.3\times10^{-8}$ against $10^{-8}$, in one of the twelve runs, the one with the mesh of 48 panels. The cause is where the solver stops and not the mesh: with a tolerance ten times smaller the same case has $1.1\times10^{-9}$, and its lift changes by 1 part in a million. All other runs are below $2.4\times10^{-9}$.

**What the mesh costs.** Building the cut cells from 15,550 triangles took 22 to 31 s at 128 cells per chord against 6 to 7 s with formulas, and the whole run 3 to 7 minutes on 8 processes beside other work, with 8.6 GB.

The distance and the side of a point were checked against every triangle in turn and against the solid angle of the whole surface, at 1500 points on each of the six meshes: no wrong side, and distances equal to rounding. With formulas the program prints the same numbers
as that of step 2, digit for digit.

**Faults.** Each fault that [issue #82](https://github.com/khalilsb/Telltale/issues/82) lists was made in a good mesh, and the check found and named it: a hole, an overlap, a flipped normal, a tiny panel, a stretched panel and a missing trailing edge. It reports
none in the six meshes above.

All numbers are in [the results table](../../prototypes/amrex-wing/mesh-results.csv).

## The flow around the wing

The solve gives the flow everywhere, and the steps above only used it on the wall. The program now also gives the velocity at any point and follows streamlines, and [`aero flow`](../guide/flow.md) shows them.

![A slice, the wake one chord behind, and streamlines of the turboprop-like wing](../figures/wing-cut-cells-flow.png)

At a point $\mathbf p$ in the air

$$
\mathbf u(\mathbf p)=\mathbf U_\infty+\mathbf u_s(\mathbf p)+\frac{\sum_iw_i\,(\nabla r)_i}{\sum_iw_i},\qquad c_p=1-\frac{|\mathbf u|^2}{U_\infty^2} .
$$

- **The sheet's part** comes from the closed forms, at the point itself.
- **The solved part** is mixed from the eight cells around the point, on the finest grid that has all eight, with the weights $w_i$ of linear interpolation. Cells inside the wing are left out, and so are cells across the thin rear half of it. The grid is slanted,
  so its derivatives are turned back first: $r_z=r_Z$ and $r_y=r_Y-s\,r_Z$ for the slant $Z=z-s\,y$.
- **Streamlines** solve $d\mathbf p/d\ell=\mathbf u/|\mathbf u|$ with fourth-order Runge-Kutta steps of half a cell. Next to the wall the interpolated velocity is not quite along it, so a step that would enter the wing goes along the wall instead.

### Is it the velocity of the solution?

These checks do not ask again whether the solution is right. Their limits were committed before the code, and are **not reviewed by the owner** ([limits](../../verification/wing/cut-cell-wing-field-limits.md)). The wing is the turboprop-like one of step 3, at 4°.
For the known flow, dipoles inside the wing replace the wind, so the velocity is known exactly.

| Check | 64 cells per chord | 128 | Limit at 128 | Met |
|---|---:|---:|---:|---|
| Known flow, 2 cells or more from the wall: error, root mean square | 3.2% | 1.14% | 5%, and less than at 64 | yes |
| Known flow, 0.1 chords or more from the wall | 1.47% | 1.06% | 1%, and less than at 64 | **no** |
| Known flow, closer than 2 cells | 9.7% | 2.6% | | |
| Velocity around a loop 0.25 chords outside a section, against the sheet's circulation, largest of four | 0.013% | 0.003% | 0.5% | yes |
| Streamlines that end at the wing, of 170 | 0 | 0 | 0 | yes |
| Streamlines led along the wall for some steps | 12 | 2 | | |
| Change of the velocity from 64 to 128 cells, over the flight speed | | 0.035% | 1% | yes |

**One limit was missed,** 1.06% against 1%, and nothing was changed for it. About 95% of the squared error is in the plane at 50% of the span, in which one of the dipoles lies, and there 98% of it comes from cells 2 to 4 times larger than those at the wall.
The velocity around the wing in the wind changes by only 0.035% between the grids, with a largest single change of 2.6%.

In a first try with 32 cells, 14 of the 170 streamlines stopped at the wall. The steps along the wall were added for that, before any run that was scored.

With and without the new output the program prints the same results, digit for digit.

### The pressure at the nose

This is how the trouble was found, with the fit that the program had then. [The new fit](#a-better-fit-at-the-nose) removes most of it.

Drawing the pressure on the whole wing showed something that the lift had hidden. Inboard of 90% of the span the pressure coefficient at 64 and 128 cells differs by

| Part of the chord | Largest difference |
|---|---:|
| 10% to 95% | 0.03 |
| 5% to 10% | 0.2 |
| 2% to 5% | 0.3 |
| 1% to 2% | 0.5 |
| First 1% | 1.5 |

These were read at 30 places along the span. Over every row of cells, but for the first three at the root, the largest change is 4.0, at 85% of the semispan.

The speed on the wall comes from a fit to the cells around each piece of wall, and the fit leaves out cells on the other side of the chord line. The thin tail needs that. At the nose it takes away some of the cells, so it was the first suspect. Lifting the rule did not help. With it
only on the rear half of the chord, at 64 cells, the differences at the nose stay as large, and the lift from the pressure moves from 0.1% to 2.2% below that from the circulation. The drag from the pressure depends on the same speeds.

All scores of the flow are in [the results table](../../prototypes/amrex-wing/flow-results.csv).

### Why the pressure at the nose is wrong

**The error comes from the way the speed is read out of the solution, not from the solution,** for two reasons:

1. **A singularity just inside the nose.** The speed comes from a quadratic polynomial through the cells within two cells of the wall. The flow around a nose of radius $R$ behaves like $\sqrt{\zeta-\zeta_f}$ around a point $\zeta_f$ that lies $R/2$ inside it. On this wing that is 0.3 cells
   at the tip with 64 cells per chord and 2.3 cells at the root with 128. No polynomial can follow such a flow across several cells. The 2D solver had the same problem ([chapter 5](../theory/05-leading-edge.md)).
2. **Flat pieces of wall.** In each cell the wall is one flat piece. Its middle lies about $h^2/8R$ inside the round nose for a piece of length $h$, the size of a cell, and up to twice as deep where the piece crosses its cell diagonally. There the continued flow is faster than on the wall by about

$$
\frac{\delta u}{u}\approx\frac1R\cdot\frac{h^2}{8R}=\frac{h^2}{8R^2} ,
$$

   which is 12% for a nose with a radius of one cell and 3% for two.

![The nose in cells, the speed on the wall, and its error against the distance of the singularity](../figures/wing-nose-pressure.png)

**How this was tested.** The program writes out what its fits are made from (`nose=`), and `nose.py` repeats them for the old fit (`fit=0`). It does so for NACA 0012 and 0018 sections, for which the flow is known exactly, with one thing changed at a time. The error is that of the speed on the first 10% of the chord:

| What the fit uses | NACA 0012, 64 cells | 128 cells | NACA 0018, 64 cells | 128 cells |
|---|---:|---:|---:|---:|
| As in the program then | 14.0%, 14.8% | 7.2%, 5.2% | 11.3%, 5.3% | 3.2%, 3.1% |
| The exact flow in the cells | 13.8%, 14.2% | 6.9%, 5.0% | 11.2%, 5.3% | 3.0%, 3.1% |
| Square-root coordinates | 3.2%, 7.0% | 1.0%, 2.8% | 0.9%, 2.4% | 0.2%, 0.6% |
| Square-root coordinates, at the real wall | 1.3%, 1.4% | 1.6%, 1.2% | 1.0%, 0.8% | 0.4%, 0.4% |

In each pair the first number is for the stream along the chord and the second for the stream across it, both without circulation. Every flow around the nose is a sum of the two.

- **Exact values in the cells change almost nothing** (0.95 to 1.00 of the error). So a better solution on the same grid does not help this fit. A finer grid does, as the table shows. With the fit corrected, the solution is most of what is left for NACA 0012: exact values bring 1.2% to 1.6% down to 0.2% to 0.5% in three of its four cases.
- **The coordinates.** With the square root of the distance from $\zeta_f$, the round wall becomes straight and the flow smooth:

$$
\omega=\sqrt{-\frac{\zeta-\zeta_f}{e\,h}},\qquad r\approx\text{quadratic in }\ \mathrm{Re}\,\omega,\ \mathrm{Im}\,\omega,\ y ,
$$

   with $\zeta=x+iz$ in the plane of the section and $e$ the direction into the wing. Same cells, same weights.
- **The place alone does not help.** With the program's polynomial at the real wall the error is 5% to 19%, 3% for the finest case, about as before.

**On the turboprop-like wing** the change of the pressure coefficient from 64 to 128 cells, over the first 10% of the chord and inboard of 90% of the semispan, falls from 0.23 to 0.055 (root mean square) with square-root coordinates. In the first 1% of the chord 0.12 of change is left, and the largest is 0.70. There is no exact flow for this wing, so a smaller change between two grids does not prove the value right.

The limits were committed before the runs and are **not reviewed by the owner** ([limits](../../verification/wing/nose-pressure-limits.md)). The first suspect missed several of its own: across the chord, the singularity explains only part of the error. The second reason was added after that, with its limits
written before its test. Together they leave 9% to 23% of the error, within the limit of 33% in all eight cases. One of eight checks with exact values was missed, 0.22 against 0.2. A mistake in the first exact values is described in the limits file.

All numbers are in [the results table](../../prototypes/amrex-wing/nose-results.csv).

### A better fit at the nose

The program now reads the speed at the nose in the way that the test above found:

- **Square-root coordinates.** $r$ is a quadratic in $\mathrm{Re}\,\omega$, $\mathrm{Im}\,\omega$ and $y$ instead of $x$, $y$ and $z$. The focus $\zeta_f$ comes from the formula of the wing, or from its mesh: near the nose of each section the points are fitted by a rounded
  tip, $x=x_0+w^2/2R+c\,|w|^3$, with $w$ across the axis of the nose, and $\zeta_f$ lies $R/2$ behind the tip on that axis. The focus moves along the span with the wing, and the slopes of the coordinates include that.
  The square root jumps across a line that starts at the focus. For a piece of wall above the chord line it runs down from there, and else up, away from the cells of the fit.
- **The real wall.** The speed, and the condition that no air crosses the wall, are taken where the normal of the flat piece meets the real wall.
- **Only at the nose.** With $u_\mathrm{old}$ from the quadratic in space and $s$ the part of the chord,

$$
u=S\,u_\mathrm{new}+(1-S)\,u_\mathrm{old},\qquad S=1-q^2(3-2q),\qquad q=\min\left(1,\max\left(0,\frac{s-0.3}{0.2}\right)\right) ,
$$

  so the new fit is used alone over the first 30% of the chord and not at all behind 50%. The flat face of the tip keeps the old one. The cells and their weights are the same.

Only the reading of the speed changes. The flow, the lift and the load from the circulation stay the same, digit for digit, and `fit=0` gives the old pressures. The stored pressures of the three steps above, and of the flow around the wing, were made with the old fit. Those of step 1 come from a program that was older still, so its drag coefficients differ by up to 0.00001 from the old fit below.

![The speed at the nose, the error of the drag from the pressure, and the change between two grids, with the old and the new fit](../figures/wing-nose-fit.png)

**The drag tells how good the pressure is,** because its right value is known without another program. Parts of the pressure that are ten times as large have to cancel in it. A section has no drag. A wing has the induced drag of its circulation, here from its sine series.

| Drag coefficient from the pressure | Right value | 64 cells, old fit | New fit | 128 cells, old fit | New fit |
|---|---:|---:|---:|---:|---:|
| Section NACA 0012, 4° | 0 | −0.0065 | −0.0017 | 0.0008 | −0.0002 |
| Straight wing, 0° | 0 | −0.0155 | −0.0028 | −0.0014 | 0.0001 |
| Straight wing, 4° | 0.0054 | −0.0056 | 0.0030 | 0.0050 | 0.0052 |
| Sweep, twist and dihedral, 4° | 0.0018 | −0.0099 | 0.0021 | 0.0010 | 0.0023 |
| Turboprop-like wing, 4° | 0.0029 | −0.0107 | 0.0028 | 0.0027 | 0.0031 |

| Check | Result | Limit | Met |
|---|---:|---:|---|
| 128 cells: drag of the section, and of the straight wing at 0° | −0.0002, 0.0001 | 0.0005 | yes |
| 128 cells: drag over the induced drag, straight wing at 4° | −4.6% | 10% | yes |
| The same, turboprop-like wing | +8.1% | 10% | yes |
| The same, sweep, twist and dihedral | **+23%** | 10% | **no** |
| 64 cells: error of the drag, new fit over old, all five | 0.003 to 0.27 | 0.33 | yes |
| 128 cells: lift from the pressure against the circulation, largest | −0.75% | 1% | yes |
| Section at 4°: error of the speed on the first 10% of the chord, 64 and 128 cells | 1.3%, 1.6% | | |
| The same, new fit over old | 0.17, 0.23 | 0.33 | yes |
| Turboprop-like wing: change of the pressure coefficient from 64 to 128 cells on the first 10% of the chord, new fit over old | 0.23 | 0.33 | yes |

The limits were committed before the program had the fit, and are **not reviewed by the owner** ([limits](../../verification/wing/nose-fit-limits.md)). At the first run the last check was missed, with 0.36, because of a mistake in the program on 14 pieces of wall. The limits file has the first numbers.

**Cambered sections.** A review found a second mistake that these cases cannot show: the jump of the square root ran along the axis of the nose, which leaves a cambered section again. Behind the nose the two fits have to agree, so this is now checked on straight wings of aspect ratio 6 at 64 cells. Largest difference
of the pressure coefficient from 15% to 50% of the chord, inboard of 98% of the semispan, limit 0.02:

| Section | Difference | Drag from the pressure, old fit | New fit | Induced drag |
|---|---:|---:|---:|---:|
| NACA 3412 | 0.004 | 0.0068 | 0.0164 | 0.0184 |
| NACA 23012 | 0.005 | −0.0031 | 0.0089 | 0.0091 |
| NACA 43013 | 0.009 | 0.0050 | 0.0148 | 0.0139 |
| NACA 43013, before the correction | 0.036 | | | |

The lift and the pressure of these wings were not compared with another method.

**What is still wrong**

- **The drag is good to about 0.0004 at 128 cells, not better.** For the wing with sweep, twist and dihedral that is 23% of its small induced drag. The error comes from the nose, along the span, and mostly with sweep. On a section, whose exact flow is known, the values that the solver finds in the cells there are a little off, and at 128 cells the fit hides that by an error of the other sign. On swept wings the fit seems not to hide it, but that was not measured. What makes the values wrong is not known. Leaving the cut cells whose centre lies inside the wing out of the fit brings this wing to 6%, but the turboprop-like one from 8% to 16%, and it misses a check on a cambered wing at 64 cells. So it was not kept ([search](../../verification/wing/drag-cause-limits.md)). Adding up the wake far behind the wing gives the same
  induced drag as the sine series within 0.3%, so the reference is not the reason. The induced drag from the circulation stays the better number.
- **At 128 cells the old fit was already close on two wings** (straight and turboprop-like, at 4°), at least partly by cancellation. On the turboprop-like wing the new fit is no closer to the induced drag: 0.0002 above it instead of 0.0002 below.
- **The speed on the section does not get closer with twice as many cells:** its error is 1.3% at 64 cells and 1.6% at 128. What is left was not looked into.
- **At 64 cells the noses are still coarse.** The nose of the 12% thick section has a radius of one cell, and the pressure is added up over flat pieces of that size. At 32 cells even the exact speed on these pieces would give the section a drag of −0.0059, and there the new fit makes the drag of the section worse, −0.012 instead of −0.007,
  though its speeds are closer.
- **The first 1% of the chord** still changes by up to 0.7 in the pressure coefficient from 64 to 128 cells, 0.11 in root mean square. Further back it changes less:

| Part of the chord, turboprop-like wing | Largest change, old fit | New fit |
|---|---:|---:|
| First 1% | 4.0 | 0.68 |
| 1% to 2% | 0.49 | 0.26 |
| 2% to 5% | 0.28 | 0.08 |
| 5% to 10% | 0.19 | 0.05 |
| 10% to 50% | 0.03 | 0.01 |

All numbers are in [the results table](../../prototypes/amrex-wing/fit-results.csv), but for those at 32 cells and the wake far behind the wing, which were looked at by hand.

## What this does not show

- **A bent trailing edge.** A wing with a kink, like the outer panel of a regional turboprop, needs a slant that changes along the span. One with a curved edge needs one that follows it. Neither was tried.
- The lift of cambered wings, of which only [the pressure behind the nose](#a-better-fit-at-the-nose) was compared between the two fits. Flaps, or sections turned by more than 4° from the plane of the wake. At 8°, half the angle of this section's tail, the plane would leave the wing.
- A mesh from another program. All of these were made by Telltale, though written to a file and read back. A body beside the wing was not tried either.
- Any measurement. The reference is another solution of the same equations.
- A wake along the stream. Here it lies in the plane of the edge and the root chord. In the panel method that changes the lift of the straight wing by 0.04% at 4°.
- Compressible flow around a body ([#9](https://github.com/khalilsb/Telltale/issues/9)), and boundary layers on the wing.
- Other incidences than 4°. The lift of the straight wing at 0° is 0, but the symmetry of the grid makes sure of that.

## What comes next

The trial is complete for wings with a straight trailing edge. By the rule in the limits file the owner chooses what comes next. What stands between this and the wing of a real turboprop:

1. **A kink in the trailing edge,** where the slant of the grid changes along the span.
2. **Camber.** The flat sheet fits into some cambered sections, for example 12% thick with 3% of camber at 40% of the chord and no incidence, but no such wing was compared with another method. Others need a sheet that curves too.
3. **The speed on the wall at the trailing edge and the tip,** and the last 0.0004 of the drag. At the nose [it is better now](#a-better-fit-at-the-nose). A boundary layer on the wing needs it.
4. **A mesh from the owner's own tools,** to choose a format with names and marked edges ([#82](https://github.com/khalilsb/Telltale/issues/82)).
5. **Production code:** the trial builds outside the programs and CI.
