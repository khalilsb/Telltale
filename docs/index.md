# Telltale

Telltale computes two-dimensional flow around airfoils. It solves the potential equation
on a Cartesian grid that the body cuts through, and couples it to boundary layers and a
viscous wake.

![Speed and pressure around the airfoil](figures/airfoil-flow.png)

| I want to | Go to |
|---|---|
| Build it and run something | [Install](guide/install.md), then [your first case](guide/first-case.md) |
| Look up a setting | [Case file reference](guide/case-file.md) |
| Understand an output file | [Results](guide/results.md) |
| Include viscous effects | [Coupled runs](guide/coupled-runs.md) |
| Fix a failed run | [Troubleshooting](guide/troubleshooting.md) |
| Know the equations | [Theory manual](theory/index.md) |
| See how accurate it is | [Verification report](verification.md) |
| Change the code | [Developer guide](guide/developer.md) |

## What it can do

```mermaid
flowchart LR
    subgraph Works today
        A["Lifting airfoil from a NACA<br/>number or coordinate file"]
        B["Laminar and turbulent<br/>boundary layers"]
        C["Two-way coupling<br/>at small incidence"]
        D["Compressible flow<br/>without a body"]
        H["Predicted transition<br/>one way"]
        F["Comparison with<br/>experiments"]
        J["Finite wing<br/>vortex lattice and<br/>profile drag"]
        K["Wing, tail and fin<br/>together, inviscid"]
    end
    subgraph Planned
        E["Compressible flow<br/>around a body"]
        G["Adaptive grid"]
        I["Finite wing<br/>3D field"]
    end
    A --> E
    B --> H --> F
    A --> G
    G --> I
    J --> I
    J --> K
```

**Telltale has been compared with three experiments** ([chapter 10](theory/10-validation.md)).
For NACA 0012 its drag is within 7% of Ladson's measurements up to 4°. With the layer fed back to the
outer flow, its lift slope is 4% above the measured one, and runs at 6° and above stop. On the NLF(1)-0416, with edge speeds from a
panel method, predicted transition on the upper surface is a median 0.035c downstream of
the measured bracket on the 11 scored held-back points, outside the 0.025c set beforehand.
On a rectangular NACA 0012 wing the vortex lattice's section load has a median error of 6%,
nearly always too high, outside the 5% set beforehand. Telltale handles attached flow, incompressible except for
[wings at a Mach number](guide/wing.md#mach-number) by linear theory. [Wing, tail and fin](guide/aircraft.md) can be solved together, without
layers, and no measurement has been compared with them. Two-way
coupled runs cover two airfoils at up to 5° of incidence. Do not use it for design decisions yet.

## Explore a solved flow

<!-- The site serves these pages. On GitHub, download them and open them in a browser. -->

- [Flow explorer, straight wake](figures/airfoil-explorer.html)
- [Flow explorer, wake aligned with the flow](figures/aligned/airfoil-explorer.html)

```{toctree}
:hidden:
:caption: User guide

guide/install
guide/first-case
guide/own-airfoil
guide/coupled-runs
guide/wing
guide/aircraft
guide/surface-mesh
guide/flow
guide/case-file
guide/results
guide/troubleshooting
```

```{toctree}
:hidden:
:caption: Theory manual

theory/index
theory/01-governing-equations
theory/02-cut-cells
theory/03-lift
theory/04-wall-speed
theory/05-leading-edge
theory/06-boundary-layers
theory/07-viscous-wake
theory/08-coupling
theory/09-verification
theory/10-validation
theory/11-finite-wings
theory/12-wing-strips
theory/13-several-surfaces
theory/14-slipstream
```

```{toctree}
:hidden:
:caption: Project

verification
guide/developer
conventions
implementation_plan
decisions/refined-grid
decisions/wing-cut-cells
```
