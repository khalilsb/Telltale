# NACA 0012 semispan wing

Applin, *Pressure Distributions From Subsonic Tests of a NACA 0012 Semispan Wing Model*,
NASA TM-110148, 1995 (NTRS 19960001217, <https://ntrs.nasa.gov/citations/19960001217>).
United States government work. Langley 14- by 22-Foot Subsonic Tunnel.

| File | Source |
|---|---|
| `tm110148_taps.csv` | Table 1: the pressure taps of the cruise wing, upper surface. The lower surface mirrors it |
| `tm110148_cruise.csv` | Every pressure of the cruise wing from −4° to 12°, read from Figs. 4, 5 and 7 by `../tm110148.py`. 51 runs, ten stations, up to 60 pressures each |

## The test

| Quantity | Value |
|---|---|
| Wing | Unswept, untwisted, rectangular, NACA 0012. Chord 39.37 in, semispan 116.01 in, so the full wing has aspect ratio 5.893 |
| Mounting | Vertical on the tunnel floor, which acts as the plane of symmetry. Suction in the floor ahead of the wing thins its boundary layer to about 1.6 in |
| Test section | Closed, 14.50 ft high (along the span) and 21.75 ft wide (along the lift) |
| Dynamic pressure | 15, 30 and 60 psf. At sea-level density that is M = 0.10, 0.14 and 0.20. The report's body gives M = 0.10 to 0.20 and Re = 2.36 to 4.71 million on the chord; its abstract gives lower values of Re that do not fit the chord |
| Trip | No. 60 grit, 1/8 in wide, about 2 in (0.05c) behind the leading edge on both surfaces |
| Incidence | Within ±0.02°, from the turntable |
| Pressure | ±0.72 psf, so ±0.048, ±0.024 and ±0.012 in Cp at 15, 30 and 60 psf |
| Corrections | Dynamic pressure, for wing and wake blockage. "No corrections were made to the data for tunnel flow angularity." The report names no correction of the incidence for the upwash the walls cause |

TP-2990, an earlier test of a similar model in the same tunnel, did correct its
incidence for that upwash, and says so. TM-110148 does not say so and lists its other
corrections, so this comparison takes the incidence as uncorrected.

## How the pressures were read

The report prints pressures only as plots. The tables it mentions were on a server that no
longer exists. The copy on NTRS is a scan, but a copy of the 1995 electronic file is at
<https://www.cs.odu.edu/~mln/ltrs-pdfs/NASA-95-tm110148.pdf> (SHA-256
`80fec058fe660f540e6ad2d0c2fff7b410a05b983af95e2d8d798e170aced7ab`). Its plots are
drawings: each tap is a separate symbol with its own coordinates. `../tm110148.py` reads
them. It needs `pymupdf` and that file, which is too large to keep here.

- Every symbol falls within 0.0005 of a tap of Table 1 in x/c.
- The report plots most runs twice, in Figs. 4 and 5 and again in Figs. 6 to 8. The 27,886
  values read twice agree to better than 0.00001 in Cp.
- **Fig. 4 is wrong above 12°.** At 14°, 16°, 18° and 20° it repeats the curves of 12°. Figs. 6
  and 7 show the runs at 14° to 18° themselves. Angles above 12° are left out.
- Seven taps are missing in some or all runs: x/c = 0.3638 and 0.5611 on the upper surface at
  station 0.332, 0.0680 (upper) and 0.7860 (both) at 0.601, 0.9004 (upper) at 0.716, and
  0.9962 (upper) at 0.894 in the 18 runs at 15 psf.

(Corrected after the comparison: this list first said six taps, named the runs of Fig. 5 for
the last one, and left 20° out of the line above. The data did not change.)

## Which runs are held back

Chosen before any measured load was computed or compared.

- **Development set**: 30 psf, suction on, −4° to 4°.
- **Held back**: every other run up to 8°.
- 10° and 12° are published but not scored: separation is likely there and the lattice has
  no model of it.

The held-back runs are the same wing in the same tunnel, at other speeds, angles and floor
conditions. They guard against tuning to one run, not against a fault shared by the test.

What has been seen. While the plot reader was written, the pressures of three
curves (15 psf, suction off, −4° at stations 0.033 and 0.332 and 4° at 0.332) and one with
suction on (15 psf, −4°, 0.033) were printed to find a repeated symbol. No load was
integrated from them, and no pressure was compared with a model.

## Settings frozen before the first comparison

- **Wing.** `aero-wing`, a flat wing of the test's planform in free air, mirrored at the
  floor: 80 strips by 8 chordwise panels, cosine spacing. From 80 × 8 to 320 × 16 the
  section load at 4° changes by at most 0.2% at stations up to 0.952 and 0.8% at 0.988.
- **Walls.** The upwash of the images of the wing in the ceiling and side walls,
  `python/aeroflow/tunnel.py`, at the three-quarter-chord line, added as a twist and
  iterated to 1e-6°. The wing is taken to stand midway between the side walls. At 4° this
  adds 0.23° at the root and 0.28° at the tip, about 6% to the load. Results without walls
  are published beside it.
- **Compressibility.** None. The load after a Prandtl–Glauert transformation is published
  beside it. It adds about 1.5% at M = 0.2.
- **Viscosity and thickness.** None. The lattice has the thin-wing section slope of 2π per
  radian. Thickness alone raises it by about 10%, and the boundary layer lowers it again.
  Ladson's tripped NACA 0012 has 0.109 per degree at Re = 6 million, 0.6% below 2π. So the
  lattice's section slope is close to the real one because two effects it lacks nearly
  cancel, not because it models them.

## Metric and tolerance

- **Section load** Cn is the integral over x/c of lower minus upper Cp, by the trapezoid
  rule over the taps each surface has. The lattice's Cn is the mean pressure jump over a
  strip, interpolated in span. The error of the tap rule is found on an exact section
  pressure from the panel method, at each station's own set of taps, and published.
- **Load from zero.** A symmetric wing has no load at 0°, but the test may, from flow
  angularity or a faulty tap. Both sides are compared as ΔCn = Cn(α) − Cn(0°), with the 0°
  run at the same dynamic pressure and suction. The measured Cn(0°) is published.
- **Error** is model ΔCn / measured ΔCn − 1.
- **Root bending** is ¼∫ΔCn η dη, the root bending coefficient of a rectangular wing on
  q S b. The ten stations are joined by a shape-preserving cubic, held constant inboard of
  0.033 and brought to zero at the tip. The same rule is applied to the lattice's values at
  the ten stations, so its own error cancels. Its size is published, from the lattice's
  full span load.
- **Scored**: the held-back runs at 60 psf with suction on, at −4°, 4°, 6° and 8°. Those
  have the smallest pressure error and the thinnest floor layer. The other held-back runs
  are published beside them.
- **Tolerance.** Over the scored runs and the nine stations up to 0.952: median |error|
  at most 5%, and largest at most 10%. Root bending: at most 7% in every scored run.
  Station 0.988 is published but has no limit: it is 0.035c from the tip, under the
  rolled-up tip vortex, which the lattice leaves out.
- **Basis.** At 60 psf and 4° the pressure and incidence errors are about 1% to 2% of ΔCn.
  The wall correction is 6%, and how well it is known is perhaps a quarter of that.
  Compressibility is 1.5%. The section slope is uncertain by about 2%. These add to about
  5%. Doubling it allows for the span variation none of them covers.
- The tolerance was set by the developer before the comparison. The owner has not
  reviewed it.

The development set may be run as often as needed. The held-back set is run once, after
the comparison code is committed, and its errors are published whatever they are.

# NACA 44-series and 230-series sections

Abbott, von Doenhoff and Stivers, *Summary of Airfoil Data*, NACA Report 824, 1945 (NTRS 19930090976,
<https://ntrs.nasa.gov/citations/19930090976>). United States government work. The file has 25,700,816 bytes and SHA-256
`9f27283b704821192fc9dba4ed625f62002903b5127bc869cd04ac0a5cc54efd`.

| File | Source |
|---|---|
| `r824_slopes.csv` | Fig. 38(a): the faired lines of lift slope against thickness, smooth and rough, read by `../r824.py` |
| `r824_lift.csv` | Pages 141 to 143: lift against incidence of the NACA 4412, 4415 and 4418, traced by `../r824.py` |
| `r824_drag.csv` | The same pages, and 146 to 148 for the NACA 23012, 23015 and 23018: drag against lift, every symbol, read by `../r824_drag.py` |

[`../section-slope-limits.md`](../section-slope-limits.md) describes the test of the lift and says how well its two readings agree.
[`../section-drag-limits.md`](../section-drag-limits.md) describes the test of the drag, and [`../section-drag-230-limits.md`](../section-drag-230-limits.md) that of the 230-series.

## XFOIL on the NACA 0012, 4412, 4415 and 4418

These are results of a program, not measurements. XFOIL 6.99 (M. Drela and H. Youngren) is not in the repository, and no test runs it.
`../xfoil_reference.py` runs it and writes both tables, and with `--check` it compares them with a new run.

| File | Content |
|---|---|
| `xfoil_lift.csv` | Lift at five incidences with layers and without: seven ways to panel each section, six runs with its trailing edge opened by a small gap, and one with a critical N of 9 |
| `xfoil_layers.csv` | Speed, displacement thickness and shape factor along the wall and the wake, one incidence of each section |

[`../xfoil-slope-limits.md`](../xfoil-slope-limits.md) gives the settings and the checksum of the program.
