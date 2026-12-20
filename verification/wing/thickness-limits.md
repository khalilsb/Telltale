# Limits for thickness in the lift of the strips

Agreed on 19 December 2026 ([issue #78](https://github.com/khalilsb/Telltale/issues/78)) and committed
before any wing was run with it.

Each strip's thick section, with its layers if there are any, is compared at the strip's lift with the thin section
that the lattice stands for: the same mean line and the same chordwise panels. The difference is applied to the strip's
incidence in the lattice.

| Check | Limit |
|---|---|
| Option off: output of `aero-wing` | byte-identical |
| Thickness going to zero, without layers, no camber: change of lift, extrapolated to zero thickness | within 0.1% |
| Elliptic wing of aspect ratio 20 at 4°: part of the lift gained, against the lifting line with the thick section's own lift curve | within 0.3 percentage points |
| Rectangular NACA 0012 wing of aspect ratio 6 at 4°, without layers, against an independent 3D panel method: total lift | within 1% |
| The same wing: section load inboard of 90% of the semispan | within 2% |
| Lift slope of the NACA 0012 section with layers, Reynolds number 6 million, against Ladson | within 5% |
| NACA 0012 semispan wing of TM-110148 | as in [experiment/README.md](experiment/README.md): section load 5% median and 10% largest, root bending 7% |

Every result is reported whether or not it meets its limit, and nothing is tuned to it.

- **Zero thickness.** Judged on a rectangular wing of aspect ratio 6 without camber, from thicknesses of 0.03, 0.06 and
  0.12 and a parabola through them. With few chordwise panels the lattice is expected to underestimate the
  lift from camber: by hand, the zero-lift angle of a NACA 24xx with 4 rows is −1.61° and not −2.08°. The comparison of
  sections also removes that error, so on a cambered wing the change does not go to zero with the thickness. A cambered
  wing is run and published without a limit.
- **The 3D panel method** must first pass its own checks: exact flows around a sphere and a flattened spheroid, the
  mirrored half against the whole wing, and the two-dimensional lift at very large aspect ratio. It may judge the two limits only
  if its two finest grids differ by at most 0.3% in total lift and 0.5% in section load. The value extrapolated
  from three grids is then used. Otherwise the two rows are reported as undecided. Both methods are compared by circulation:
  far-field lift, and $2\Gamma/(U_\infty c)$ along the span.
- **The lift slope** is a least-squares fit from 1° to 5°. It is not a blind check. With the coupled strips of
  [coupled-limits.md](coupled-limits.md) it is already known to be about 0.112 per degree, 3 to 4% above Ladson's 0.108 to
  0.109.
- **The semispan wing** is not a blind test either. Without thickness its median error is 1.0% and its largest 13.2%.
  Thickness will probably raise the load by several percent, so the agreement will probably get worse. It is run once,
  with frozen settings.
