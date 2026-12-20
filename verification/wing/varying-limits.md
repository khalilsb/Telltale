# Limits for sections that vary along the span

Set on 20 December 2026 ([issue #79](https://github.com/khalilsb/Telltale/issues/79)) and committed before the change was written
or run. The developer set them, and the owner has not reviewed them.

Each entry of `sections` takes its own `camber` and `thickness`. Between two of them the mean line's height and the thickness, both as
parts of the chord, vary linearly with $y$, like everything else on the wing. Each strip then has its own section, taken at the middle of the strip.

| Check | Limit |
|---|---|
| No `camber` or `thickness` inside `sections`: output of `aero-wing` | byte-identical |
| The same camber and thickness given at every section instead of once for the wing: every load | relative difference below 1e-12 |
| The independent ring-vortex lattice, with a mean line that varies along the cranked wing: circulation | relative difference below 1e-10 |
| Very long wing, thickness from 18% at the root to 12% at the tip and camber from 0 to 2%: lift of the strips, against the independent 2D panel method for each strip's own section at the wing's incidence | within 0.2% |
| Elliptic wing of aspect ratio 20, camber from 0 at the root to 2% at the tip, thin: lift and induced drag, against the lifting line with the same zero-lift angles | lift within 2%, induced drag within 3% |
| Very long wing with layers as well, tripped: lift of a strip, against its own coupled section, 1° to 4° | within 1e-4 |
| Tapered wing of aspect ratio 6, thickness from 18% at the root to 12% at the tip, at 4°: lift, against the 3D panel method | within 2% |

The last limit is wider than the 1% that was missed on the rectangular wing (#78). The strips are known to have 1.1% too little lift there because
of the thick tip. This check asks whether varying sections add an error of their own, and the load along the span is
reported with it.

The lifting line lies above the lattice by 1.2% in lift at this aspect ratio, which is why those two limits are wider.

The tapered wing, chosen before its first run: chord 1 at the root and 0.5 at the tip, a straight quarter-chord line, symmetric
sections, no twist, tips cut off square. It is compared on the lattice of the rectangular wing, 80 strips by 8 panels.

Every result is reported whether or not it meets its limit, and nothing is tuned to it.
