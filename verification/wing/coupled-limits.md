# Limits for the coupled wing

Agreed on 19 December 2026 ([issue #75](https://github.com/khalilsb/Telltale/issues/75)) and committed
before the strips' section flow and layers were first run coupled.

"Lift lost" is the part of the inviscid lift that the displacement of the layers takes away,
1 − coupled lift / inviscid lift.

| Check | Limit |
|---|---|
| Zero displacement gives the one-way wing | within $10^{-12}$ |
| NACA 0012 at 1° to 5°, Reynolds number 6 million: lift lost, against the 2D coupled solver (7.1 to 7.4%) | within 1 percentage point |
| The same runs: profile drag, against the 2D coupled solver | within 5% |
| NACA 2412 at 0°, 2° and 4°, against 2D coupled runs made first | the same two limits |
| Elliptic wing of aspect ratio 20 at 4°: lift lost, against lifting-line theory with the coupled section | within 0.3 percentage points |
| Lift lost at Reynolds numbers of 3, 6, 12 and 24 million | falls at every step |
| NACA 0012 semispan wing of TM-110148 | as in [experiment/README.md](experiment/README.md): section load 5% median and 10% largest, root bending 7% |

- The 2D coupled solver is the cut-cell solver with the settings of `NACA` in
  [coupled.py](../airfoil/coupled.py), on 320² cells, mean of two grid positions. Its own lift
  lost still grows as the panels at the trailing edge shrink, so it is known only to about 7 to 8%.
  That is why the first limit is a whole point.
- **Note of 19 December 2026, added before any strip was run on NACA 2412.** The 2D runs at 0° and 2°
  converge as above. At 4° the 2D solver stops in its first solve: the upper layer separates at
  the trailing edge before there is any displacement. The reference there comes from a run started at the
  converged flow of 2°, by way of 3°, which never uses the gentler wall fit of the first four solves.
  Everything else is the same, and both grid positions converge. Lift lost: 11.9 to 12.0% at 0°,
  9.7 to 9.8% at 2°, 9.1% at 4°. The limits did not change.
- The measured wing is not a blind test: the one-way wing has already been compared with these
  pressures, and missed two of the limits. Its result is reported whether or not it meets them, and
  nothing is tuned to it.
- **Outcome, 19 December 2026.** Every limit is met except one: the largest section load error on the
  semispan wing is 13.2%, at 95% of the semispan and 8°, against 10%. The numbers are in
  [chapter 12](../../docs/theory/12-wing-strips.md#what-it-gives) and
  [chapter 10](../../docs/theory/10-validation.md#with-strips-that-change-the-lift).
