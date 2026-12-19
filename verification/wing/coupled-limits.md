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
- The measured wing is not a blind test: the one-way wing has already been compared with these
  pressures, and missed two of the limits. Its result is reported whether or not it meets them, and
  nothing is tuned to it.
