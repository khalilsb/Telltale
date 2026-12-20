# Limits for derivatives, the neutral point and trim

Set on 20 December 2026 ([issue #80](https://github.com/khalilsb/Telltale/issues/80)) and committed before the change was written
or run. The developer set them, and the owner has not reviewed them.

## What is built

`aero-aircraft` gets two optional fields. Cases without them give the same output as before.

- `derivatives`: at every incidence, the change of all forces and moments with incidence, with sideslip and with the setting of each surface, per degree, and the
  neutral point. They are central differences of whole solutions, because the wakes turn with the stream. The step is 0.01 degrees.
- `trim`: the incidence and the setting of one named surface at which the aircraft has a given lift and no pitching moment about the reference point.

The neutral point is the point on the line through the reference point along the x axis about which the pitching moment does not change with incidence. With $M$ the moment about
the reference point and $F_z$ the force along $z$, both not yet divided by any area or length, it lies $-(dM/d\alpha)/(dF_z/d\alpha)$ behind the reference point.

## Limits

| Check | Limit |
|---|---|
| Cases without the new fields: output of `aero-aircraft` and `aero-wing` | byte-identical |
| Derivatives of the example aircraft with each variable, against differences with ten times the step, extrapolated to zero step, from the independent lattice in Python | relative difference below 1e-6 |
| Pitching moment about the neutral point, from new runs 0.5 degrees to either side: its slope over the slope of the lift | below 1e-4 |
| Trimmed state, run again as an ordinary case: lift minus the one asked for, and pitching moment | below 1e-9 |
| Elliptic wing, aspect ratio 20, straight quarter-chord line, alone: neutral point against the quarter-chord line | within 1% of the mean chord |
| Elliptic wing, aspect ratio 20, with a small tail 20 spans behind in the plane of the wake: shift of the neutral point by the tail, against the formula with the tail's own lift slope and the downwash slope $2a/(\pi A)$ | within 2% |
| Elliptic wing, aspect ratio 20, with 5 degrees of dihedral: rolling moment per degree of sideslip, against the lifting line with the twist that sideslip gives, opposite on the two halves | within 3% |
| Fin alone: yawing moment per degree of sideslip, against its side force times the distance from the reference point to the neutral point of the same plate laid flat, in `aero-wing` | within 0.1% |

Every result is reported whether or not it meets its limit, and nothing is tuned to it.

## Amendment after the review, 20 December 2026

Everything above is as it was first committed. A review found that the checks above did not see two things:

- In sideslip the derivatives with the setting of the fin, and the trimmed setting of the tailplane, changed with the number of strips on the fin, even in sign. The cause was how a fin
  and a tailplane act on each other where they meet. [`limits.md`](limits.md) describes the cause and the change: the fin is now joined to the tailplane and follows it when it turns.
- The second row above does not say what the difference is divided by. The check divides the largest difference among the nine loads by the largest derivative with the same variable, on a lattice with fewer
  panels than the example's. Each derivative over its own size, two small ones missed $10^{-6}$ in that run: the far-field drag with sideslip ($7\times10^{-6}$) and the near-field side force with the setting of the tailplane
  ($9\times10^{-6}$). That is the error of the step of 0.01 degrees. The check keeps this norm and now names it.

A joined surface has no setting of its own, so there is no derivative with it.

These checks are added. Trials in a scratch copy of the independent lattice came before them, so the result of the first two rows was roughly known. The developer set the limits, and the owner has not
reviewed them.

| Check | Limit |
|---|---|
| Example at 4 degrees and 5 degrees of sideslip, 12 and 48 strips on the fin: change of lift and of pitching moment with the setting of the tailplane | each changes by less than 2% |
| The same cases: change of lift with the setting of the tailplane, near field against far field | within 2% |
| Example trimmed at a lift of 0.5 in 5 degrees of sideslip, 12 and 48 strips on the fin: setting of the tailplane | changes by less than 0.02 degrees |
| Example in millimetres with a reference area, chord and span of 1, trimmed to the same state: setting of the tailplane, against metres | within $10^{-6}$ degrees |
