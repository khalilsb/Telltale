# Limits for one answer per case with predicted transition

Set on 31 December 2026 and committed with the change of the program, before the runs below. The developer set them, and
**the owner has not reviewed them**.

## Why

With coupled layers and predicted transition, one case [converged to many results](section-drag-230-limits.md#after-the-review), about 10% apart in drag. The
layer's displacement drops where it turns turbulent. The flow feels suction there, and transition predicted on that flow stays where it already is.

## What is changed

Only for coupled sections and wings, and only where transition is not at a trip:

1. **Transition is predicted on the wall speed without the suction of the switch.** The flux through the wall is negative nowhere else, so it is set to zero
   where it is negative, and the flow is solved once more. The laminar layer and its part of the blend are marched on that speed.
2. **Laminar separation is no longer a cause of transition.** The laminar layer runs on with the shape factor that it separates with, $N$ goes on growing,
   and transition is where $N$ reaches the critical value.
3. **The turbulent layer starts with the energy of the laminar one,** not with its shape factor, which the turbulent model often refuses.
4. **The shape factor of the laminar layer does not jump at the stations.**
5. **The mixing weight is 0.05,** for both starts. It was 0.5 and 0.25.

A run with a trip goes as before if both layers turn turbulent at the trip. With `finite_difference` everything goes as before.

## What had been seen when this was written

The change was developed on five sections: NACA 0012, 4412, 4418, 23015 and 23018, every degree from −4° to 4°. Their drag was not compared with measurements.

| Converged, of 45 | 1 million | 3 million | 6 million | 9 million |
|---|---:|---:|---:|---:|
| Before | 4 | 28 | 39 | 41 |
| After | 25 | 43 | 44 | 44 |
| After, without a transition length | 15 | 40 | 44 | 44 |

- From both starts the drag agreed within 0.005%, and without a transition length within 0.15%.
- Five cases at 6 million were also started from states at ten other critical amplifications: within 0.007%.
- The computed drag at 6 million is lower than before, by about 1% to 5% in the cases looked at.
- Four earlier forms of the change were tried and given up, because fewer cases converged. The weight was chosen between 0.05 and 0.1.

**What is known about the test.** The old program's drag of the NACA 4415 and 23012 has been compared with measurements. The new program has not been run on
any of the test sections.

## Limits

Test sections: NACA 0015, 2412, 2415, 4415 and 23012, every degree from −4° to 4°, at 1, 3, 6 and 9 million, transition length 0.01c, 512 panels.

| Check | Limit |
|---|---|
| Both starts converge: difference of the drag, any case | within 0.1% |
| The same without a transition length, at 6 million | within 0.5% |
| Cases that converge at 3, 6 and 9 million, each | at least 40 of 45, and not fewer than before |
| NACA 23012 at 0°, 2412 at 1°, 4415 at −1°, 6 million, from states at 14 other critical amplifications: highest over lowest drag | within 0.2% |
| The same three: runs that converge | at least 10 of 14 |
| Critical amplification 5, 7, 9 and 11 at −2°, 0° and 2°, 6 million: transition moves forward when it is raised, any side | by at most 0.002c |
| 400, 600 and 700 panels against 512, at −2°, 0° and 2°, 6 million: change of the drag, any case | within 2% |
| Trip at 0.02c on the test sections at −3°, 0° and 3°: result against the program before the change | the same digits |
| **Beside XFOIL 6.99,** free transition, critical amplification 9, NACA 0012, 2412 and 4415 at −2°, 0° and 2°, 6 million: distance of transition, mean over both sides and all cases | within 0.05c |
| The same: difference of the drag, mean | within 5% |

The limits of the [44-series](section-drag-limits.md) and of the [230-series](section-drag-230-limits.md) against Report 824 stay as they are, and both comparisons are repeated.
**More of them may be missed:** the drag was mostly too low already, and the change makes it lower.

Published without a limit: what converges at 1 million, and every number recorded before that the change moves.
