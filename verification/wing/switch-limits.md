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

## First run

On 31 December 2026, with the program and the limits of e61e38d. `one_answer.py` was written after them. No setting was changed since.

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Both starts: difference of the drag at 3, 6 and 9 million, any case | 0.0028%, 0.0031%, 0.0011% | 0.1% | yes |
| Without a transition length, 6 million | 0.20% | 0.5% | yes |
| Cases that converge at 3, 6 and 9 million; before | 43, 45, 45; 22, 35, 43 | 40, not fewer than before | yes |
| From 14 other critical amplifications, NACA 23012, 2412, 4415: highest over lowest drag; before | 0.005%, 0.008%, 0.010%; 3.2%, 14.0%, 2.9% | 0.2% | yes |
| The same: runs that converge; before | 14, **9**, 13; 3, 9, 13 | 10 of 14 | **not on the 2412** |
| Critical amplification raised, 90 pairs: transition moves forward | never | 0.002c | yes |
| 400, 600 and 700 panels: change of the drag, any case | 0.08%, 0.05%, 0.07% | 2% | yes |
| Trip at 0.02c: the same digits | yes | yes | yes |
| Beside XFOIL, 8 of the 9 cases: distance of transition, mean | **0.059c** | 0.05c | **no** |
| Beside XFOIL: difference of the drag, mean | **+9.0%** | 5% | **no** |

- **At 1 million** 24 of 45 cases converge, 4 before, and none from both starts, so at that Reynolds number the one answer is not shown.
- **The five runs of the NACA 2412 that do not converge:** from 6.5, 7, 7.5 and 8 they stop at 80 updates with a residual of 0.0002 to 0.0008. From 12 the first run, at 12, fails already.
- **Transition is ahead of XFOIL's on every side of every case,** by 0.023c to 0.095c, and the drag is 7% to 12% higher. XFOIL did not converge on the NACA 0012 at 0°.
- **The numbers recorded before that move:** the smooth drag of the [44-series](section-drag-limits.md#later) and the [230-series](section-drag-230-limits.md#later), where three limits that were met are now missed: the level of the NACA 4415, 23012 and 23015. With a trip at 0.08c, results move
  where a layer turns turbulent ahead of it: the slopes of four tapered wings by +0.2% to +0.3% ([tn1270-limits.md](tn1270-limits.md)), of the NACA 4412 and 4415 by +0.1% to +0.2%, and the largest and the median error of the semispan wing by 0.1%. All these had missed their limits before, except the median error, which still meets it.
- **Tripped results do not go over smoothly** where transition passes the trip. [Chapter 12](../../docs/theory/12-wing-strips.md#transition-that-does-not-feel-its-own-switch) has the size.
- **It takes longer.** The mixing weight is a tenth of what it was, and each pass solves the flow twice. `wing-tn1270` took 1,281 s beside other tests. It had taken 772 s in the last full verification.

## After the review

One reviewer, on 31 December 2026. No limit and no value in the table above changed. What was wrong, and is corrected:

- **A trip that no layer reaches made cases fail.** The new way was tried only where the old one had converged first. At 3 million, 14 of 15 cases converged without a trip and 8 with one at 0.6c. Now 14 do, with the same digits as without. `one_answer.py` checks it at 3 million: no case may fail that converges
  without the trip, and the drag agrees within 0.1%. These two limits were set after the result was known.
- **The first correction broke a promise of [coupled-start-limits.md](coupled-start-limits.md):** allowing the gentle start changed one case that the standard one finds. Each start is now tried in both ways before the next one.
- **The flag `laminar_shape_held` was lost** where the new way is used.
- **"The same digits as the program before the change"** is checked against the old way in the new program, not against the old program. Against that, all recorded values of the coupled wings of chapter 12, which have trips, are the same.
- The text said that the computed step of the drag on the NACA 23012 hardly moves with the Reynolds number. Below 6 million it moves by 0.09 in lift.
- **A unit test expected a failure that is gone.** `vortex-lattice` failed in the full verification: it took the NACA 4412 at 8° with a trip at 0.08c as the case that no start finds. The gentle start now finds it, after 104 updates in the old way and 170 in the new one.
  The test of giving up keeps its limit of 140 updates. It uses the old way there, and 8.5°, where both ways still fail.
- **The count on the NACA 2412 depends on the compiler.** The first run on Linux, in the CI of the pull request, had 11 of 14 runs that converge, and Windows has 9. The limit of 10 lies between, and it stays recorded as missed. `one_answer.py` now lets the count differ by 2 from the recorded 9. It was 1, and the CI failed.
  The answer does not depend on it: on Linux the runs that converge agree within 0.008% in drag, as on Windows.
