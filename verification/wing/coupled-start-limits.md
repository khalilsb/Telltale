# Limits for the start of the coupled section

Written on 22 December 2026 for [issue #100](https://github.com/khalilsb/Telltale/issues/100), and committed before
`coupled_start.py` was run. The developer set these limits, and the owner has not reviewed them.

## What the change is

A coupled section without a starting displacement begins with a wall speed that is gentler than the true one at the trailing
edge, and brings the true speed in step by step ([chapter 12](../../docs/theory/12-wing-strips.md#strips-that-change-the-lift)).
Until now there was one such start. If its first pass failed, the section was reported as failed. There are now two:

| | Standard start | Gentle start |
|---|---|---|
| The wall speed continues in a straight line from | 0.95c | 0.85c |
| The wake's speed | the true one from the first pass | brought in with the wall's, from the speed at the edge |
| Weight of the mixing | 0.5 | 0.25 |
| Times it may go back after a pass that separates | 20 | 100 |
| Updates at most | 80 | 400 |

The standard start is tried first. The gentle one is tried only if the standard one fails, and never on a run that was given a
starting displacement.

## What had been seen when this was written

The gentle start was chosen on a development set, so nothing measured on that set is a test of it.

- **The development set.** NACA sections with 0, 2% and 4% camber at 0.4c, 12%, 15%, 18%, 21% and 24% thick, at −4° to 8° in steps
  of 2°: 105 cases, at a Reynolds number of 4 million with a trip at 0.08c and a transition length of 0.01c.
- **On it,** the standard start finds 35 cases and the two starts together find 64. Most of the other 70 standard runs
  stopped in their first pass.
- **Variants that were tried on it** before the settings above were fixed: the line from 0.70c (3 cases fewer than from 0.85c
  at that stage) and from 0.95c with a gentle wake (21 fewer); no gentle wake (17 fewer); and a weight of 0.5 with 30 retreats
  and 200 updates (9 fewer than the settings above).
- **Runs continued from a converged neighbour** in steps of 0.25° and 0.05° of incidence, on NACA 4412, 4418, 4421, 4424 and 0018.
  They go on beyond the last case the gentle start finds: to a shape factor of 2.6 to 2.8 at the trailing edge, where the gentle
  start stops at 2.5 to 2.65. So the gentle start does not find every attached solution.
- **The lift depends a little on the start.** Between variants of the start, the converged lift of one case differed by up to
  0.0003, and by 0.0009 on NACA 4415 at −4°, where the lift is −0.009. These were read to four decimals.
- **Wings.** Three coupled wings whose strips all converge with the standard start give the same output, byte for byte, with the
  old program and the new. The tests `wing-coupled`, `semispan-wing-coupled`, `semispan-wing-thick`, `wing-thickness`,
  `wing-varying`, `wing-strips` and `wing-tn1270` pass, and no scored number of theirs changed.

## The second set, not run before

Eight families, each at −4° to 8° in steps of 1°, with a trip at 0.08c and a transition length of 0.01c:

| Family | Camber | Thickness | Reynolds number |
|---|---|---|---|
| NACA 4414.7, 4418.4, 4420 and 4422.1, the roots of NACA TN 1270 | 4% at 0.4c | 14.7%, 18.4%, 20%, 22.1% | 4 million |
| A mean line with its top further forward | 3% at 0.3c | 17% | 4 million |
| NACA 6414 | 6% at 0.4c | 14% | 4 million |
| NACA 4415 at a low Reynolds number | 4% at 0.4c | 15% | 1 million |
| NACA 0018 at a high Reynolds number | none | 18% | 10 million |

None of these sections or Reynolds numbers was run before this file was committed. They are not far from the development set:
the four roots lie between its sections.

## Limits

| Check | Limit | Kind |
|---|---|---|
| Development set: a case that the standard start finds has the same lift and the same number of updates with both starts allowed | exactly | by construction |
| Development set: cases found with both starts allowed | at least 60 of 105 | seen: 64 |
| Second set: the same identity | exactly | by construction |
| Second set, each family: incidences that fail between two that converge | none | not seen |
| Second set, each family in which the standard start fails somewhere: the largest shape factor at the trailing edge among the cases found | at least 2.3 | not seen |
| Both sets: lift with the gentle start alone, less the lift with the standard start, where both converge | within 0.002 | seen: up to 0.0009 between variants |
| Second set, NACA 4418.4 and the 3% mean line: the incidence found for the lift of a converged case, less that case's incidence | within 0.02° | not seen |
| Second set: lift of a case found by the gentle start, less the lift of the same case continued from its converged neighbour 1° lower | within 0.002 | seen: equal to four decimals on NACA 4412 at 4° |

Published without a limit: the number of cases each start finds in each family, the largest shape factor at the trailing edge
that each start reaches, and the number of updates.

## Basis

- **Identity.** The standard start's code path is unchanged and is run first, so its answers cannot change. The check is there to
  keep it so.
- **60 of 105.** A floor under what was seen, so that a later change to the start cannot lose cases unnoticed.
- **No holes.** A strip that fails between two that converge is bridged by the wing, but it would mean that the start depends on
  chance. On the development set the cases found form one stretch of incidences in every section.
- **2.3.** The standard start stops at a shape factor of 2.0 to 2.25 at the trailing edge. The gentle one reached 2.2 to 2.65 on
  the development set in steps of 2°, where the last case found can lie well short of the last one that could be. 2.3 says that
  the gain carries over to other sections; it is low enough to allow for the step of 1°.
- **0.002 in lift, 0.02°.** Twice the largest difference seen between starts. A lift of 0.002 is 0.018° of incidence. The
  tolerance of one converged run is $10^{-5}$ in lift between passes, so this difference is a property of the iteration and not
  of the start alone ([issue #86](https://github.com/khalilsb/Telltale/issues/86)).

## What is not checked

- Free transition. The failures of issue #100 with free transition are of another kind, at the onset, and this start does not
  address them.
- Whether the attached layers are right near their limit. The second set says where the start finds an answer, not whether a
  real section is still attached there.

## First run

On 22 December 2026, with the limits above as committed in 1635af6.

| Check | Result | Limit | Met |
|---|---:|---:|---|
| Development set: cases of the standard start that change when the gentle start is allowed | 0 | exactly | yes |
| Development set: cases found with both starts allowed | 64 of 105, the standard start alone 35 | at least 60 | yes |
| Second set: the same identity | 0 | exactly | yes |
| Second set: incidences that fail between two that converge | 1, in one family | none | **no** |
| Second set: largest shape factor at the trailing edge among the cases found, lowest family | 2.39 | at least 2.3 | yes |
| Lift with the gentle start alone less with the standard start: development set, 35 cases | 0.00044 | 0.002 | yes |
| The same: second set, 22 cases | 0.00095 | 0.002 | yes |
| Incidence found for the lift less the incidence, 12 cases | 0.0053° | 0.02° | yes |
| Lift from the gentle start less continued from 1° lower, 8 cases | 0.00067 | 0.002 | yes |

Each family of the second set, at 13 incidences:

| Family | Found by the standard start | Found with both | Largest shape factor found |
|---|---:|---:|---:|
| NACA 4414.7 | 5 | 9 | 2.59 |
| NACA 4418.4 | 0 | 4 | 2.59 |
| NACA 4420 | 0 | 3 | 2.73 |
| NACA 4422.1 | 0 | 1 | 2.78 |
| 3% camber at 0.3c, 17% thick | 4 | 9 | 2.71 |
| NACA 6414 | 2 | 5 | 2.53 |
| NACA 4415, 1 million | 1 | 6 | 2.58 |
| NACA 0018, 10 million | 10 | 13 | 2.39 |

- **The limit that is not met.** The 3% mean line fails at 4° and converges at 3° and 5°, with shape factors of 2.45 and 2.71.
  So near its edge the gentle start can fail where an answer exists. The result is recorded as known in `coupled_start.py`, and a
  change in it fails the test.
- **Largest shape factor found:** 2.25 with the standard start and 2.65 with the gentle one on the development set, 2.26 and
  2.78 on the second set.
- **Updates:** up to 43 with the standard start, and up to 355 for a case that the gentle start finds.
- **Solved again for the lift,** 12 of 13 cases converge. The one that does not is the 3% mean line at 5°.
- **Continued from 1° lower,** 8 of the gentle start's cases have a neighbour from which the continued run converges.
- The second set has 104 cases: the standard start finds 22 and the two together 50.
