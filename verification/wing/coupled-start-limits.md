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

## After the review

Written on 22 December 2026, after the first run and after one review of it. Nothing above is changed. The developer set what
follows, and the owner has not reviewed it.

**Corrections to what is said above.**

- **The identity check guards the fallback, not the standard start.** Both of its sides come from the new program: a case with
  both starts allowed, against the same case with the standard start alone. A change to the standard start itself would move
  both. So "the check is there to keep it so" in the Basis is wrong. That the standard start gives what the program gave before
  the change was checked once, against the program built from `main` (ab4ffde): the same lift, updates and shape factor at the
  printed precision on the development set, and the same output byte for byte on three coupled wings. After that it rests on
  the stored results of the other coupled checks, which `aero compare` shows unchanged. Values from `main` are not pinned here,
  because another compiler rounds differently.
- **The second set was not wholly unseen.** When this file was committed, the wings of NACA TN 1270 with roots of 18.4%, 20%,
  22.1% and 24% had been run at −2° with the new start (`tn1270-limits.md`, committed just before, in 7981984). So for four of the
  eight families it was roughly known whether such sections couple at low lift.
- **Continued from 1° lower: 8 of 24.** 24 cases that only the gentle start finds have a converged neighbour 1° lower. The
  continued run, which has the standard start's weight and counts, fails on 16 of them. The 8 that converge have shape factors
  up to 2.37, so the agreement within 0.002 is not tested nearer the edge.
- **The cause of the scatter in lift is not known.** The Basis calls it "a property of the iteration and not of the start
  alone". That was not shown. Of the 57 cases that either start finds alone, 45 agree within $10^{-5}$ and 10 differ by 0.0001
  to 0.00095. The gentle start's weight is half the standard one's, so the test on the change of lift between passes is about
  twice as loose for it.

**Floors, set after the data was seen.** Each of the three comparisons took the largest difference over a list of cases and
passed if the list was empty. They now need cases:

| Check | Limit | Kind |
|---|---|---|
| Each set: cases compared between the gentle start alone and the standard start | at least 1 | seen: 35 and 22 |
| Second set: cases compared between the gentle start and the run continued from 1° lower | at least 1 | seen: 8 of 24 |
| Second set: cases solved again for their lift that converge | at least 1 | seen: 12 of 13 |

Published without a limit, and new: the number of cases that have a converged neighbour 1° lower. The table also gains the
updates of the standard start alone, so that a run which stopped in its first pass can be told from one that did not.

**The cost, measured after the first run.**

- A strip that has not converged starts afresh on every pass of the wing, and a fresh start now tries both starts. Of the 95
  cases in the table that neither start finds, 75 take 109 to 247 updates.
- A strip that the gentle start found continues from its last displacement with the standard start's weight and counts. In a
  run that is not kept as a check, NACA 4418 at 0°, NACA 4420 at −2° and NACA 4415 at 4° continued from their own answers
  converge in 5 to 6 updates at the same incidence and in 20 to 37 at 0.02° more, and fail at 0.1° more.
- One incidence of 2.5-12-44,24 at −2° took 232 s in place of 23 s with the program built from `main`, in 13 passes of the
  wing in place of 4, with 28 strips of 80 failing in place of 50. Why the passes rose was not separated.
- The test `wing-tn1270` took 763 s, against 584 s before the change and before the two wings were added.

**Second run,** with the program and the script of cf67be7 and the floors above as committed in 29f66a0.

- No value of the first run changed: every row of the table is the same in every column it had.
- The floors are met: 35 and 22 cases compared between the gentle start alone and the standard start, 8 of 24 continued runs,
  and 12 of 13 cases solved for their lift.
- Of the 152 cases that the standard start does not find, it stopped in its first pass on 150: 69 of 70 on the development set
  and 81 of 82 on the second.

**Corrections after the second reading,** by the verifier of the review's fixes. Nothing above is changed.

- "45 agree within $10^{-5}$ and 10 differ by 0.0001 to 0.00095" leaves out two cases. 12 differ by more than $10^{-5}$: two
  by 0.000097, a NACA 0012 at −4° and at 4°, and ten by 0.00011 to 0.00095. The 57 cases are those that each start finds
  alone.
- "The test on the change of lift between passes is about twice as loose" for the gentle start was not shown: the mixing has
  a memory of eight passes, so the change between passes is not the weight times the residual. The cause of the scatter is
  not known.
- The roots meant under "not wholly unseen" are 14.7%, 18.4%, 20% and 22.1%, which are four of the eight families. The 24% root
  is in the development set.
- The timings under "The cost" were made once, on a machine that is often loaded, and are not kept as a check.
- The three sections continued from their own answers are each the last incidence that the gentle start finds on its section,
  with shape factors of 2.65 to 2.73, so 0.1° more may lie past any attached solution. Further from the edge, four of the 8
  continued runs that converge start from a neighbour that the gentle start found, 1° lower, at shape factors of 2.18 to 2.37.
- "Which `aero compare` shows unchanged" was written before the comparison was made. Made against the run before the change
  (`build/verification/tn1270`), it shows every row with a limit unchanged in every digit. Seven rows without a limit move in
  the eighth digit: the slopes and one angle of 2.5-8-44,16 with the linear reading and with the tangent tip, and the slopes
  of 3.5-8-44,14.7 with the tangent tip. On 2.5-8-44,16 the same strips fail in the end with both programs, the passes are the
  same, and the lift at −3° differs by 2e-9. That is what a strip gives that fails the standard start on a pass in between;
  the strip was not traced. The five rows of the area that couples at −2° change as `tn1270-limits.md` says.

## The cost of a strip that fails

Added on 22 December 2026 for [issue #103](https://github.com/khalilsb/Telltale/issues/103), and committed before any run that
is compared with the limits below. The developer set them, and the owner has not reviewed them.

**What changes.** Two rules. Neither changes the standard start, or a run continued from a given displacement.

1. *The gentle start gives up when it is stuck.* When a pass separates, the start goes back half way to the last displacement
   that stayed attached. It now stops when that leaves a step in which no speed changes by 0.001 of the free stream or more,
   and the true speed is not yet fully in. Before, it went on until it had gone back 100 times.
2. *A strip that couples for the first time does not damp the wing.* The wing halves the step of its passes when the change
   does not fall by 30% from one pass to the next, for good. A strip that couples late makes one large change, because it had
   its neighbours' incidence until then. A pass on which that happens no longer halves the step. Each strip can do this once.

**What had been seen when this was written.**

- *One wing,* 2.5-12-44,24 at −2°, with a program that wrote what each strip did on each pass. Of 52,938 updates of a section,
  44,002 were spent on runs that failed. The passes rose to 13 because one strip on each half coupled for the first time on the
  third pass and the step was halved; from then on each pass halved the change and no more. Three updates in a hundred went to
  strips whose continued run failed first.
- *Both sets above,* 209 cases, with a program that wrote every step. In the 57 cases that only the gentle start finds, the
  smallest step from which it went back was about 0.006, so about 0.003 after halving. In most of the 75 that fail after some passes it
  went down to $10^{-5}$ to $10^{-8}$, again and again. Replayed on those records, 0.001 takes the updates of the failures from
  9449 to 3182 and stops no run that converges. 0.003 stops none either, and 0.005 stops one.
- *The same wing with both rules:* 14,466 updates and 6 passes. The same strips fail, the area coupled is the same, and no
  strip's lift coefficient moves by more than $3.1\times10^{-6}$.

So the 0.001 was chosen on both sets above, and neither tests it.

*Corrected after the first run:* this list first said 54,438 updates, a sum that was wrong, and $1.6\times10^{-6}$, which was the
change of a strip's force and not of its coefficient. The 9449 is from the program that wrote every step. The one without that
output gives 9646, since four of the runs that fail take another path when the rounding differs. It said that the 44,002 were
spent on strips that fail. That is what the failed runs took; the strips that fail in the end took 42,762 of it. And the steps
were written with one digit, so whether 0.003 stops a run that converges is not settled. That 0.001 stops none of these is.

**Sections not run before.** Six families at −4° to 8° in steps of 1°, 78 cases, with the trip and transition length used above:

| Family | Camber | Thickness | Reynolds number |
|---|---|---|---|
| NACA 4416 | 4% at 0.4c | 16% | 3 million |
| NACA 4419 | 4% at 0.4c | 19% | 6 million |
| NACA 2420 | 2% at 0.4c | 20% | 5 million |
| NACA 0022 | none | 22% | 4 million |
| NACA 3516 | 3% at 0.5c | 16% | 2 million |
| NACA 6312 | 6% at 0.3c | 12% | 6 million |

**Wings not run with the change:** 2.5-8-44,24 and 3.5-12-44,22.1 at −4° and −2°, 2.5-12-44,24 at −4° and −1°, and 2.5-10-44,20 at
−1°, with the settings of `tn1270-limits.md`. All seven have strips that failed or could fail. Known before: the area that
couples at −2° (40% and 52%), and that one incidence of 2.5-10-44,20 couples 94.4% of its area.

| Check, new program against the one before the change | Limit |
|---|---|
| All 287 section cases: cases found before and not now | none |
| The same: a case found by both has another lift, incidence or number of updates | none |
| The 78 new cases: updates of the cases that neither program finds, new over old | below 0.6 |
| The seven wings: strips that coupled before and do not now | none |
| The seven wings: largest change of a strip's lift coefficient | below 0.0001 |
| The seven wings together: updates of the sections, new over old | below 0.5 |
| The seven wings, each: passes, new less old | at most 0 |

These compare two programs, so they are made once. Kept as checks at every run:

| Check | Limit | Where |
|---|---|---|
| Both sets above: updates of the cases that neither start finds, summed | at most 4000 | `coupled_start.py` |
| The three wings of NACA TN 1270 that couple in part, at −2°: passes | at most 10 | `tn1270.py` |

The limits of `tn1270-limits.md` and the values recorded there as known stand as they are.

**Basis.**

- *None lost, and nothing else moves.* A gentle start that is not stopped takes the same steps as before, so it can only be
  lost, not changed.
- *0.0001 in lift.* A wing stops when no strip's change is worth more than $10^{-5}$ of lift. A slower approach stops further
  from its end than a quick one, by at most a few times that.
- *0.6 and 0.5.* The replay gave 0.34 and the one wing 0.27. A wing with fewer failures has less to gain.
- *Seconds are not scored:* this machine is often loaded.

**What each result would mean.** A case that is lost means that 0.001 is too large, and it is reported as that; the value is not
tuned to the new cases. More passes on a wing would mean that the damping is needed when a strip joins.

### What the first run of these gave

Run on 22 December 2026, after the limits above were committed. One limit is not met.

| Check, new program against the one before the change | Result | Limit | Met |
|---|---:|---:|---|
| All 287 section cases: found before and not now | none | none | yes |
| The same: a case found by both, 157 of them, has another lift, incidence or number of updates | none | none | yes |
| The 78 new cases: updates of the cases that neither program finds | 1533 of 4490, 0.34 | below 0.6 | yes |
| The seven wings: strips that coupled before and do not now | none | none | yes |
| The seven wings: largest change of a strip's lift coefficient | $4.0\times10^{-9}$ | below 0.0001 | yes |
| The seven wings together: updates of the sections | 91,283 of 129,072, 0.71 | below 0.5 | **no** |
| The seven wings, each: passes, new less old | 0 | at most 0 | yes |

| Wing | Strips of 80 that fail | Updates before | Now | Ratio |
|---|---:|---:|---:|---:|
| 2.5-8-44,24 at −4° | 20 | 17,472 | 11,578 | 0.66 |
| 2.5-8-44,24 at −2° | 30 | 22,788 | 13,850 | 0.61 |
| 3.5-12-44,22.1 at −4° | 6 | 11,904 | 11,354 | 0.95 |
| 3.5-12-44,22.1 at −2° | 22 | 22,800 | 16,614 | 0.73 |
| 2.5-12-44,24 at −4° | 18 | 18,852 | 14,280 | 0.76 |
| 2.5-12-44,24 at −1° | 32 | 23,404 | 12,417 | 0.53 |
| 2.5-10-44,20 at −1° | 4 | 11,852 | 11,190 | 0.94 |

The old program does not write its updates. So the counts of the wings before the change, here and for the wing traced above, are
from the same algorithm in a build that also printed each run. As with the sections, a run that fails can take a slightly
different path there.

**Why 0.5 is missed.** This was worked out after the result. The strips that fail in the end take 30,820 updates in place of
67,337, a ratio of 0.46. The strips that couple took 48% of the updates before, and still take 98% of what they took. So even
failures that cost nothing would have left 0.47. The limit rested on the one wing traced, where 83% of the updates went to
runs that fail, over 13 passes. Each of these seven took 4 passes, before and after, so none of them shows that the second rule
helps. That is known on the traced wing only, and of the three checks of the passes kept in `tn1270.py` only the one on that wing
is known to fail without the rule.

**One run that converged is lost, on one pass.** The checks above compare the strips that couple in the end, and so they do not show
this; the review of the change found it. On 3.5-12-44,22.1 at −4° the gentle start of strips 35 and 44, one on each half,
converged on the first pass after going back 58 times. It now gives up there. Both strips couple on the second pass, at another
lift, and the wing ends at the same answer within $4\times10^{-9}$. These are two of the 275 gentle starts that converged on
the seven wings. By the rule above it means that 0.001 is too large for that run. Had it happened on the last pass, the strip
would have been reported as failed, and a wing whose other strips all couple would have lost its profile drag.

Nine sections like that strip were then run with both programs, with thicknesses of 21.50% to 21.54% and lifts of −0.012 to
−0.003. The same four converge with both. The other five fail with both, after steps down to $5\times10^{-6}$ or less. So whether
the start finds such a section is a matter of chance, with either rule.

The 0.001 and the limit stay as they were.

## After the change of transition, 31 December 2026

Transition [no longer feels its own switch](switch-limits.md). Cases whose layers turn turbulent ahead of the trip move. One more case of the first set is found, 65 of 105: the NACA 4412 at 8°, with a shape factor of 2.73 at the trailing edge. The lift from the two starts differs by up to 0.0011 in place of 0.00095, the incidence found for a lift is within 0.0080° in place of 0.0053°, and 9 of 24 continued runs converge in place of 8, within 0.00034 in place of 0.00067. Which limits are met does not change. The tables above are those of the first run.
