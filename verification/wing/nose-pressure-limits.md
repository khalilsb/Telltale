# Limits for the cause of the wrong pressure at the nose

Written on 24 December 2026, before any of the runs below. **Not reviewed by the owner.**

On the [wing on cut cells](../../docs/decisions/wing-cut-cells.md#the-pressure-at-the-nose) the pressure on the first 10% of the chord changes with the grid.
Known before this was written: the size of these changes on the turboprop-like wing, and that leaving out fewer cells in the fit does not help.

## The suspect

The speed on the wall comes from a quadratic polynomial through the solution $r$ in the cells within two cells of a piece of wall. The flow around a round nose of radius $R$ has a square-root
singularity $R/2$ inside it ([chapter 5](../../docs/theory/05-leading-edge.md)). On these grids that is 0.3 to 2.3 cells, so the polynomial cannot follow the flow. If so, the solution in the cells is right and only the reading of it is wrong.

## Tests

**A section, where the exact flow is known.** The program with `section=1`, NACA 0012 and NACA 0018, 64 and 128 cells per chord. The streams along $x$ and along $z$ without circulation are looked at one by one. Every flow around the nose is a sum of the two.
Their exact potential comes from a two-dimensional panel method with enough panels that halving them changes nothing below. The error is that of the speed $|\mathbf u|$ on the pieces of wall in the first 10% of the chord, root mean square
weighted by their area, over the root mean square of the exact speed there. It is found with four fits through the same cells:

| | $r$ from the program | $r$ exact |
|---|---|---|
| The program's fit | A | B |
| The same fit with square-root coordinates across the nose, nothing else changed | C | D |

**The turboprop-like wing** at 4°, 64 against 128 cells, inboard of 90% of the semispan: the change of the pressure coefficient at the same place on the chord, root mean square over the pieces in the first 10%, with the program's fit and with square-root coordinates.

## Limits

| Check | Limit |
|---|---:|
| The fit repeated outside the program against the program's own speed, largest difference | $10^{-6}$ |
| **The solution is not the cause:** B over A, in every one of the eight cases | 0.8 to 1.25 |
| **The singularity is the cause:** D over B, in every case | 0.2 at most |
| **It is also what matters in practice:** C over A, in every case | 0.33 at most |
| The change on the turboprop-like wing, square-root coordinates over the program's fit | 0.33 at most |

The cause counts as found if all of them are met. If one is missed, it stays in the table as missed, and the text says what it leaves open.

This looks for a cause. It does not change the program's fit. A change would alter results that were scored before, so the owner decides on it.

## A mistake in the test, found at the first score

The first two sections (64 cells) gave B over A from 1.1 to 2.3 and D over B from 0.39 to 0.97: the exact values seemed to be worse than the program's. The mistake was in the exact values. In 14% and 20% of the cells in the fits the
centre lies inside the wing. The program's $r$ there continues the flow outside through the wall. The panel method gave the flow inside its polygon, which is another one. In the cells with their centre outside, the program and the panel
method agreed (root mean square over one cell 0.003 to 0.056 of the speed of the stream).

The exact $r$ at a centre inside the wing is now that of the outer flow continued through the wall. The wall is a streamline, so the potential at a point inside is the potential at its mirror image in the wall. With the upper side written as
$Z(\sigma)=\sigma^2+i\,T(\sigma)$, a polynomial in $\sigma=\sqrt x$, the mirror image of $Z(\sigma)$ is $Z(\bar\sigma)$. The limits, the fits, the cells and the program's values stay as they were.

First numbers, not used: stream along $x$ and along $z$.

| Case at 64 cells | A | B | C | D |
|---|---:|---:|---:|---:|
| NACA 0012, along $x$ | 0.140 | 0.155 | 0.032 | 0.060 |
| NACA 0012, along $z$ | 0.148 | 0.243 | 0.070 | 0.105 |
| NACA 0018, along $x$ | 0.113 | 0.191 | 0.009 | 0.121 |
| NACA 0018, along $z$ | 0.053 | 0.121 | 0.024 | 0.117 |

A and C do not use the exact values in the cells, so they stay valid. C over A for the stream along $z$ is 0.47 and 0.45 there, above the limit of 0.33.

## A second suspect, written before it was tested

With the corrected exact values the sections gave B over A from 0.95 to 1.00, so the solution is not the cause. D over B was 0.04 to 0.22 for the stream along $x$ and 0.19 to 0.58 along $z$, against the limit of 0.2: something besides the
singularity is left. The wing had not been scored yet.

In a cell the wall is one flat piece, and its middle lies inside the curved wall, by up to $h^2/8R$ for a cell of size $h$. The fit gives the speed at that place, on the continued flow, where it is higher than on the wall by about that distance over $R$. For the four
sections $h^2/8R^2$ is 12%, 3%, 2% and 0.6%, and D for the stream along $z$ was 8.2%, 2.3%, 2.8% and 0.6%. That fits, but it was seen before this was written, so it is no test.

The test: the piece's place and normal are replaced by those of the nearest point of the real wall, and nothing else is changed.

| | $r$ from the program | $r$ exact |
|---|---|---|
| Square-root coordinates, at the real wall | E | F |
| The program's fit, at the real wall | G | |

| Check, in every one of the eight cases | Limit |
|---|---:|
| F over B | 0.2 at most |
| E over A | 0.33 at most |

G has no limit. It shows how much the place does by itself.

## Result

All numbers are in [the results table](../../prototypes/amrex-wing/nose-results.csv), made by `prototypes/amrex-wing/nose.py`. Error of the speed on the first 10% of the chord, in %:

| Section, cells, stream | A | B | C | D | E | F | G |
|---|---:|---:|---:|---:|---:|---:|---:|
| NACA 0012, 64, along $x$ | 14.0 | 13.8 | 3.2 | 3.1 | 1.3 | 1.1 | 12.5 |
| NACA 0012, 64, along $z$ | 14.8 | 14.2 | 7.0 | 8.2 | 1.4 | 0.3 | 18.6 |
| NACA 0012, 128, along $x$ | 7.2 | 6.9 | 1.0 | 0.5 | 1.6 | 0.2 | 7.2 |
| NACA 0012, 128, along $z$ | 5.2 | 5.0 | 2.8 | 2.3 | 1.2 | 0.5 | 5.7 |
| NACA 0018, 64, along $x$ | 11.3 | 11.2 | 0.9 | 0.8 | 1.0 | 0.9 | 11.2 |
| NACA 0018, 64, along $z$ | 5.3 | 5.3 | 2.4 | 2.8 | 0.8 | 1.2 | 5.2 |
| NACA 0018, 128, along $x$ | 3.2 | 3.0 | 0.2 | 0.1 | 0.4 | 0.2 | 3.2 |
| NACA 0018, 128, along $z$ | 3.1 | 3.1 | 0.6 | 0.6 | 0.4 | 0.3 | 3.2 |

| Check | Result | Limit | Met |
|---|---:|---:|---|
| The fit repeated outside the program, largest difference | $5\times10^{-13}$ | $10^{-6}$ | yes |
| B over A | 0.95 to 1.00 | 0.8 to 1.25 | yes |
| D over B, along $x$ | 0.04 to 0.22 | 0.2 | **3 of 4** |
| D over B, along $z$ | 0.18 to 0.58 | 0.2 | **1 of 4** |
| C over A, along $x$ | 0.08 to 0.23 | 0.33 | yes |
| C over A, along $z$ | 0.19 to 0.54 | 0.33 | **1 of 4** |
| The turboprop-like wing, change from 64 to 128 cells, C over A | 0.24 | 0.33 | yes |
| Second suspect, F over B | 0.02 to 0.22 | 0.2 | **7 of 8** |
| Second suspect, E over A | 0.09 to 0.23 | 0.33 | yes |

**By the rule above the singularity alone does not count as the cause,** because limits were missed. The two suspects together leave 9% to 23% of the error, within their limit. One of the eight cases with exact values stays above its limit, 0.22 against 0.2. What is left was not looked into.

The second suspect was not tested on the turboprop-like wing.

The owner chose to build the better fit in. Its checks are in [another file](nose-fit-limits.md).
