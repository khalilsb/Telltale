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
