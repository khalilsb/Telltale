# Limits for the cause of the drag error on the wing with sweep, twist and dihedral

Written on 24 December 2026, before the runs below. **Not reviewed by the owner.**

With [the better fit at the nose](nose-fit-limits.md) the drag from the pressure of the [wing on cut cells](../../docs/decisions/wing-cut-cells.md#a-better-fit-at-the-nose) with 20° of sweep, −4° of twist and 5° of dihedral is 0.00042 above its induced drag at 128 cells per chord, 23% of it. The limit was 10%.

## What was seen in stored output, before this was written

Forces over the area and the pressure of the stream, times $10^{-4}$. The wake lies along the chord line of the root, so the force along that line should be the induced drag minus the lift times $\sin 4°$, and the force across it the lift times $\cos 4°$.

| Case, new fit | Along the chord, 64 cells | 128 | Across, 64 | 128 |
|---|---:|---:|---:|---:|
| Section NACA 0012, 4° | −17.6 | −1.9 | 0.6 | −8.0 |
| Straight wing, 4° | −23.5 | −1.0 | −13.5 | −20.3 |
| Sweep, twist and dihedral | +2.3 | +4.2 | 3.9 | 1.1 |
| Turboprop-like wing | +0.7 | +3.2 | −15.0 | −11.9 |

So the error of the drag is one of the force along the chord. On the section, where the pressure is known everywhere, most of it is on the first 1% of the chord: −15 on the upper side and +2 on the lower at 64 cells, −7 and +4 at 128. With the exact speed on the same flat pieces of wall the force along the chord is still off by −10 at 64 cells and −1.2 at 128.

## Suspects

1. **One of the three angles,** by something in the method: the slanted grid, the start of the sheet, the root or the tip.
2. **The place of the nose in its cell.** Few pieces of wall make up the nose, and their errors cancel in part. On a section or a straight wing every row of cells cuts the nose in the same way. On a swept wing every row cuts it in another way. Then the small error of the straight wing is luck, and that of the swept wing is the mean.

## Tests

**A. One angle at a time:** wings of aspect ratio 6, NACA 0012, at 4°, with 20° of sweep only, −4° of twist only, 5° of dihedral only, from formulas, at 64 and 128 cells, with the settings of the wing with all three.

**B. The section at eight places in the grid,** an eighth of a finest cell apart, at 64 and 128 cells, at 4°.

$E$ is the error of the force along the chord at 128 cells.

| Question | Rule |
|---|---|
| Does an angle bring the error? | Yes, if $E$ of the wing with it alone is more than $2\times10^{-4}$ above the straight wing's $-1.0\times10^{-4}$. It is the cause by itself, if that is two thirds of the $5.2\times10^{-4}$ or more |
| Does the place in the cell matter as much as the error that is looked for? | Yes, if $E$ of the section changes by $4\times10^{-4}$ or more over the eight places |
| Does the nose explain the error of the swept wing? | Yes, if in addition the mean of $E$ over the eight places is $+2\times10^{-4}$ or more. If the mean is nearer to 0, the place only explains the straight wing's number, and the swept wing's error needs another cause |

If no rule is met, the cause stays open, and the text says so.
