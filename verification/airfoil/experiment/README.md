# NACA 0012 measurements

These files are copied unchanged from the NASA Turbulence Modeling Resource
(<https://tmbwg.github.io/turbmodels/naca0012_val.html>, NACA 0012 validation case).
They are United States government work.

| File | Source | Conditions |
|---|---|---|
| `CLCD_Ladson_expdata.dat` | Ladson, NASA TM 4074, 1988 | Re = 6 million, M = 0.15, grit strips 0.01c wide at x/c = 0.05 on both surfaces; No. 80, 120 and 180 grit |
| `CP_Ladson.dat` | Ladson, Hill and Johnson, NASA TM 100526, 1987 | M = 0.3; tripped at Re = 3 and 9 million, free transition at 6 million; aspect ratio 1.33 |
| `CP_Gregory_expdata.dat` | Gregory and O'Reilly, R&M 3726, 1970 | Re = 2.88 million, low speed, tripped; upper surface only, digitized from a photocopy |

The trip position comes from the text of TM 4074 (NTRS 19880019495): "carborundum strips
were applied to both the model upper and lower surfaces at the 0.05c station. The strips
were about 0.01c in width."

## Which points are held back

This split was chosen and committed before any Telltale result was compared with these
data. Points in the development set may be run as often as needed while the comparison is
built. Held-back points are run once, after the comparison code and every model setting are
frozen, and their signed errors are published whatever they are, failed runs included.

**Development set**

- Ladson 1988, No. 80 grit: α = −4.04, −2.14, −0.05, 2.05, 4.04. Lift and drag.
- Gregory and O'Reilly 1970: α = 0. Upper-surface pressure.

**Held back**

- Ladson 1988, No. 80 grit: α = 6.09, 8.30.
- Ladson 1988, No. 120 and No. 180 grit: every point with |α| ≤ 8.3. Lift and drag.
- Ladson, Hill and Johnson 1987, Re = 9 million, tripped: α = 0.021. Pressure on both
  surfaces.

The three grit sizes repeat the same conditions, so their spread at one angle is the
measurement scatter. It sets the floor for any claim of agreement.

## Settings frozen before the held-back run

- Mach number: the model is incompressible. Errors are given both raw and after a
  Prandtl–Glauert correction, 1/√(1−M²): 1.1% at M = 0.15, 4.8% at M = 0.3.
- Reynolds number: matched to each data set.
- Trip: at x/c = 0.05 on each side, with the 0.01c transition length used in chapter 8
  (Ladson's strips are 0.01c wide). The Gregory data file does not give a trip position,
  so the same one is used there. At 0° it barely affects pressure.
- Grid and domain: whatever the development set settles on, recorded with the results.
