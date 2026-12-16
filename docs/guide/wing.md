# Finite wings

`aero-wing` computes the loads of a finite wing with a vortex lattice: span loading,
lift, induced drag, moments and root bending. It is inviscid, has no thickness and no
compressibility. [Chapter 11](../theory/11-finite-wings.md) derives it and shows how it
was checked.

```powershell
.\build\msvc\Release\aero-wing.exe --case examples\wing.json --out build\wing.json
```

`--out -` writes the result to the screen instead.

![Lattice and wake of a cranked wing](../figures/wing-lattice.png)

## The case file

[examples/wing.json](../../examples/wing.json) is a tapered wing of span 11 with 2% camber,
2° of washout and a little sweep and dihedral:

```json
{
  "sections": [
    {"y": 0, "x_leading": 0, "z": 0, "chord": 1.6, "twist": 0},
    {"y": 5.5, "x_leading": 0.15, "z": 0.2, "chord": 1.0, "twist": -2}
  ],
  "camber": {"maximum": 0.02, "position": 0.4},
  "lattice": {"chordwise": 6, "spanwise": 40},
  "alpha": [0, 2, 4, 6],
  "moment_reference": [0.33, 0, 0]
}
```

Axes: $x$ downstream, $y$ to the right tip, $z$ up. Use any length unit; the free-stream speed
is 1. `aero-wing` ignores fields it does not know, so a misspelled optional field silently
takes its default. Check a new case against `schemas/wing.schema.json`, which rejects them:

```powershell
python -m pip install jsonschema
python -c "import json, jsonschema; jsonschema.validate(json.load(open('examples/wing.json')), json.load(open('schemas/wing.schema.json')))"
```

It prints nothing when the case is valid.

| Field | Meaning |
|---|---|
| `sections` | The right half-wing, from the root to the tip, with `y` increasing. The left half is the mirror image. Between sections everything varies linearly with `y` |
| `y` | Span position of a section, 0 at the root |
| `x_leading` | Leading edge, downstream. Sweep is `x_leading` growing with `y`. Default 0 |
| `z` | Leading-edge height. Dihedral is `z` growing with `y`. Default 0 |
| `chord` | Chord. Zero is allowed only at the tip |
| `twist` | Incidence of the section in degrees, nose up positive, about its leading edge. Default 0 |
| `camber` | NACA four-digit mean line on every section. Default flat |
| `maximum` | Maximum camber / chord: 0.02 for a NACA 24xx |
| `position` | Its position / chord: 0.4 for a NACA 24xx. Default 0.4 |
| `lattice` | Panels. Default 4 chordwise and 40 spanwise, cosine spacing |
| `chordwise` | Panels along each chord, evenly spaced |
| `spanwise` | Strips across the whole span, an even number, for cosine spacing |
| `spacing` | `cosine` (default): strips narrow towards the tips. `sections`: one strip between each pair of sections, and `spanwise` is ignored. Add intermediate sections to refine |
| `alpha` | Incidence in degrees, one value or a list |
| `beta` | Sideslip in degrees, positive with the stream going from the right tip to the left. Default 0 |
| `moment_reference` | Point the moments are taken about. Default the origin |
| `circulation` | Prescribe the circulation of every panel instead of solving for it, row by row from the leading edge, each row from the left tip. Needs a single `alpha` |
| `panels` | Also write every panel. Default false |

## The result

Rounded, and cut to the third incidence and the first strip:

```json
{"schema_version": "1.0",
 "geometry": {"span": 11.0, "area": 14.297, "mean_chord": 1.2998, "aspect_ratio": 8.463, "chordwise": 6, "spanwise": 40},
 "points": [{"alpha": 4.0, "beta": 0.0,
             "far_field": {"lift": 0.4112, "drag": 0.006420, "side": 0.0},
             "near_field": {"lift": 0.4113, "drag": 0.006216, "side": 0.0},
             "span_efficiency": 0.9906, "moment": [0.0, -0.0753, 0.0], "root_bending": 0.04274,
             "strips": [{"y": -5.4915, "chord": 1.0009, "circulation": 0.01522, "lift": 0.000727}, "..."]}, "..."]}
```

- `far_field` holds lift, induced drag and side force from the Trefftz plane, as coefficients on
  the projected area. **Use these.**
- `near_field` holds the same from the forces on the lattice. Its drag converges to the
  far-field drag slowly, and in general only if the chordwise and spanwise panels are refined
  together. The difference between the two shows how fine the lattice is.
- `span_efficiency` is $e=C_L^2/(\pi A C_{D_i})$ from the far field.
- `moment` holds the moments about `moment_reference`, around $x$, $y$ and $z$ by the
  right-hand rule. Roll is positive with the right wing up, pitch nose up and yaw nose left.
  Roll and yaw have the opposite sign to the usual body-axis $C_l$ and $C_n$. Pitch is on the
  mean chord $S/b$, the other two on the span.
- `root_bending` is the bending moment of the right half about the root, on
  $\tfrac12\rho U^2 S b$, positive tip up. An elliptic load gives $C_L/(3\pi)$.
- `strips` gives each strip's span position, chord, total circulation and near-field lift
  (force / $\tfrac12\rho U^2$, per strip). Summed and divided by the area, the strip lifts give
  the near-field lift coefficient. The section lift coefficient is
  $2\,G/(U\,c)$ with $G$ the strip's `circulation`.
- With `"panels": true`, `panels` gives each panel's control point, normal, area, bound
  vortex, circulation and pressure jump $C_{p,\text{lower}}-C_{p,\text{upper}}$.

## Choosing the lattice

- Spanwise strips set the span loading and the induced drag. On an elliptic wing of aspect
  ratio 8, 40 strips of 4 panels give $e$ within 0.04% of 160 strips.
- Chordwise panels matter for camber and the pitching moment. Four to eight are
  usually enough. One panel does not see the camber at all.
- To bring the near-field drag to the far-field drag, refine the chord with the span. With 4
  chordwise panels, adding strips alone leaves it about 1% low on an elliptic wing and more
  than 2% low on the cranked wing above. Doubling both counts together closes the gap.
- Keep panels from becoming much narrower in span than they are long in chord on wings with
  dihedral. With one chordwise panel and hundreds of strips, their near-field lift drifts away
  from the far-field lift, by 0.5% at 320 strips on the cranked wing above.
- `aero-wing` takes at most 8,192 panels, because the matrix is dense.

## Known limits

- No thickness, viscosity or compressibility. The drag is induced drag only.
- The wake is straight along the free stream. It does not roll up.
- Against one measured wing, a rectangular NACA 0012 of aspect ratio 5.9, the section load has
  a median error of 6% in the scored runs at 60 psf, nearly always too high, and at most 15.5%.
  The error is larger at lower speed, up to 30% at 15 psf. At 99% of the semispan the load is
  a third to a half too low
  ([chapter 10](../theory/10-validation.md#the-naca-0012-semispan-wing)).
- Wind-tunnel walls are not part of `aero-wing`. For a closed rectangular tunnel,
  `aeroflow.tunnel` in Python gives the incidence they add.
