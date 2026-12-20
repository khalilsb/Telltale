# Wing, tail and fin

`aero-aircraft` solves several lifting surfaces that feel each other, such as a wing, a tailplane and a fin. Each is a vortex lattice like that
of [`aero-wing`](wing.md). [Chapter 13](../theory/13-several-surfaces.md) explains the method and shows how it was checked.

It computes inviscid loads at low speed. Thickness, boundary layers and a Mach number are not available with several surfaces yet. Fuselage,
nacelles and propellers are not in it either. **Do not use it for design decisions.** The lattice's load on a measured wing is still about 7% too
high for a reason we do not know ([chapter 10](../theory/10-validation.md)), and no tail has been compared with measurements.

```powershell
.\build\msvc\Release\aero-aircraft.exe --case examples\aircraft.json --out build\aircraft.json
```

`--out -` writes the result to the screen instead.

![Loads of a wing, a tailplane and a fin, in straight flow and in sideslip](../figures/aircraft-loads.png)

## The case file

[examples/aircraft.json](../../examples/aircraft.json) has roughly the proportions of a regional turboprop with a T-tail, in metres:

```json
{
  "surfaces": [
    {
      "name": "wing",
      "sections": [
        {"y": 0, "chord": 2.57},
        {"y": 4.9, "chord": 2.57},
        {"y": 12.28, "x_leading": 0.3, "z": 0.32, "chord": 1.41, "twist": -2}
      ],
      "camber": {"maximum": 0.02, "position": 0.4},
      "setting": 2,
      "lattice": {"chordwise": 4, "spanwise": 40}
    },
    {
      "name": "tailplane",
      "sections": [{"y": 0, "chord": 2.0}, {"y": 3.65, "x_leading": 0.4, "chord": 1.2}],
      "position": [13.6, 0, 4.0],
      "lattice": {"chordwise": 4, "spanwise": 20}
    },
    {
      "name": "fin",
      "sections": [{"y": 0, "chord": 3.6}, {"y": 4.5, "x_leading": 1.8, "chord": 2.1}],
      "position": [11.8, 0, -0.5],
      "vertical": true,
      "lattice": {"chordwise": 4, "spanwise": 12}
    }
  ],
  "moment_reference": [0.64, 0, 0],
  "alpha": [0, 2, 4]
}
```

Axes: $x$ downstream, $y$ to the right tip, $z$ up. Use any length unit; the free-stream speed is 1. Unlike `aero-wing`, the program refuses a field
that it does not know. `schemas/aircraft.schema.json` describes the format.

| Field | Meaning |
|---|---|
| `surfaces` | The lifting surfaces, at least one |
| `name` | Its name in the result. No two may be the same |
| `sections` | The right half, from the root to the tip, with the fields `y`, `x_leading`, `z`, `chord`, `twist` and `camber` of [`aero-wing`](wing.md#the-case-file). The left half is the mirror image |
| `camber` | NACA four-digit mean line, with `maximum` and `position`, of every section without its own. Default flat |
| `lattice` | Panels: `chordwise`, `spanwise` and `spacing`, as in `aero-wing`. Default 4 by 40 |
| `position` | Where the origin of the surface's own axes lies. Default the origin |
| `setting` | Setting angle in degrees about the surface's own $y$ axis, nose up positive. It adds to the incidence. On a fin, positive turns the nose to the left. Default 0 |
| `vertical` | `true` for a fin. It then has only the half given by `sections`, with `y` as the height, and `spanwise` may be odd. Default `false` |
| `circulation` | Prescribe the circulation of every panel instead of solving for it, the leading-edge row first, each row from the left tip or the fin's root. For all surfaces or for none, with a single `alpha` |
| `alpha` | Incidence in degrees, one value or a list |
| `beta` | Sideslip in degrees, positive with the wind from the right. Default 0 |
| `reference` | The `area`, `chord` and `span` that all coefficients use. Default those of the first surface |
| `moment_reference` | Point the moments are taken about. Default the origin. For trim and stability, give the centre of gravity |
| `derivatives` | `true` adds the change of all loads per degree, and the neutral point, at every incidence. Default `false` |
| `trim` | Find the trimmed state, with the name of the `surface` to turn and the `lift` coefficient to reach. See [below](#stability-and-trim) |

**Choosing panels.** If a fin carries a tailplane, let the fin's tip end on it: here the top of the fin lies on the tailplane's middle. A wake that passes close to another
surface needs strips that are not much wider than the distance between them. Double the number of strips to see whether the result still changes.

## The result

Rounded, and cut to the last incidence, the wing and its first strip:

```json
{"schema_version": "1.0",
 "reference": {"area": 54.53, "chord": 2.220, "span": 24.56, "point": [0.64, 0.0, 0.0]},
 "geometry": [{"name": "wing", "span": 24.56, "area": 54.53, "mean_chord": 2.220, "chordwise": 4, "spanwise": 40}, "..."],
 "points": [{"alpha": 4.0, "beta": 0.0,
             "far_field": {"lift": 0.7146, "drag": 0.01473, "side": 0.0},
             "near_field": {"lift": 0.7148, "drag": 0.01429, "side": 0.0},
             "moment": [0.0, -0.2408, 0.0],
             "surfaces": [{"name": "wing",
                           "near_field": {"lift": 0.6839, "drag": 0.01297, "side": 0.0},
                           "moment": [0.0, -0.0506, 0.0],
                           "strips": [{"at": [0.310, -12.261, 0.309], "chord": 1.413, "circulation": 0.04321}, "..."]}, "..."]}]}
```

- `far_field` holds lift, induced drag and side force of everything together, from all wakes far downstream. **Use these** for the whole aircraft.
- `near_field` holds the forces on the lattice, for each surface and in total. The far field gives no force for a single surface, so the parts
  come from here.
- `moment` holds the moments about `moment_reference`, around $x$, $y$ and $z$, with the signs of `aero-wing`: right wing up, nose up and nose left are positive.
- `strips` gives the middle of each strip's leading edge, its chord and its circulation. Its lift coefficient is $2\,G/(U\,c)$.

## What the surfaces do to each other

The example at 4°, with its moments about a point near the wing's quarter chord:

| | Lift | Pitching moment |
|---|---:|---:|
| Wing alone | 0.6832 | −0.0506 |
| Tailplane and fin alone | 0.0584 | −0.3606 |
| Wing, with the others there | 0.6839 | −0.0506 |
| Tailplane, with the others there | 0.0310 | −0.1902 |
| All together | 0.7148 | −0.2408 |

The wing's downwash takes 47% of the lift off the tailplane. From 0° to 4° the tailplane's lift grows by 75% of what it would
alone. In the other direction the effect is small: the tail changes the wing's lift by 0.1%.

In 5° of sideslip the fin carries a side force of −0.0495 and turns the nose into the wind: the yawing moment is −0.0254. Part of its load
carries over to the tailplane on top of it, which then lifts more on the side the wind comes from. That is the jump in the picture.

## Stability and trim

Add two fields to the case:

```json
"derivatives": true,
"trim": {"surface": "tailplane", "lift": 0.5}
```

Each point then also has `derivatives` and `neutral_point`, and the result has `trim`. For the example at 4°, rounded and cut:

```json
"points": [{"derivatives": {"alpha": {"far_field": {"lift": 0.0997, "drag": 0.0042, "side": 0.0}, "near_field": {"...": 0}, "moment": [0.0, -0.0670, 0.0]},
                            "beta": {"far_field": {"lift": 0.0, "drag": 0.0, "side": -0.0099}, "near_field": {"...": 0}, "moment": [0.0015, 0.0, -0.0051]},
                            "setting": {"wing": {"...": 0}, "tailplane": {"...": 0}, "fin": {"...": 0}}},
            "neutral_point": {"x": 2.141, "behind_reference": 0.676}}],
"trim": {"surface": "tailplane", "setting": -1.215, "passes": 4, "point": {"alpha": 2.034, "...": 0}}
```

- `derivatives` holds the change of the loads **per degree** of incidence, of sideslip, and of the setting of each surface.
- `neutral_point` gives its $x$, and how far it lies behind `moment_reference` in units of the reference chord. If `moment_reference` is the centre of gravity, the second number is the
  static margin. Positive is stable.
- `trim` gives the `setting` of the surface, the number of solutions Newton's method needed, and the loads of the trimmed aircraft in `point`. The far-field lift is the one that
  was asked for. `alpha` in the case has no effect on it.

In sideslip, a stable aircraft turns its nose into the wind and rolls away from it. With the wind from the right that is a negative `moment[2]` and a positive `moment[0]` in `beta`, as in the example.

![Pitching moment against lift with and without a tail, and the tail setting that trims the aircraft](../figures/aircraft-stability.png)

**The margin is too large.** The fuselage, the nacelles and the propellers move the neutral point forward, and they are missing. The program turns the whole tailplane. An elevator
would need a larger angle for the same moment. Both fields are refused together with a prescribed `circulation`.

## Limits of the model

- No thickness, layers or Mach number, and no stall. A fin at large sideslip separates; the lattice does not know.
- The wakes are straight and follow the free stream. A real wake sinks behind the wing and rolls up at its ends, so the
  height at which it passes the tail is only approximate.
- The fuselage is missing. It carries load across the middle of the wing, blocks the foot of the fin and makes the aircraft less stable.
- Propellers are missing. Their slipstream changes the flow at the wing and the tail.
- No measurement has been compared with it.
