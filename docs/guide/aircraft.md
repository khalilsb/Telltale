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
      "sections": [{"y": 0, "chord": 3.6}, {"y": 4.5, "x_leading": 1.8, "chord": 2.0}],
      "position": [11.8, 0, -0.5],
      "vertical": true,
      "joined_to": "tailplane",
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
| `joined_to` | For a vertical surface: name of the surface that one of its ends lies on. See below |
| `circulation` | Prescribe the circulation of every panel instead of solving for it, the leading-edge row first, each row from the left tip or the fin's root. For all surfaces or for none, with a single `alpha` |
| `alpha` | Incidence in degrees, one value or a list |
| `beta` | Sideslip in degrees, positive with the wind from the right. Default 0 |
| `reference` | The `area`, `chord` and `span` that all coefficients use. Default those of the first surface |
| `moment_reference` | Point the moments are taken about. Default the origin. For trim and stability, give the centre of gravity |
| `derivatives` | `true` adds the change of all loads per degree, and the neutral point, at every incidence. Default `false` |
| `trim` | Find the incidence and the setting of the named `surface` that give the `lift` coefficient asked for and no pitching moment about `moment_reference`. See [below](#stability-and-trim) |

**A fin that ends on a tailplane or a wing.** Name that surface in `joined_to`. In the example the top of the fin lies on the middle of the tailplane. The program then treats the two as one
surface, so the fin keeps its load up to the joint. It needs four things:

- The leading and trailing edges of the two meet at the joint, within 5% of the chord, before any surface is turned. Twist of the other surface moves its trailing edge: up to 2.8° fits with the leading edges together, and up to about 5.5° with
  the end of the fin at the middle height of the twisted chord.
- The joint lies on a strip edge of the other surface. Its middle always is one, and so are its tips. The program takes the nearest one along the span of those within the 5%.
- Both have the same number of panels along the chord.
- The fin has no camber and no twist at the joint. If the other surface has camber or twist there, the fin must also stand square to it, as an upright fin on a wing does, and a short fin may have only little twist further along.
  A fin that goes on from another fin needs the same camber and twist at the joint.

The end of the fin follows the other surface when that is turned by its `setting`, and the free end stays where it is. This suits a tailplane that trims the aircraft. A joined fin cannot have a setting of its own.
For a wing with winglets, leave the wing's `setting` at 0, choose the incidence with `alpha` and turn the tail instead. The winglets then keep their shape.

| Layout | How to describe it |
|---|---|
| Fin under a tailplane (T-tail), or on a wing or tailplane | One fin, joined |
| Fins on both tips of a tailplane, upright winglets | One fin for each, joined to the same surface |
| Cross-shaped tail | Two fins, one below and one above, both joined to the tailplane at the same place |
| Fin or winglet with camber or toe-in at the joint, leaning winglet on a wing with camber or twist | Not available yet |
| Fin between two surfaces | Not available yet, because only one end can be joined |

The program stops with a message if a joint does not fit. It also stops if two surfaces that are not joined to each other touch, overlap or pass through each other. The end of an upright fin needs a gap of 1% of its chord above or below another surface.

**Choosing panels.** Double the number of strips to see whether the result still changes. The strips beside a joint should be narrow compared with the height of the fin. For a fin or winglet on a wing, or on a tailplane that carries lift, double `chordwise` along with
`spanwise`. With more strips alone the near-field side force and the yawing moment of the whole aircraft get worse, by up to 10% in a trial at 8°. The side forces of the two fins of a cross-shaped tail drift apart in the same way. The wake of one
surface at another is less accurate near the tips of the surface that sheds it: with 40 strips the error is 10% at 90% of its semispan
([chapter 13](../theory/13-several-surfaces.md#a-wake-that-meets-another-surface)).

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
  One exception is the drag in sideslip when a fin stands in the wake of the wing. It depends on the strips there, so compare it with the near field. In the example at 0° and 2.5° of sideslip it moves between 0.0028 and 0.0035.
- `near_field` holds the forces on the lattice, for each surface and in total. The far field gives no force for a single surface, so the parts
  come from here. Joined surfaces share the force on their common edge, in proportion to the strips that each has beside it.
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

In 5° of sideslip the side force is −0.0556, and the nose turns into the wind: the yawing moment is −0.0284. Part of the fin's load
carries over to the tailplane on top of it, which then lifts more on the side the wind comes from. That is the jump in the picture. The tailplane also helps the fin: together they have 30%
more side force than the fin alone.

## Stability and trim

Add two fields to the case:

```json
"derivatives": true,
"trim": {"surface": "tailplane", "lift": 0.5}
```

Each point then also has `derivatives` and `neutral_point`, and the result has `trim`. For the example at 4°, rounded and cut:

```json
"points": [{"derivatives": {"alpha": {"far_field": {"lift": 0.0997, "drag": 0.0042, "side": 0.0}, "near_field": {"...": 0}, "moment": [0.0, -0.0670, 0.0]},
                            "beta": {"far_field": {"lift": 0.0, "drag": 0.0, "side": -0.0111}, "near_field": {"...": 0}, "moment": [0.0017, 0.0, -0.0057]},
                            "setting": {"wing": {"...": 0}, "tailplane": {"...": 0}}},
            "neutral_point": {"x": 2.141, "behind_reference": 0.676}}],
"trim": {"surface": "tailplane", "setting": -1.215, "passes": 4, "point": {"alpha": 2.034, "...": 0}}
```

- `derivatives` holds the change of the loads **per degree** of incidence, of sideslip, and of the setting of each surface that is not joined to another one.
- `neutral_point` gives its $x$, and how far it lies behind `moment_reference` in units of the reference chord. If `moment_reference` is the centre of gravity, the second number is the
  static margin. Positive is stable. It is `null` if the force along $z$ does not change with incidence, as for a fin alone without sideslip. In sideslip a fin alone has a very small such force, and
  the point it gives means nothing.
- `trim` gives the `setting` of the surface, the number of `passes` of Newton's method, and the loads of the trimmed aircraft in `point`. Each pass solves the lattice five times. The
  far-field lift is the one that was asked for, and the pitching moment is zero. `alpha` in the case has no effect on it. With a `beta`, the side force and the rolling and yawing moments remain.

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
- No derivatives with the rates of roll, pitch and yaw, so no damping.
- No measurement has been compared with it.
