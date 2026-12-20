# Limits for several surfaces in one case

Set on 20 December 2026 ([issue #80](https://github.com/khalilsb/Telltale/issues/80)) and committed before the change was written
or run. The developer set them, and the owner has not reviewed them.

## What is built

A new program, `aero-aircraft`, solves several lifting surfaces that feel each other. `aero-wing` does not change.

- Each surface has its own `sections`, `camber` and `lattice`, as in `aero-wing`, and a `position`, a setting angle and, for a fin, `vertical`.
  A vertical surface has one half only, from its root upwards.
- The wakes are straight and follow the free stream, as in `aero-wing`. They do not roll up and do not bend around the tail.
- All coefficients use one area, chord and span, given in the case. Without them those of the first surface are used.
- Lift, drag and side force of the whole aircraft come from all the wakes together, far downstream. Each surface also has its own near-field forces
  and moments, about one common point.
- Thickness, boundary layers and a Mach number are refused in this first step.

**The wake near the tail.** A wake is a sheet, but the lattice has a few vortex lines in its place. A control point of the tail that comes near
one would see a velocity without bound. Between different surfaces, each line's velocity is therefore multiplied by

$$
f=1-(1-2u)\,e^{-u},\qquad u=d^2/s^2,
$$

with $d$ the distance to the line and $s$ the width of the strips beside it. Within one surface nothing is changed. The factor is chosen so that the error of a smooth sheet
has no term of first order in $s$. Beyond about four strip widths it is 1. A trial in Python before these limits were set, for the wake of an elliptic load far downstream and not with
the program, gave errors of at most 0.1% in the plane of the wake and 2.3% beside it, with 40 strips.

## Limits

| Check | Limit |
|---|---|
| `aero-wing`, every example | byte-identical |
| One surface alone in `aero-aircraft`, cranked and cambered wing at incidence and sideslip, against `aero-wing`: every load | relative difference below 1e-12 |
| A wing with a setting angle, against the same wing at that much more incidence: loads along and across the stream | relative difference below 1e-10 |
| A rectangular fin alone in sideslip, against the same surface laid flat at that incidence in `aero-wing` | relative difference below 1e-10 |
| Two wings 10,000 spans apart, once sideways and once in height, against two separate runs: every load | relative difference below 1e-6 |
| Wing, tailplane and fin at incidence and sideslip, against an independent lattice in Python: circulation | relative difference below 1e-10 |
| Two wings with elliptic load one above the other, at gaps of 0.1, 0.2 and 0.5 spans: the part of the induced drag that comes from the other wing, against Prandtl's integral | within 1% |
| The same load on wing and tail, with the tail 1 to 10 spans behind: far-field drag of the whole (Munk) | relative change below 1e-12 |
| Near-field minus far-field drag of the whole in the same cases | change below 2% of the drag |
| Elliptic wing, aspect ratio 20, small tail 20 spans behind and in the plane of the wake: downwash at the tail, against $2C_L/(\pi A)$ | within 2% |
| The same with the tail moved through the wake in 81 steps from 0.1 span below it to 0.1 above: downwash, against the continuous sheet | within 4% of the downwash in the plane of the wake |

The independent lattice shares the vortex lines and the factor $f$ with the program, so it cannot show that they are right. The last five rows
do not use it. Their references are formulas for continuous sheets.

The downwash at the tail is taken from the lift of the tail: its lift with the wing present, against its lift alone at two incidences.

Every result is reported whether or not it meets its limit, and nothing is tuned to it.

## Amendment after the review, 20 December 2026

Everything above is as it was first committed. A review of the finished program, before it was published, found two errors in the choice of where the factor $f$ acts.
Both met all the limits above.

- **A fin that ends on a tailplane or a wing.** The vortex lines of the two surfaces lie on each other there and should cancel. The factor weakened one and not the other, so the fin
  carried its load as if it had a free tip. A fin cut into two halves had 17% to 26% less side force than the whole one, and more strips did not help.
- **Vortex lines across the stream.** The factor stands for a sheet of lines along the stream. On the lines across the stream it has no reason, and it changed the lift of two wings half a chord apart
  by up to 6%.

The statement above that the error "has no term of first order in $s$" holds in the plane of the wake only. Beside it the error is of first order, and near the tips of the wing that sheds the wake it is much larger.

**The change.** A vertical surface can be joined to another one with `joined_to`. Its end then takes the panel corners of the other surface, also when that one is turned, and the two act on
each other without any factor, as one surface. Between surfaces that are not joined the factor acts only on the wakes behind the trailing edges.

This scheme was chosen after trials in a scratch copy of the independent lattice, so the results of the first, third, fourth and fifth row below were roughly known when their limits were set. The second row was not tried.
The developer set these limits too, and the owner has not reviewed them.

| Check | Limit |
|---|---|
| Fin in sideslip cut into two joined surfaces, with 10 and 10 strips and with 20 and 4: every load, against one fin with the same panels | relative difference below 1e-10 |
| Fin with the load $\sqrt{1-z^2}$ on a wide plate with the load $\pm\frac12(\sqrt{1+y^2}-\lvert y\rvert)$, the flow about a fin and its mirror image: far-field drag, against $\pi/16$ per unit density | within 2% |
| Two wings of aspect ratio 20, half a chord apart in height: lift with 40 strips, against 160 strips | within 0.5% |
| Example aircraft at 4 degrees and 5 degrees of sideslip, 12 and 48 strips on the fin: lift, side force, pitching and yawing moment | each changes by less than 2% |
| The same with all strips doubled | each changes by less than 3% |

**Correction, the same day.** The "17% to 26%" above came from comparing fins with different control points. With the same panels the cut fin had 6% to 15% less side force. No limit depends on it.

The limits of the first table stay. In its last row the height of the tail is now counted from the wake itself, which leaves at the trailing edge, and not from the quarter chord.

## Second amendment, 20 December 2026

A review of the joint found more errors, again before anything was published. All limits above were met with them.

- **A turned tailplane folded the fin.** The fin's end followed the tailplane forward, but the strips beside it only moved up or down. With 24 strips and a setting of 15 degrees they crossed the joint, and the
  near-field lift was 2.6 instead of 1.2.
- **Camber.** A fin could not be joined to a wing with more than about 1% of camber, although the edges met.
- **Contact that was not noticed.** A fin that passes through another surface, that stands on it between two strip edges, or whose other end lies on a third surface was solved without a word.
- **Canted fins** kept the normals they had before the joint was moved.

**The change.** The whole shift of the fin's end, forward and up, is spread over the fin in proportion to height, and control points and normals follow from the moved corners. The leading and trailing edges have to
meet within 5% of the chord, and nothing else has to. Two surfaces that touch or cut each other and are not joined are refused.

The reviewer had tried the first two of these in the independent lattice, so the results of the first two rows were roughly known. The developer set the limits, and the owner has not reviewed them.

| Check | Limit |
|---|---|
| Tailplane and fin of the example, no incidence, 5 degrees of sideslip, settings of 15 and -15 degrees, 12, 24 and 48 strips on the fin: near-field lift of both, against the far field | within 3% |
| Fin with its foot on a wing with 2% camber, 5 degrees of sideslip, 4 panels along the chord against 8: side force, and circulation of the strip at the foot | each changes by less than 3% |
| Fin with 45 degrees of cant on a plate with a setting of 5 degrees, against the independent lattice with normals from its moved corners: circulation | relative difference below 1e-10 |
| A fin through a tailplane, on a wing between two strip edges, on a cambered or twisted wing without a joint, and between two surfaces | refused, with the name of the other surface |

## Third amendment, 20 December 2026

A third review looked at the corrected joint, again before anything was published. All limits above were met with these errors too. The totals of the aircraft were right in the layouts above.

- **The loads of a single joined surface did not settle.** Where a fin meets another surface, a line of each lies on the same edge. The two nearly cancel, but each surface was charged with the force on
  its own line in full. With more strips a winglet took more and more side force, and the wing lost as much: 0.014, 0.017 and 0.021 with 8, 16 and 32 strips on the winglet.
- **A fin with camber or twist of its own was flattened at the joint**, and lost 30% to 50% of the side force that its shape gives.
- **Contact that was still not noticed.** Two surfaces that overlap in one plane, and two fins on the same surface that touch each other.

**The change.**

- The force on the edge that joined surfaces share is that on the net strength of their lines. It is divided among the surfaces in proportion to the number of strips that each has beside the edge: two for a surface that goes on
  across it, one for each other. The total does not change.
- A fin is refused if the joint turns any of its panels by more than 0.5 degrees while all settings are zero. So a joined fin is flat and untwisted at the joint. It may lean if the other surface is flat there.
- Two surfaces that overlap in one plane are refused. So are two fins on the same surface that touch each other. Only a fin above and a fin below may share a strip edge.

The way to divide the force was tried in the independent lattice on the winglets, so the first row was roughly known. The second was not tried. The developer set the limits, and the owner has not reviewed them.

| Check | Limit |
|---|---|
| Wing at 5 degrees with an upright winglet on each tip, 4 panels along the chord and 8, 16 and 32 strips on the winglet, and 8 panels with 16 strips: near-field side force of one winglet, against the first | each within 5% |
| Example aircraft at 4 degrees and 5 degrees of sideslip, 2 and 4 times the strips on tailplane and fin: near-field side force of the fin and near-field lift of the tailplane | each changes by less than 5% |
| In all these cases, the forces of the surfaces added up, against the near field of the whole | difference below 1e-12 |
| A joined fin with 2% camber or turned by 2 degrees of twist, two wings that overlap in one plane, two fins that overlap in one plane, two fins on one tailplane that cross | refused, with the name of a surface |
| A fin above and a fin below on the same strip edge, a flat fin on a wing with 4% camber, a flat fin with 45 degrees of cant on a flat plate | solved |

## Fourth amendment, 20 December 2026

A review of that change looked at the layouts the program accepts. The largest error it found in a total was about 1%, in the side force. The results of the third amendment were known by then, and its limits stay. The middle one of the three side forces given there was misquoted as 0.016, and is now right.

- **The wrong strip edge.** The joint was made at the strip edge whose ends fit best. On a wing with washout and dihedral that can be the one beside the tip, if the strips there are narrow. It is now the one nearest along the span, of those that fit within 5% of the chord.
- **Fins refused without a reason.** A flat fin that stands a little beside the strip edge leans when its end is moved onto it. The test of 0.5 degrees counted that as a change of shape. It now leaves out the shift that all rows have in common.
- **Two fins in line** needed a gap of 2% of the chord, and other surfaces 1%. It is now 1% for both.

The developer set these limits after reading the trials of the review, and the owner has not reviewed them.

| Check | Limit |
|---|---|
| Wing of the example without a setting, with upright winglets 0.4 and 1.5 high at its tips, 40, 80, 120 and 160 strips on the wing | joined at the tip |
| Flat upright fin 3% of the chord beside a strip edge, and one with 45 degrees of cant 3% above it, on a flat wing | solved |
| The fins with camber or twist of the third amendment | still refused |
| Two fins in line with a gap of 1.5% of the chord, and of 0.5% | solved, and refused |

**A short review of that change, the same day.** Of a fin lower than 5% of its chord both ends lie near the other surface, at the same place along its span. The program then took the first end, which could be the wrong one, and refused a fin
that hangs under a wing. Where both are equally near, the end that fits better is now taken. The developer set the limit, and the owner has not reviewed it.

| Check | Limit |
|---|---|
| Flat fins 0.03 and 0.045 chords high, hanging under a flat wing and standing on it | solved, joined at the end that touches |
