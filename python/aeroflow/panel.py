"""Inviscid flow around an airfoil by a linear-vorticity panel method.

The wall carries a vortex sheet whose strength varies linearly along each
panel. The stream function is the same constant at every node, so the flow
inside the body is at rest and the speed just outside equals the sheet
strength. This is the formulation of XFOIL's inviscid part, written
independently, and it shares no code with the cut-cell solver.

The wall may also blow, and straight pieces of wake may carry sources, as a
boundary layer does on the outer flow. The stream function of a source jumps
across a cut. Each cut runs from its source away from the body, so the stream
function stays constant inside.
"""
import math

import numpy as np


def _integrals(z, length):
    """Re ∫ log(z-ξ) dξ and Re ∫ ξ log(z-ξ) dξ for ξ from 0 to `length`, in panel coordinates."""
    def log(u):
        return np.log(np.where(u == 0, 1, u))  # u log u -> 0 as u -> 0

    a, b = z, z-length
    first = a*log(a)-b*log(b)-length
    big = lambda u: z*(u*log(u)-u)-(u*u/2*log(u)-u*u/4)
    return first.real, (big(a)-big(b)).real


def _source_stream(z, length, cut):
    """Im ∫ log(z-ξ) dξ for ξ from 0 to `length`, with the jump of each log along the direction `cut`."""
    def part(u):
        r = np.where(u == 0, 1, u)
        return u*(np.log(-r/cut)+np.log(-cut+0j))
    return (part(z)-part(z-length)-length).imag


class Panels:
    """A closed polygon from the trailing edge over the upper side and back, as for `airfoil_points`."""

    def __init__(self, points):
        p = np.asarray(points, float)
        self.nodes = np.vstack((p, p[:1]))
        z = self.nodes[:, 0]+1j*self.nodes[:, 1]
        self.start, self.edge = z[:-1], np.diff(z)
        self.length = abs(self.edge)
        n = len(self.edge)
        # Stream function at node i from unit strength at node j.
        a = np.zeros((n+1, n+1))
        for k in range(n):
            local = (z[:n]-self.start[k])/self.edge[k]*self.length[k]
            g1, g2 = _integrals(local, self.length[k])
            a[:n, k] += (g1-g2/self.length[k])/(2*math.pi)
            a[:n, k+1] += g2/self.length[k]/(2*math.pi)
        self.influence = a[:n]
        upper, lower = self.edge[0]/self.length[0], -self.edge[-1]/self.length[-1]
        bisector = (upper+lower)/abs(upper+lower)
        # Velocity along the bisector at a point just inside the trailing edge.
        self.probe = z[0]+.1*min(self.length[0], self.length[-1])*bisector
        self.bisector = bisector
        self.inside = np.zeros(n+1)
        for k in range(n):
            rotate = self.edge[k]/self.length[k]
            local = (self.probe-self.start[k])/rotate
            first = np.log(local)-np.log(local-self.length[k])
            second = local*first-self.length[k]
            # u - iv of a sheet clockwise-positive, in panel axes, then turned back.
            for j, part in ((k, first-second/self.length[k]), (k+1, second/self.length[k])):
                w = 1j/(2*math.pi)*part/rotate
                self.inside[j] += (w*bisector).real  # (u, v) along the bisector
        self.z = z

    def solve(self, alpha_deg, speed=1., wall=None, wake=()):
        """Surface speed at the nodes (positive in the direction of the points), and the circulation.

        `wall` is the speed out of each panel. `wake` lists (start, end, source strength per length)
        with complex ends, for pieces that lead away from the trailing edge."""
        n = len(self.edge)
        alpha = math.radians(alpha_deg)
        m = np.zeros((n+2, n+2))
        rhs = np.zeros(n+2)
        m[:n, :n+1] = self.influence
        m[:n, n+1] = -1.  # the unknown constant
        x, y = self.z[:n].real, self.z[:n].imag
        rhs[:n] = -speed*(y*math.cos(alpha)-x*math.sin(alpha))
        # Kutta condition: equal speeds leave both sides of the trailing edge.
        m[n, 0], m[n, n] = 1., 1.
        # Nodes 0 and n coincide, so one more condition is needed.
        # The flow inside is at rest. Nodes 0 and n coincide, so the last
        # condition is zero velocity along the bisector just inside the edge.
        m[n+1, :n+1] = self.inside
        rhs[n+1] = -speed*(np.exp(1j*alpha)*self.bisector.conjugate()).real
        for k, strength in enumerate([] if wall is None else wall):
            turn = self.edge[k]/self.length[k]
            local = (self.z[:n]-self.start[k])/turn
            local[k], local[(k+1) % n] = 0, self.length[k]
            rhs[:n] -= strength/(2*math.pi)*_source_stream(local, self.length[k], -1j)
        for start, end, strength in wake:
            turn = (end-start)/abs(end-start)
            rhs[:n] -= strength/(2*math.pi)*_source_stream((self.z[:n]-start)/turn, abs(end-start), 1+0j)
        rhs[n+1] -= (self._of_sources(self.probe, wall, wake)*self.bisector).real
        gamma = np.linalg.solve(m, rhs)[:n+1]
        circulation = float(np.sum((gamma[:-1]+gamma[1:])/2*self.length))
        return gamma, circulation

    def _of_sources(self, point, wall, wake):
        """u - iv at a point off the pieces, from wall and wake sources."""
        pieces = [] if wall is None else list(zip(self.start, self.start+self.edge, wall))
        out = 0j
        for start, end, strength in (*pieces, *wake):
            turn = (end-start)/abs(end-start)
            local = (point-start)/turn
            out += strength/(2*math.pi)*(np.log(local)-np.log(local-abs(end-start)))/turn
        return out

    def velocity(self, point, gamma, alpha_deg, speed=1., wall=None, wake=()):
        """u - iv at a point outside the body, from the result of `solve` and the same sources.

        In the middle of a wake piece, the part along the piece is the mean of its two sides."""
        out = speed*np.exp(-1j*math.radians(alpha_deg))+self._of_sources(point, wall, wake)
        for k, length in enumerate(self.length):
            turn = self.edge[k]/length
            local = (point-self.start[k])/turn
            first = np.log(local)-np.log(local-length)
            second = (local*first-length)/length
            out += 1j/(2*math.pi)*(gamma[k]*(first-second)+gamma[k+1]*second)/turn
        return out

    def cp(self, alpha_deg, speed=1.):
        gamma, circulation = self.solve(alpha_deg, speed)
        return 1-(gamma/speed)**2, circulation
