"""Inviscid flow around an airfoil by a linear-vorticity panel method.

The wall carries a vortex sheet whose strength varies linearly along each
panel. The stream function is the same constant at every node, so the flow
inside the body is at rest and the speed just outside equals the sheet
strength. This is the formulation of XFOIL's inviscid part, written
independently, and it shares no code with the cut-cell solver.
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

    def solve(self, alpha_deg, speed=1.):
        """Surface speed at the nodes (positive in the direction of the points), and the circulation."""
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
        gamma = np.linalg.solve(m, rhs)[:n+1]
        circulation = float(np.sum((gamma[:-1]+gamma[1:])/2*self.length))
        return gamma, circulation

    def cp(self, alpha_deg, speed=1.):
        gamma, circulation = self.solve(alpha_deg, speed)
        return 1-(gamma/speed)**2, circulation
