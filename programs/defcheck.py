#!/usr/bin/env python3
"""Numerical link between the definition and the integral used by all programs (numpy, scipy). Below one second.

The definition of g for D = 4, with the coefficients a, b_n typed in, is computed by Gauss quadrature in the proper
time s, and compared with g(Z) = -(4/sqrt 6) F(W), W = Z/(4 sqrt(pi/24)), F from the integral of Lemma 2.
Sixteen points, on and off the cut, for the minimal operator and for the operator of Theorem 1.
This is a numerical comparison, not part of a proof. Control: with 465 for 464 the two sides must differ.
"""
import numpy as np
from math import factorial, pi, sqrt
from scipy.special import kv, loggamma

C = pi/24; x, w = np.polynomial.legendre.leggauss(60)
ends = np.concatenate([[0], np.logspace(-4, 0, 9), np.linspace(1.5, 6, 10)])
s = np.concatenate([(b - a)/2*x + (a + b)/2 for a, b in zip(ends, ends[1:])]); ws = np.concatenate([(b - a)/2*w for a, b in zip(ends, ends[1:])])
def g_definition(a, b, root):                         # root = principal square root of Z; i sqrt(x) is Z = -x + i0
    V = C*s**4; K = sum(bn*V**n/factorial(n) for n, bn in enumerate(b))*np.exp(-V)
    return a + 4*pi/root*np.sum(ws*s*s*K*kv(1, root*s))
h = .05; t = -.5 + 1j*np.arange(-60, 60, h)
def F(g1, g2, W):
    v = -(1 + t)/2; q = 1 + g1*v + g2*v*v
    return -h/(2*pi)*np.sum(np.exp(loggamma(t + 2) + loggamma(t) + loggamma(1 - t/2) - t*np.log(complex(W)))*q)
r6 = sqrt(6); k = 4*sqrt(C); cut = lambda y: ("%g+i0" % (-y*k), 1j*sqrt(y*k), complex(-y*k, 0.))
points = [("0.3", .3**.5, .3)] + [(str(Z), Z**.5, Z) for Z in (-4 + 1j, 2 - 6j, -25.45 + 3.83j)] + [cut(y) for y in (.1, 1, 5, 20)]
new = [z/(2*r6) for z in (8, -97, 323, -538, 464, -160)]; worst = 0
for name, a, b, g in (("minimal", -4/r6, [4/r6*z for z in (1, -9, 16, -8)], (0, 0)), ("Theorem 1", -15/(4*r6), new, (3/16, 1/8))):
    for label, root, Z in points:
        A = g_definition(a, b, root); B = -4/r6*F(*g, Z/k); worst = max(worst, abs(A - B))
        print("%-9s Z = %-14s definition %.10f %+.10f i, difference %.1e" % (name, label, A.real, A.imag, abs(A - B)))
bad = abs(g_definition(-15/(4*r6), new[:4] + [465/(2*r6)] + new[5:], 1j) + 4/r6*F(3/16, 1/8, -1/k)); print("control, 465 for 464: difference %.1e" % bad)
print("RESULT defcheck", "definition and integral agree, largest difference %.0e" % worst if worst < 1e-10 < 1e-3 < bad else "MISMATCH")
