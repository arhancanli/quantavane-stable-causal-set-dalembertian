#!/usr/bin/env python3
"""Theorem 4, program D2: five coefficients never suffice, by another method (numpy, scipy). Below one second.
The theorem is due to Y. Umemoto; see certD.py.

Usage:  certD2.py                   F_T = F_0 + T F_1, q(v) = 1 + T (v-3/2)
        certD2.py --g2 0.125        control: q(v) = 1 + T (v-3/2) + (v-3/2)^2/8. This family contains the stable
                                    operator of Theorem 1 (T = 3/16), so the certificate must fail, and it does.

One closed curve for all T. On the curve, in the upper half W plane, F_T has no zero for any real T < 1.996:
either Im(F_0 conj F_1) is not 0, or -F_0/F_1 has real part above 1.996. So the number of zeros inside is the same
for all these T. It is computed at T = 0. Then 1.996 <= T < 2 (Rouche near W = infinity) and T = 2.
Values: trapezoid rule for the integral over Re t = -1/2. Between points: Lipschitz bounds from the lines Re t = c,
enlarged by 2 per cent. This is double precision with explicit error terms; the rigorous program is certD.py.
"""
import argparse
import numpy as np
from scipy.special import loggamma

ap = argparse.ArgumentParser(); ap.add_argument("--g2", type=float, default=0.0); g2 = ap.parse_args().g2
pi = np.pi; h = .08; T1 = 1.996; ERR = 1e-8                          # ERR covers quadrature and rounding of F_0, F_1
lg = lambda t: loggamma(t + 2) + loggamma(t) + loggamma(1 - t/2); x32 = lambda t: -(1 + t)/2      # v-3/2 at v = 1-t/2
t = -.5 + 1j*np.arange(-8, 56, h)
weight = np.stack([-h/(2*pi)*np.exp(lg(t))*(1 + g2*x32(t)**2), -h/(2*pi)*np.exp(lg(t))*x32(t)], 1); dweight = -t[:, None]*weight
def F(l, derivative=False):                                          # l = ln W, 0 < Im l < pi
    e = np.exp(-np.outer(np.atleast_1d(l), t)); return (e@weight, e@dweight) if derivative else e@weight

angles = np.linspace(1.4, 3.1, 18); cs = np.array([.25, .5, 1, 1.5, 1.8, 1.9]); tau = np.arange(0, 80, .04)
D = np.zeros((2, len(cs), len(angles)))                              # (1/2 pi) int |t| |I_j| e^(angle |tau|) dtau on Re t = c
for i, c in enumerate(cs):
    z = c + 1j*tau; m = np.exp(lg(z).real)*np.abs(z)*np.where(tau == 0, .5, 1)*.04/pi*1.02
    for j in (0, 1): D[j, i] = (m*(np.abs(x32(z)) if j else 1 + g2*np.abs(x32(z))**2))@np.exp(np.outer(tau, angles))
def lipschitz(l0, l1):                                               # bounds of |dF_j/dl| on the segments
    k = np.searchsorted(angles, np.maximum(l0.imag, l1.imag)); assert k.max() < len(angles) and min(l0.imag.min(), l1.imag.min()) > -1.4
    r = np.minimum(l0.real, l1.real); return [np.min(D[j][:, k]*np.exp(-np.outer(cs, r)), axis=0) for j in (0, 1)]
def newton(l, alpha, n=6):                                           # zero of cos(alpha) F_0 + sin(alpha) F_1
    u = np.array([np.cos(alpha), np.sin(alpha)])
    for _ in range(n): f, d = F(l, True); l = l - ((f@u)/(d@u))[0]
    return l
def walk(l, alphas):
    out = []
    for al in alphas: l = newton(l, al, 4); out.append(l)
    return out
start = newton(np.log(-17.54 + 2.62j), 0., 8)
up = walk(start, np.arctan(np.concatenate([np.linspace(0, 1.8, 30)[1:], [1.85, 1.9, 1.93, 1.95, 1.965, 1.975, 1.98, 1.985, 1.989, 1.9925, 1.9945, 1.9956, 1.9966]])))
down = walk(start, np.linspace(0, np.arctan(12.) - pi, 40)[1:])      # T -> -infinity and on to T = 12 from above
path = np.array(down[::-1] + [start] + up)
def tube(eps): d = np.gradient(path); n = 1j*d/np.abs(d); return np.concatenate([path - eps*n, (path + eps*n)[::-1]])

def zeros_inside(polygon, T=None, rounds=14):
    """number of zeros inside, with proof that the boundary carries none: for all T < T1 (T=None) or for one T"""
    a = polygon; b = np.roll(a, -1); fa, fb = F(a), F(b); wind = 0.; n = 0; u = np.array([1., 0. if T is None else T])
    for _ in range(rounds):
        L = lipschitz(a, b); dl = np.abs(b - a); e0, e1 = L[0]*dl + ERR, L[1]*dl + ERR; A, B = fa[:, 0], fa[:, 1]; f = fa@u
        ok = (e0 + abs(u[1])*e1) < np.abs(f)
        if T is None:
            x = e0*np.abs(B) + e1*np.abs(A) + e0*e1; P = A*B.conj()
            ok &= (np.abs(P.imag) > x) | (-P.real - T1*np.abs(B)**2 > x + T1*(2*np.abs(B)*e1 + e1**2))
        wind += np.angle((fb@u)[ok]/f[ok]).sum(); n += ok.sum(); a, b, fa, fb = a[~ok], b[~ok], fa[~ok], fb[~ok]
        if a.size == 0: return round(float(wind/(2*pi)), 9), int(n)
        if a.size > 9000: break
        c = (a + b)/2; fc = F(c); a, b, fa, fb = (np.concatenate(p) for p in ([a, c], [c, b], [fa, fc], [fc, fb]))
    return None, "no decision on %d edges, for example near W = %s" % (a.size, np.exp(a[0]).round(2))

W = np.exp(path); print("zero of F_T: T = 12: %s, T = 0: %s, T = 1.9966: %s" % (W[0].round(2), W[len(down)].round(4), W[-1].round(2)))
inside = None
for eps in (.09, .06):
    try: inside, info = zeros_inside(tube(eps))
    except AssertionError: inside, info = None, "the curve leaves the upper half plane"
    print("curve at distance %.2f: zeros inside for every T < %.3f: %s (%s)" % (eps, T1, inside, info))
    if inside is not None: break
if g2 != 0:
    print("RESULT certD2 control g2=%g:" % g2, "certificate fails, as it must" if inside is None else "NO FAILURE")
else:
    z = 5 + 1j*tau; q0 = 1.5*T1 - 1; u0 = np.sqrt((1 - T1/2)/(12*q0))
    L5 = 1.02*.04/pi*np.sum(np.where(tau == 0, .5, 1)*np.exp(lg(z).real)*(1 + 2*np.abs(x32(z)))*np.exp(2*pi/3*tau))
    left, right = 5760*(1.5*u0)**4 + L5*(1.5*u0)**5, 9*q0*u0**2
    print("far zone %.3f <= T < 2: Lambda_5 <= %.4g, |u0| = %.4g, %.4g < %.4g" % (T1, L5, u0, left, right))
    l = newton(np.log(-35 + 29j), np.arctan(2.), 25); at2 = zeros_inside(l + .03*np.exp(2j*pi*np.arange(24)/24), T=2.)
    print("T = 2 (a = 0): zero at W = %s, number inside the small curve %s" % (np.exp(l).round(4), at2[0]))
    print("RESULT certD2", "zero Z != 0 for every T <= 2" if inside == 1 and left < right and at2[0] == 1 else "NOT CERTIFIED")
