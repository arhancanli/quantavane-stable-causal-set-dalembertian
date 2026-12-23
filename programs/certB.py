#!/usr/bin/env python3
"""Theorem 1, program B: the same count as certA.py by another method (numpy, scipy). Below one second.

Usage:  certB.py [g1 g2]        default: 3/16 1/8 (the operator of Theorem 1)
        certB.py 0 0            control: the minimal operator, which has two zeros

No power series and no ball arithmetic. F is computed from the integral
  F(W) = -(1/2 pi i) int_{Re t = -1/2} I(t) W^-t dt,   I(t) = Gamma(t+2) Gamma(t) Gamma(1-t/2) q(1-t/2),
with the trapezoid rule. Error bounds:
  quadrature:      (E(-0.9) y^0.9 + E(-0.1) y^0.1)/(e^(2 pi 0.4/h) - 1), plus the cut-off tails and rounding;
  between points:  |dF/d ln y| <= y^-c D(c) for c in (-1,0) and (0,2), and <= (sqrt(pi)/2) y + y^(3/2) D(-3/2);
  ends:            |F - (sqrt(pi)/2) W| <= |W|^(3/2) E(-3/2),  |F - q(1)| <= |W|^-c E(c) for 0 < c < 2;
  E(c) = (1/2 pi) int |I| e^(pi |tau|) dtau on Re t = c, and D(c) the same with |t| |I|.
E and D are trapezoid sums of positive functions, enlarged by 2 per cent. This is double precision with explicit
error terms, not interval arithmetic; the rigorous program is certA.py.
"""
import argparse, sys
from fractions import Fraction
import numpy as np
from scipy.special import loggamma

ap = argparse.ArgumentParser()
ap.add_argument("g1", nargs="?", default="3/16"); ap.add_argument("g2", nargs="?", default="1/8")
arg = ap.parse_args()
g1, g2 = float(Fraction(arg.g1)), float(Fraction(arg.g2)); pi = np.pi
q = lambda v: 1 + g1*(v - 1.5) + g2*(v - 1.5)**2

def line(c, h, T1, T2):
    """grid on Re t = c and the values I(t) e^(-i pi t), which belong to W = -1 + i0"""
    t = c + 1j*np.arange(-int(round(T1/h)), int(round(T2/h)) + 1)*h
    return t, np.exp(loggamma(t + 2) + loggamma(t) + loggamma(1 - t/2) - 1j*pi*t)*q(1 - t/2)
def constant(c, power, h=0.1):
    t, v = line(c, h, 0, 70)
    return float(1.02*2*np.sum(np.abs(t)**power*np.abs(v)*np.where(t.imag == 0, .5, 1))*h/(2*pi))

h = 1/16; T1, T2 = 14, 70
t, v = line(-.5, h, T1, T2); weight = -h/(2*pi)*v
cs = [-.9, -.5, -.1, .1, .5, 1., 1.5]
D = {c: constant(c, 1) for c in cs + [-1.5]}; E = {c: constant(c, 0) for c in (-1.5, -.9, -.1, 1., 1.5)}
y0, Y, n = 1e-2, 3e2, 3000
l = np.linspace(np.log(y0), np.log(Y), n + 1); d = l[1] - l[0]; y = np.exp(l)
err = ((E[-.9]*Y**.9 + E[-.1]*Y**.1)/(np.exp(2*pi*.4/h) - 1)
       + 3*np.abs(weight[[0, -1]]).max()*Y**.5/h + 1e-12*np.abs(weight).sum()*Y**.5)
F = np.concatenate([np.exp(-np.outer(b, t))@weight for b in np.array_split(l, 8)])
lip = np.min([np.maximum(y[:-1]**-c, y[1:]**-c)*D[c] for c in cs]
             + [np.sqrt(pi)/2*y[1:] + y[1:]**1.5*D[-1.5]], axis=0)
ratio = (lip*d + 2*err)/np.abs(F[:-1])
if not ratio.max() < 1: sys.exit("grid too coarse at y = %g" % y[ratio.argmax()])
small = y0**.5*E[-1.5]/(np.sqrt(pi)/2); large = min(E[c]*Y**-c for c in (1., 1.5))/q(1.)
assert small < 1 and 0 < large < 1, (small, large)
N = (-np.angle(F[1:]/F[:-1]).sum() - np.angle(-F[0]) + np.angle(F[-1]))/pi - 1
margin = ((np.abs(F[:-1]) - lip*d - err)/np.minimum(y[1:]*np.sqrt(pi)/2, q(1.))).min()
assert abs(N - round(N)) < 1e-6
print("point error %.1e, largest step over |F| %.3f, small end %.3f < 1, large end %.3f < 1" % (err, ratio.max(), small, large))
for x in (.1, 1, 5, 20, 60):
    z = np.exp(-np.log(x)*t)@weight; print("F(-%g+i0) = %.12f %+.12f i" % (x, z.real, z.imag))
print("RESULT certB q=(%s,%s) zeros=%d ; on the cut |F| >= %.4f min(0.886 y, q(1))" % (arg.g1, arg.g2, round(N), margin - 5e-5))
