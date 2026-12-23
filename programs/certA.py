#!/usr/bin/env python3
"""Theorem 1, program A: number of zeros of g, in ball arithmetic (python-flint). About one second.

That stable operators with six layers exist was proved before by A. M. Khedayr and by Y. Umemoto; see the paper.

Usage:  certA.py [g1 g2] [--boxes N] [--ymax Y]      default: 3/16 1/8 (the operator of Theorem 1)
        certA.py 0 0                                  control: the minimal operator, which has two zeros

The operator is given by q(v) = 1 + g1 (v-3/2) + g2 (v-3/2)^2 with rational g1, g2.
Notation of the paper: F(W) = -(sqrt6/4) g(Z), W = Z/(4 sqrt(pi/24)).
  Series:  F = (sqrt(pi)/2) W - sum_{k>=2} W^k G_k [ q_k (psi(k+1)+psi(k-1)-psi(1+k/2)/2 - ln W) - q'_k/2 ],
           G_k = Gamma(1+k/2)/(k!(k-2)!),  q_k = q(1+k/2),  q'_k = q'(1+k/2).
  Large W: |F - q(1) + 12 q(0)/W^2| <= Lambda_3 |W|^-3 for |arg W| <= pi.
  Zeros of F in the cut plane without 0 = (rise of arg F(-y+i0) from y = infinity to y = 0)/pi - 1,
  if F has no zero on the cut. The program proves this too: F is not 0 on either side of the cut.
"""
import argparse, sys
from flint import arb, acb, arb_poly, fmpq, ctx

ap = argparse.ArgumentParser()
ap.add_argument("g1", nargs="?", default="3/16"); ap.add_argument("g2", nargs="?", default="1/8")
ap.add_argument("--boxes", type=int, default=1200, help="boxes between |W| = 1/100 and ymax")
ap.add_argument("--ymax", type=int, default=100)
arg = ap.parse_args()
def rational(s): p = s.split("/"); return fmpq(int(p[0]), int(p[1]) if len(p) > 1 else 1)

ctx.prec = 128
K = 110                                              # the series is summed up to k = K
g1, g2 = rational(arg.g1), rational(arg.g2)
half3 = fmpq(3, 2)
q = lambda v: 1 + g1*(v - half3) + g2*(v - half3)**2
dq = lambda v: g1 + 2*g2*(v - half3)
A1, A2 = abs(arb(g1)), abs(arb(g2))
pi = arb.pi(); y0 = arb(1)/100; Y = arb(arg.ymax); NB = arg.boxes
psi = lambda x: arb(x).digamma()

# on the cut, W = -y + i0:  F = U(y) + ln(y) V(y) + i pi V(y)
G = [None, None] + [arb(fmpq(k + 2, 2)).gamma()/(arb(k + 1).gamma()*arb(k - 1).gamma()) for k in range(2, K + 2)]
U = [arb(0), -pi.sqrt()/2]; V = [arb(0), arb(0)]
for k in range(2, K + 1):
    v = fmpq(k + 2, 2); s = (-1)**k
    U.append(-s*G[k]*(arb(q(v))*(psi(k + 1) + psi(k - 1) - psi(v)/2) - arb(dq(v))/2)); V.append(s*G[k]*arb(q(v)))
U = arb_poly(U); V = arb_poly(V)

def bracket(k, ell):
    """At least |q_k| (|psi(k+1)+psi(k-1)-psi(1+k/2)/2| + pi + ell) + |q'_k|/2 for k >= 2; ell bounds |ln |W||."""
    return (1 + A1*(k + 1)/2 + A2*k*(k + 2)/2)*(k + 4 + ell)

# terms k > K for y <= Y: each is at most half of the one before, so the sum is at most twice the first
assert Y*(arb(1) + arb(K + 1)/2).sqrt()/((K + 1)**2 - 1)*2 < arb(1)/2
tail = 2*Y**(K + 1)*G[K + 1]*bracket(K + 1, abs(y0.log()) + Y.log()); eps = arb(0, tail.upper())
def F(y): t = V(y); return acb(U(y) + y.log()*t + eps, pi*t + eps)

# |W| <= y0, |arg W| <= pi:  |F/((sqrt(pi)/2) W) - 1| <= small < 1. (x^(k-1) (k+4+|ln x|) increases for x <= y0.)
small = sum((y0**(k - 1)*G[k]*bracket(k, abs(y0.log())) for k in range(2, K + 1)), arb(0))
small = (small + 2*y0**K*G[K + 1]*bracket(K + 1, abs(y0.log())))/(pi.sqrt()/2)
assert small < 1

# Lambda_3 = (1/pi) int_0^inf |Gamma(5+it) Gamma(3+it) Gamma(-1/2-it/2) q(-1/2-it/2)| e^(pi t) dt, moduli in closed form
def integrand(t):
    a = 2*pi*t/(1 - (-2*pi*t).exp()) if t > arb(0.01) else 1 + 2*pi*abs(t)     # |Gamma(1+it)|^2 e^(pi t) or an upper bound
    p = (1 + t*t)*(4 + t*t)*((9 + t*t)*(16 + t*t)).sqrt()
    g = (2*pi*(-pi*t/2).exp()/(1 + (-pi*t).exp())).sqrt()/((1 + t*t).sqrt()/2)
    z = acb(-2, -t/2)
    return a*p*g*abs(1 + arb(g1)*z + arb(g2)*z*z)
n = 1200; T = arb(80); step = T/n; S = arb(0)
for i in range(n): S += integrand(arb((arb(2*i + 1)*step/2).mid(), (step*arb(0.51)).upper()))*step
c0 = 2*pi*24*2*(2*pi).sqrt()*2*(1 + 2*A1 + 4*A2)     # integrand <= c0 (1+t)^9 e^(-pi t/4) for t >= 80
S += c0*(1 + T)**9*(-pi*T/4).exp()/(pi/4 - arb(9)/(1 + T))
Lam3 = S/pi
q1 = arb(q(fmpq(1))); large = 12*abs(arb(q(fmpq(0))))/Y**2 + Lam3/Y**3
assert q1 > 0 and large < q1                         # so F is not 0 for |W| >= Y

# boxes along the upper side of the cut; in each box F stays in the half plane around F(left end)
r = (Y/y0).log()/NB
ys = [arb((y0*(r*i).exp()).mid()) for i in range(NB + 1)]; ys[0] = y0
Fl = F(ys[0]); F0 = Fl; turn = arb(0); margin = None
for i in range(NB):
    a, b = ys[i], ys[i + 1]; m = arb(((a + b)/2).mid()); h = arb(0, ((b - a)*arb(0.5001)).upper())
    shift = arb_poly([m, 1]); t = V(shift)(h)
    box = acb(U(shift)(h) + (m + h).log()*t + eps, pi*t + eps)
    if not (box/Fl).real > 0: sys.exit("box %d, y = %s: no decision, use more boxes" % (i, a.str(5)))
    low = abs(box).lower()/arb.min(b*pi.sqrt()/2, q1)     # lower bound of |F|/min(0.886 y, q(1)) in this box
    margin = low if margin is None else arb.min(margin, low)
    Fr = F(b); turn += (Fr/Fl).arg(); Fl = Fr
assert Fl.real > 0 and (-F0).real > 0
N = (-turn - (-F0).arg() + Fl.arg())/pi - 1
zeros = N.unique_fmpz(); assert zeros is not None
print("q(1) = %s, q(0) = %s, small end %s < 1, series tail %s, Lambda_3 <= %s, large end %s < 1"
      % (q(fmpq(1)), q(fmpq(0)), small.str(4), tail.upper().str(3), Lam3.upper().str(6), (large/q1).str(4)))
print("number of zeros as a ball:", N.str(12), " boxes:", NB)
for y in ("0.1", "1", "5", "20", "60"):
    z = F(arb(y)); print("F(-%s+i0) = %s %s i" % (y, z.real.str(15, radius=False), z.imag.str(15, radius=False)))
print("RESULT certA q=(%s,%s) zeros=%s ; on the cut |F| >= %.4f min(0.886 y, q(1))" % (arg.g1, arg.g2, zeros, max(0, float(margin.lower()) - 5e-5)))
