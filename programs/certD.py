#!/usr/bin/env python3
"""Theorem 4, program D: five coefficients never suffice, in ball arithmetic (python-flint). Well below two minutes.

The theorem is due to Y. Umemoto (doi:10.5281/zenodo.24748879); this is a second proof by another route.

Usage:  certD.py                    F_T = F_0 + T F_1, q(v) = 1 + T (v-3/2), all real T <= 2
        certD.py --g2 1/8           control: q(v) = 1 + T (v-3/2) + (v-3/2)^2/8 for 0 <= T <= 3/16. This family ends
                                    at the stable operator of Theorem 1, so the certificate must fail, and it does.
Options: --t1 1.996 (border of the far zone), --k 150 (length of the power series).

Steps. (1) T in [t1,2): Rouche's theorem near W = infinity.  (2) A chain of discs for T from 0 to t1, for T from 0
to -1, and for S = -1/T from 1 to 0 (this is T <= -1). In each disc F_T has exactly one zero for every T of a small
interval; the intervals cover the range without gaps.  (3) One disc for T = 2 (a = 0).  For T > 2 there is a real
zero, by hand. Every disc lies in the open upper half plane, so its zero is neither Z = 0 nor on the cut.
"""
import argparse, sys
from flint import arb, acb, acb_series, fmpq, ctx

ap = argparse.ArgumentParser()
ap.add_argument("--g2", default="0"); ap.add_argument("--t1", type=float, default=1.996); ap.add_argument("--k", type=int, default=150)
LEN = 18; ctx.prec = 160; ctx.cap = LEN
pi = arb.pi(); half3 = fmpq(3, 2); one = arb(1)

def setup(K_, g2):
    """F_j = -sum_k W^k (A_k - B_k ln W) for q = 1 + g2 (v-3/2)^2 (j = 0) and q = v - 3/2 (j = 1)"""
    global K, coef, size
    K = K_; coef = []
    for q, dq in ((lambda v: 1 + g2*(v - half3)**2, lambda v: 2*g2*(v - half3)), (lambda v: v - half3, lambda v: fmpq(1))):
        A = [acb(0), acb(-pi.sqrt()/2*q(half3))]; B = [acb(0), acb(0)]
        for k in range(2, K + 1):
            v = fmpq(k + 2, 2); G = arb(v).gamma()/(arb(k + 1).gamma()*arb(k - 1).gamma()); Q = arb(q(v))
            psi = lambda x: arb(x).digamma()
            A.append(acb(G*(Q*(psi(k + 1) + psi(k - 1) - psi(v)/2) - arb(dq(v))/2))); B.append(acb(G*Q))
        coef.append((A, B))
    size = [[(abs(a) + abs(b)*30).upper() for a, b in zip(*c)] for c in coef]     # |ln W| <= 30 on all discs used

def taylor(w):
    """Taylor coefficients at w of the series of F_0, F_1 cut after k0 terms"""
    x = acb_series([w, 1]); L = x.log(); out = []
    k0 = min(K, int(70 + 7.2*float(abs(w).mid())**0.6667))
    for A, B in coef:
        a = acb_series([0]); b = acb_series([0])
        for k in range(k0, -1, -1): a = a*x + A[k]; b = b*x + B[k]
        s = b*L - a; out.append([s[j] for j in range(LEN)])
    return out, k0

def majorant(j, R, k0):
    """bounds for |W| <= R: the whole series of F_j, and its part k > k0. Terms k > K are at most the term k = K together."""
    assert R*(one + arb(K + 1)/2).sqrt()/(K*K)*4 < one/2
    t = [size[j][k]*R**k for k in range(K + 1)]; beyond = 2*t[K]
    return sum(t, arb(0)) + beyond, sum(t[k0 + 1:], arb(0)) + beyond

def one_zero(w, r, c0, c1):
    """True if c0 F_0 + c1 F_1 has exactly one zero in |W-w| < r, for all values of the balls c0, c1 (Rouche)."""
    tt, k0 = taylor(w); rho = abs(w).lower()/2; R = abs(w)*3/2
    M = [majorant(j, R, k0) for j in (0, 1)]
    c = [c0*tt[0][j] + c1*tt[1][j] for j in range(LEN)]
    whole = abs(c0)*M[0][0] + abs(c1)*M[1][0]; cut = abs(c0)*M[0][1] + abs(c1)*M[1][1]
    x = arb(r)/rho; assert x < one/2
    rest = whole*x**LEN/(1 - x) + 2*cut                                           # Cauchy estimates on |W-w| = |w|/2
    left = abs(c[0]) + sum((abs(c[j])*arb(r)**j for j in range(2, LEN)), arb(0)) + rest
    return bool(left < abs(c[1])*r)

def newton(w, c0, c1, n):
    for _ in range(n):
        tt, _k = taylor(w); w = w - (c0*tt[0][0] + c1*tt[1][0])/(c0*tt[0][1] + c1*tt[1][1])
        w = acb(w.real.mid(), w.imag.mid())
    return w

def chain(name, par, s0, s1, w):
    """cover the parameter interval from s0 to s1. Returns (last centre, number of discs, None or the place of failure)"""
    s = s0; step = (s1 - s0)/40; count = 0
    while (s1 - s)*(s1 - s0) > 0:
        st = step if abs(step) < abs(s1 - s) else s1 - s; done = False
        while not done:
            mid = s + st/2; w1 = newton(w, *par(arb(mid)), 3); C = par(arb(mid, abs(st)/2*1.0000001))
            size_w = float(abs(w1).mid()); im = float(w1.imag.mid())
            for f in (.03, .06, .1, .015):
                if f*size_w < .95*im and one_zero(w1, f*size_w, *C): done = True; break
            else:
                st /= 2
                if abs(st) < 1e-7: print("%s: stopped at %.4f after %d discs, W = %s" % (name, s, count, w.str(6, radius=False))); return w, count, s
        s += st; w = w1; count += 1; step = st*1.5
    print("%s: covered from %g to %g, %d discs, last zero near W = %s" % (name, s0, s1, count, w.str(6, radius=False)))
    return w, count, None

def far_zone(t1):
    """u = 1/W:  F = eta - 12 q(0) u^2 + 1440 q(-1) u^4 + R, eta = 1-T/2, |R| <= Lambda_5 |u|^5 for |arg W| <= 2 pi/3.
    Rouche on |u-u0| = |u0|/2, u0^2 = eta/(12 q(0)) < 0, needs 5760 (1.5|u0|)^4 + Lambda_5 (1.5|u0|)^5 < 9 |q(0)| |u0|^2.
    For t1 <= T < 2: |q(0)| = 3T/2-1 and |q(-1)| = 5T/2-1 <= 4; the inequality for T = t1 implies the others."""
    def f(t):                                        # |Gamma(7+it) Gamma(5+it) Gamma(-3/2-it/2)| (1+2|3+it/2|) e^(2 pi t/3)
        s = pi*t; a = 2*s*(-s).exp()/(1 - (-2*s).exp()) if t > arb(.02) else one; m = lambda k: (k*k + t*t).sqrt()
        return a*(m(1)*m(2)*m(3)*m(4))**2*m(5)*m(6)*(pi/(s/2).cosh()).sqrt()*4/(m(1)*m(3))*(1 + 2*(9 + t*t/4).sqrt())*(2*s/3).exp()
    n = 2400; h = arb(60)/n
    S = sum((f(arb(((i + arb(1)/2)*h).mid(), (.5001*h).upper())) for i in range(n)), arb(0))*h
    # t >= 60: m(k) <= 1.1 t, s/sinh s <= 2.001 s e^-s, 1+2|3+it/2| <= 1.2 t, so f <= 200 t^10 e^(-7 pi t/12)
    lam = 7*pi/12; S += 200*arb(60)**10*(-60*lam).exp()/(lam - one/6)
    L5 = S/pi; q0 = 3*arb(t1)/2 - 1; u0 = ((1 - arb(t1)/2)/(12*q0)).sqrt()
    left = 5760*(1.5*u0)**4 + L5*(1.5*u0)**5; right = 9*q0*u0**2
    print("far zone %g <= T < 2: Lambda_5 <= %s, |u0| = %s, %s < %s" % (t1, L5.upper().str(5, radius=False), u0.str(4, radius=False), left.upper().str(4, radius=False), right.lower().str(4, radius=False)))
    return bool(left < right)

def main():
    arg = ap.parse_args(); p = arg.g2.split("/"); g2 = fmpq(int(p[0]), int(p[1]) if len(p) > 1 else 1)
    setup(arg.k, g2); plus = lambda T: (one, T)
    if g2 != 0:
        w0 = newton(acb(-21.757, 0.912), one, arb(0), 8); print("T = 0: zero at W =", w0.str(8, radius=False))
        _, n, stop = chain("0 <= T <= 3/16", plus, 0.0, 0.1875, w0)
        print("RESULT certD control g2=%s: %s" % (arg.g2, "certificate fails, as it must (at T = %.4f)" % stop if stop is not None else "NO FAILURE"))
        return
    ok = far_zone(arg.t1); w0 = newton(acb(-17.54, 2.62), one, arb(0), 8)
    print("T = 0, minimal operator: zero at W = %s, Z = %s" % (w0.str(10, radius=False), (w0*4*(pi/24).sqrt()).str(7, radius=False)))
    _, n1, e1 = chain("0 <= T <= t1", plus, 0.0, arg.t1, w0)
    w1, n2, e2 = chain("-1 <= T <= 0", plus, 0.0, -1.0, w0)
    _, n3, e3 = chain("T <= -1, S = -1/T", lambda S: (-S, one), 1.0, 0.0, w1)
    w2 = newton(acb(-74.167, 25.943), one, arb(2), 8); r = .01*float(abs(w2).mid()); t2 = one_zero(w2, r, one, arb(2))
    print("T = 2 (a = 0): one zero within %.2f of W = %s: %s" % (r, w2.str(8, radius=False), t2))
    ok = ok and t2 and e1 is None and e2 is None and e3 is None
    print("RESULT certD", "zero Z != 0 for every T <= 2 ; discs %d" % (n1 + n2 + n3 + 1) if ok else "NOT CERTIFIED")

if __name__ == "__main__": main()
