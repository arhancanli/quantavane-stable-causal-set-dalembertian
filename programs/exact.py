#!/usr/bin/env python3
"""Exact rational checks for the operator of Theorem 1 and for the minimal operator. Standard library only, instant.

With p(v) = sum_n b_n (v)_n/n!  the infrared conditions in four dimensions are (Lemma 1)
    p(1/2) = p(1) = p(3/2) = 0,   a = -3 p'(1),   p'(3/2) = -8/(3 sqrt 6).
Every number below is multiplied by sqrt 6, so that it is rational.
Control: with one coefficient changed (464 -> 465) the conditions must fail.
It also prints the two numbers used in the rough estimate of the fluctuations:
    sum beta_n^2   and   J = sum_{n,m} beta_n beta_m binom(n+m,n)/2^(n+m+1),   b = (4/sqrt 6) beta.
"""
from fractions import Fraction as Q
from math import comb, factorial

def rising(v, n):                                     # (v)_n and its derivative
    x, dx = Q(1), Q(0)
    for k in range(n): x, dx = x*(v + k), dx*(v + k) + x
    return x, dx
def p(b, v): return sum(bn*rising(v, n)[0]/factorial(n) for n, bn in enumerate(b))
def dp(b, v): return sum(bn*rising(v, n)[1]/factorial(n) for n, bn in enumerate(b))
def conditions(a, b):
    return [p(b, Q(1, 2)) == 0, p(b, Q(1)) == 0, p(b, Q(3, 2)) == 0, a == -3*dp(b, Q(1)), dp(b, Q(3, 2)) == Q(-8, 3)]
def from_q(q, L):                                     # b_n = sum_m (-1)^m binom(n,m) p(-m)
    P = lambda v: -Q(16, 3)*(v - Q(1, 2))*(v - 1)*(v - Q(3, 2))*q(v)
    return [sum((-1)**m*comb(n, m)*P(Q(-m)) for m in range(n + 1)) for n in range(L + 2)]
ok = True
for name, a, b, q in (("Theorem 1", Q(-15, 4), [Q(x, 2) for x in (8, -97, 323, -538, 464, -160)], lambda v: 1 + v*(2*v - 3)/16),
                      ("minimal", Q(-4), [Q(4*x) for x in (1, -9, 16, -8)], lambda v: Q(1))):
    c = conditions(a, b); same = from_q(q, len(b) - 1) == b + [0]
    beta = [x/4 for x in b]
    J = sum(beta[n]*beta[m]*Q(comb(n + m, n), 2**(n + m + 1)) for n in range(len(b)) for m in range(len(b)))
    print("%-9s: conditions %s, coefficients from q %s, a = -4 q(1) %s, sum beta^2 = %.1f, J = %.4f"
          % (name, c, same, a == -4*q(Q(1)), float(sum(x*x for x in beta)), float(J)))
    ok = ok and all(c) and same and a == -4*q(Q(1))
bad = conditions(Q(-15, 4), [Q(x, 2) for x in (8, -97, 323, -538, 465, -160)])
print("control, 465 for 464:", bad)
ok = ok and not all(bad)
print("RESULT exact", "all conditions hold, control fails as it must" if ok else "MISMATCH")
