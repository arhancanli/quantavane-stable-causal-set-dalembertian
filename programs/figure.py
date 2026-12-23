#!/usr/bin/env python3
"""Figure 1 and the numbers quoted for the spectral density (numpy, scipy, matplotlib). About one second. Not a proof.

Usage:  figure.py [output.pdf]        default: ../paper/figure.pdf ;  figure.py none   prints the numbers only
Left:   arg F(-y+i0)/pi along the cut, from y = infinity (value 0) to y = 0. Rise minus one = number of zeros.
Right:  the spectral density r(m) of the operator of Theorem 1.
"""
import sys
import numpy as np
from scipy.special import loggamma, j1

pi = np.pi; h = .05; t = -.5 + 1j*np.arange(-14, 70, h); k = 4*np.sqrt(pi/24)
def F_on_cut(m, g1, g2):                              # W = -m/k + i0
    v = -(1 + t)/2; w = -h/(2*pi)*np.exp(loggamma(t + 2) + loggamma(t) + loggamma(1 - t/2) - 1j*pi*t)*(1 + g1*v + g2*v*v)
    return np.concatenate([np.exp(-np.outer(np.log(p/k), t))@w for p in np.array_split(m, 20)])
def density(m): f = 4/np.sqrt(6)*F_on_cut(m, 3/16, 1/8); return f.imag/(pi*np.abs(f)**2)
u = (np.arange(4000) + .5)*30/4000; m = u*u; dm = 2*u*30/4000; r = density(m)     # midpoint rule in u = sqrt(m), m <= 900
total, plus, minus = np.sum(r*dm), np.sum(np.maximum(r, 0)*dm), np.sum(np.minimum(r, 0)*dm)
print("int r dm = %.5f, positive part %.2f, negative part %.2f, r(0+) = %.3f, first change of sign at m = %.1f" % (total, plus, minus, r[0], m[np.argmax(r < 0)]))
H = lambda tau: np.sum(r*np.sqrt(m)*j1(np.sqrt(m)*tau)*dm)/(4*pi*tau)
print("H(tau):", ", ".join("H(%g) = %.3f" % (x, H(x)) for x in (.01, .5, 1, 2, 4, 8)), "| (1/8 pi) int |r| m dm = %.2f" % (np.sum(np.abs(r)*m*dm)/(8*pi)))
y = np.logspace(3, -2, 3000); rise = {}
for name, g in (("minimal", (0, 0)), ("new", (3/16, 1/8))): a = np.unwrap(np.angle(F_on_cut(y, *g))); rise[name] = (a - 2*pi*round(a[0]/(2*pi)))/pi
print("rise of the argument over pi: minimal %.4f, operator of Theorem 1 %.4f" % (rise["minimal"][-1], rise["new"][-1]))
out = sys.argv[1] if len(sys.argv) > 1 else "../paper/figure.pdf"
if out != "none":
    import matplotlib; matplotlib.use("pdf"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.linewidth": .6, "pdf.fonttype": 42})
    fig, (A, B) = plt.subplots(1, 2, figsize=(6.4, 2.55))
    A.semilogx(y, rise["minimal"], color="#b2182b", ls="--", lw=1.3); A.semilogx(y, rise["new"], color="#2166ac", lw=1.5)
    A.set_xlim(1e3, 1e-2); A.set_ylim(-.7, 3.3); A.set_yticks([0, 1, 2, 3]); A.grid(axis="y", lw=.4, color="#cccccc")
    A.text(1.4e-2, 2.1, "minimal operator:\nrise 3, two zeros", color="#b2182b", ha="right", va="center", fontsize=8)
    A.text(1.4e-2, .2, "Theorem 1:\nrise 1, no zero", color="#2166ac", ha="right", va="center", fontsize=8)
    A.set_xlabel(r"$|Z|$ on the cut, from $\infty$ to $0$"); A.set_ylabel(r"$\arg(-g)\,/\,\pi$")
    x = np.linspace(.01, 110, 1500); d = density(x); B.axhline(0, color="black", lw=.6)
    B.fill_between(x, d, 0, where=d > 0, color="#2166ac", alpha=.25, lw=0); B.fill_between(x, d, 0, where=d < 0, color="#b2182b", alpha=.25, lw=0); B.plot(x, d, color="black", lw=1.1)
    B.set_xlim(0, 110); B.set_xlabel(r"$m$ (mass squared, units $\sqrt{\rho}$)"); B.set_ylabel(r"$r(m)$")
    fig.tight_layout(w_pad=2); fig.savefig(out, metadata={"CreationDate": None}); print("written:", out)
ok = abs(total + 1) < 1e-3 and plus > 0 > minus and abs(rise["minimal"][-1] - 3) < .02 and abs(rise["new"][-1] - 1) < .02
print("RESULT figure", "int r dm = -1 within 0.001; r takes both signs; rises 3 and 1" if ok else "MISMATCH")
