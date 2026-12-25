"""Rigorous upper bound on R = D/(mu kT) for a SMOOTH potential V(x) = sum_n a_n cos(2 pi n x).

Lemma (robustness). If |V1 - V2| <= delta everywhere, then  e^{-8 delta} <= R(V1)/R(V2) <= e^{8 delta}  at the same F.
Reason: with U = V - F x the three averages are integrals of positive functions,
  <A> ~ int e^{U(x)-U(y)},  <A B> ~ int e^{U(z)-U(y)},  <A^2 B> ~ int e^{U(x)+U(z)-U(y1)-U(y2)},
over regions that do not depend on V, with the same constant prefactors; changing V by at most delta changes the
exponents by at most 2 delta, 2 delta and 4 delta, and R = <A^2 B>/(<A><A B>).

Use: V2 = the piecewise-linear interpolant of V1 at M equally spaced nodes with node values rounded to rationals.
Then delta <= max|V''| / (8 M^2) + rounding, and max|V''| <= sum |a_n| (2 pi n)^2. R(V2) is enclosed by dmu.solve.
"""
import sys, json
from fractions import Fraction as Q
import mpmath as mp
from dmu import solve, show
from flint import arb

def certify(a, F, M, prec=400, verbose=True):
    """a: list of decimal strings a_1..a_N; F: decimal string. Returns (upper bound on R, ball of R_pl, delta, height bound)."""
    mp.mp.dps = 50
    aq = [Q(s) for s in a]
    nodes = []
    for i in range(M + 1):
        x = Q(i % M, M)
        v = sum(mp.mpf(c.numerator) / c.denominator * mp.cos(2 * mp.pi * (n + 1) * mp.mpf(x.numerator) / x.denominator) for n, c in enumerate(aq))
        nodes.append((Q(i, M), Q(int(mp.nint(v * 10 ** 20)), 10 ** 20)))
    nodes[-1] = (Q(1), nodes[0][1])
    pi_up = Q(31416, 10000)
    d2 = sum(abs(c) * (2 * pi_up * (n + 1)) ** 2 for n, c in enumerate(aq))        # >= max |V''|
    delta = d2 / (8 * M * M) + Q(2, 10 ** 20)
    r = solve(nodes, F, prec)
    R = r["R"]
    up = R.upper() * (arb(8) * arb(str(float(delta) * (1 + 1e-12)))).exp().upper()
    vals = [v for _, v in nodes]
    height = max(vals) - min(vals) + 2 * delta
    slope = sum(abs(c) * 2 * pi_up * (n + 1) for n, c in enumerate(aq))             # >= max |V'|
    if verbose:
        print("M = %d: R(interpolant) = %s, delta <= %.3e, certified R(V) <= %s, height <= %.6f, v ~ %s"
              % (M, show(R, 14), float(delta), up.str(12, radius=False), float(height), r["v"].mid().str(5, radius=False)), flush=True)
    return up, R, delta, height

if __name__ == "__main__":
    a = sys.argv[1].split(","); F = sys.argv[2]
    for M in (500, 1000, 2000, 4000, 8000):
        certify(a, F, M)
