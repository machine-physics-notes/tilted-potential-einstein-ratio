"""The staircase family: mirror-symmetric potentials with ONE well per period whose ratio R = D/(mu kT)
comes arbitrarily close to 2/(1 + sqrt(n)), n = number of risers. Exact R with error bounds from dmu.solve.

Half period [0, 1/2]: riser 1 of width l1, then (n-1) times [tread of width g, riser of width rho]; the top is at 1/2.
V rises by  L + a_k + F*width  on riser k (so the climb in the tilted potential is L + a_k) and by eps on each tread.
a_1 = log((1 + sqrt n) rho^2 / l1^2) rounded to 6 decimals, a_k = 0 otherwise; F = L f.
Leading-order prediction (one-way hopping, waits t_k proportional to q_k exp(a_k)):
    R* = sum t_k^2 / (2 (sum t_k)(sum t_k l_k)),   q_k = (l_k + u_left)(l_k + u_right),
    u = 1/f next to a tread, 1/(1/width + 2 f) next to a mirrored riser.
"""
import math, sys, time
from fractions import Fraction as Q
from dmu import solve, show

def staircase(n, L, f, rho, g, eps=Q(1, 100)):
    rho, g, L, f = Q(rho), Q(g), Q(L), Q(f)
    F = L * f
    l1 = Q(1, 2) - (n - 1) * (rho + g)
    assert l1 > 0
    a1 = Q(round(math.log((1 + math.sqrt(n)) * float(rho) ** 2 / float(l1) ** 2) * 10 ** 6), 10 ** 6)
    x, V = Q(0), Q(0)
    half = [(x, V)]
    widths = [l1] + [rho] * (n - 1)
    for k, w in enumerate(widths):
        if k > 0:
            x += g; V += eps; half.append((x, V))
        x += w; V += L + (a1 if k == 0 else 0) + F * w; half.append((x, V))
    assert x == Q(1, 2)
    assert all(half[i + 1][1] > half[i][1] for i in range(len(half) - 1))      # strictly increasing: one well
    nodes = half + [(1 - a, b) for a, b in reversed(half[:-1])]
    # leading-order waits
    ff = float(f); ut = 1 / ff
    q = []
    for k, w in enumerate(widths):
        w = float(w)
        left = 1 / (1 / float(l1) + 2 * ff) if k == 0 else ut
        right = 1 / (1 / w + 2 * ff) if k == n - 1 else ut
        q.append((w + left) * (w + right))
    t = [q[k] * math.exp(float(a1) if k == 0 else 0.0) for k in range(n)]
    Rstar = sum(x * x for x in t) / (2 * sum(t) * sum(tk * float(w) for tk, w in zip(t, widths)))
    return nodes, F, Rstar, float(V)

if __name__ == "__main__":
    t0 = time.time()
    print(" n      L        F      height     exact R (certified)                    R*        2/(1+sqrt n)")
    for n in (2, 3, 5, 10, 26, 101, 401, 1601):
        for L in (50, 2000):
            rho = g = Q(1, 400 * n)
            f = 40000 * n
            nodes, F, Rstar, height = staircase(n, L, f, rho, g)
            r = solve(nodes, F, 400)
            R = r["R"]
            print("%5d %5d %9.2e %9.2e   %s   %.8f  %.8f" % (n, L, float(F), height, show(R, 12), Rstar, 2 / (1 + math.sqrt(n))), flush=True)
    print("%.1f s" % (time.time() - t0))
