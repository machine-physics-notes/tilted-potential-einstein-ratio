"""Local refinement of the violations found by search_authors_family.py, staying inside the authors' family
(c_n in [-1,1], W <= Wmax, F <= 2 max V'). Double precision, search only."""
import numpy as np, json, sys, time
from scipy.optimize import minimize
from fastR import R_batch, cos_series
M = 256
def R_of(z, N, Wmax):
    c = np.clip(z[:N], -1, 1); W = min(max(z[N], 0.1), Wmax); phi = min(max(z[N + 1], 1e-3), 1.0)
    V, amp, smax = cos_series(c[None, :], np.array([W]), M)
    F = 2 * phi * smax[0]
    R, v = R_batch(V, np.array([F]))
    return float(R[0]), c, W, F, float(v[0]), float(smax[0])
hits = json.load(open("search_authors_family.json"))
t0 = time.time(); out = []
for N in (5,):
    for R0, c0, W0, F0, v0 in hits[str(N)]["worst"][:2]:
        for Wmax in (20.0, 16.0, 12.0):
            V, amp, smax = cos_series(np.array([c0]), np.array([W0]), M)
            z = np.array(list(c0) + [min(W0, Wmax), F0 / (2 * smax[0])])
            best = None
            for rep in range(6):
                res = minimize(lambda q: R_of(q, N, Wmax)[0], z, method="Nelder-Mead",
                               options=dict(maxiter=6000, xatol=1e-9, fatol=1e-12, adaptive=True))
                z = res.x
            R, c, W, F, v, sm = R_of(z, N, Wmax)
            c = c / np.abs(c).max()
            out.append(dict(N=N, Wmax=Wmax, R=R, c=c.tolist(), W=W, F=F, v=v, slope_max=sm))
            print("N %d Wmax %g: R %.6f W %.4f F %.4f (2 max V' = %.2f) v %.3g c %s  %.0f s" % (N, Wmax, R, W, F, 2 * sm, v, np.round(c, 5).tolist(), time.time() - t0), flush=True)
json.dump(out, open("refine_cos.json", "w"), indent=1)
