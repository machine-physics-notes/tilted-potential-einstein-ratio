"""Structured family: a comb of m narrow wells cut into a plateau, one flat-bottomed main well, two ramps.

Mirror-symmetric potential of period 1 and height H:
  main well: V = 0 on an interval of length b centred at x = 1/2;
  ramps of length r on both sides, piecewise linear through (rho1 r, alpha1 H), (rho2 r, alpha2 H) to (r, H);
  plateau V = H on the rest (length 1 - b - 2r, centred at x = 0), with m equally spaced triangular notches of
  half-width w and depth d (bottom at H - d).
For each m the ratio R = D/(mu kT) is minimised over b, r, the ramp shape, w, d and the force F at fixed H, and H is
lowered until the minimum reaches 1. Double precision here; the lowest violating member for each m is certified with
dmu.py by comb_certify.py.
"""
import json
import sys
import time

import numpy as np
from numba import njit
from scipy.optimize import minimize

GX, GW = np.polynomial.legendre.leggauss(16)
GX = 0.5 * (GX + 1.0)
GW = 0.5 * GW


@njit(cache=True)
def phi(z):
    if abs(z) < 1e-5:
        return 1.0 + z / 2 + z * z / 6
    return np.expm1(z) / z


@njit(cache=True)
def R_nu(x, V, F, GX, GW):
    """x: M+1 increasing nodes with x[M] = x[0] + 1; V: M+1 values with V[M] = V[0]. Returns R, v."""
    M = x.shape[0] - 1
    h = np.empty(M)
    s = np.empty(M)
    for i in range(M):
        h[i] = x[i + 1] - x[i]
        s[i] = (V[i + 1] - V[i]) / h[i] - F
    beta = 0.0
    for i in range(M):
        beta = beta * np.exp(s[i] * h[i]) + h[i] * phi(s[i] * h[i])
    den = -np.expm1(-F)
    a = np.empty(M + 1)
    a[0] = beta / den
    for i in range(M):
        a[i + 1] = a[i] * np.exp(s[i] * h[i]) + h[i] * phi(s[i] * h[i])
    b = np.empty(M + 1)
    beta = 0.0
    for i in range(M - 1, -1, -1):
        beta = beta * np.exp(s[i] * h[i]) + h[i] * phi(s[i] * h[i])
    b[M] = beta / den
    for i in range(M - 1, -1, -1):
        b[i] = b[i + 1] * np.exp(s[i] * h[i]) + h[i] * phi(s[i] * h[i])
    I = 0.0
    J = 0.0
    K = 0.0
    for i in range(M):
        for q in range(GX.shape[0]):
            t = GX[q] * h[i]
            A = a[i] * np.exp(s[i] * t) + t * phi(s[i] * t)
            r = h[i] - t
            B = b[i + 1] * np.exp(s[i] * r) + r * phi(s[i] * r)
            wq = GW[q] * h[i]
            I += wq * A
            J += wq * A * B
            K += wq * A * A * B
    return K / (I * J), 1.0 / I


def nodes(p, m, H):
    """p = (b, r, rho1, rho2, alpha1, alpha2, w_rel, d_rel). Returns x, V over one period starting at the left end of
    the main well (x0 = 1/2 - b/2), as arrays with the closing node."""
    b, r, r1, r2, a1, a2, wrel, drel = p
    r1, r2 = min(r1, r2), max(r1, r2)
    a1, a2 = min(a1, a2), max(a1, a2)
    Lp = 1.0 - b - 2 * r
    pitch = Lp / m
    w = wrel * pitch / 2
    d = drel * H
    xs = [0.0, b]                                  # measured from the left end of the main well
    Vs = [0.0, 0.0]
    for rho, al in ((r1, a1), (r2, a2), (1.0, 1.0)):
        xs.append(b + rho * r); Vs.append(al * H)
    top0 = b + r
    for k in range(m):
        c = top0 + (k + 0.5) * pitch
        if c - w > xs[-1] + 1e-12:
            xs.append(c - w); Vs.append(H)
        xs.append(c); Vs.append(H - d)
        xs.append(c + w); Vs.append(H)             # w_rel <= 0.98, so neighbouring notches never touch
    end = top0 + Lp
    if end > xs[-1] + 1e-12:
        xs.append(end); Vs.append(H)
    for rho, al in ((r2, a2), (r1, a1)):
        xs.append(end + (1 - rho) * r); Vs.append(al * H)
    xs.append(1.0); Vs.append(0.0)
    x = np.array(xs); V = np.array(Vs)
    keep = np.concatenate([[True], np.diff(x) > 1e-12])
    return x[keep], V[keep]


LO = np.array([0.005, 0.02, 0.01, 0.5, 0.0, 0.3, 0.05, 0.2])
HI = np.array([0.40, 0.45, 0.5, 0.99, 0.7, 1.0, 0.98, 1.0])


def Rp(q, m, H):
    p = np.clip(q[:8], LO, HI)
    if p[0] + 2 * p[1] > 0.95:
        return 2.0
    x, V = nodes(p, m, H)
    R, v = R_nu(x, V, float(q[8]), GX, GW)
    if not np.isfinite(R):
        return 2.0
    return R


def optimise(q0, m, H, rng, restarts=3):
    best = None
    bounds = list(zip(LO, HI)) + [(0.6 * H, 40 * H)]
    starts = [np.array(q0, float)]
    for _ in range(restarts):
        q = starts[0].copy()
        q[:8] = np.clip(q[:8] * np.exp(rng.normal(0, 0.15, 8)), LO, HI)
        q[8] *= float(np.exp(rng.normal(0, 0.08)))
        starts.append(q)
    for q in starts:
        r = minimize(Rp, q, args=(m, H), method="Nelder-Mead", options=dict(maxiter=6000, maxfev=6000, xatol=1e-7, fatol=1e-12))
        r = minimize(Rp, r.x, args=(m, H), method="L-BFGS-B", bounds=bounds, options=dict(maxiter=500, ftol=1e-15))
        if best is None or r.fun < best[0]:
            best = (float(r.fun), r.x.copy())
    return best


Q0 = [0.05, 0.1375, 0.09, 0.91, 0.32, 0.69, 0.55, 0.93, 17.7]       # read off the grid optimum at H = 8.9 (m = 15)

if __name__ == "__main__":
    m = int(sys.argv[1])
    H = float(sys.argv[2]) if len(sys.argv) > 2 else 9.5
    q = np.array(json.loads(sys.argv[3])) if len(sys.argv) > 3 else np.array(Q0)
    rng = np.random.default_rng(100 + m)
    log = []
    step = 0.25
    t0 = time.time()
    last = None
    nonv = 0
    while H > 2.0:
        R, q2 = optimise(q, m, H, rng)
        p = np.clip(q2[:8], LO, HI)
        log.append(dict(m=m, H=H, R=R, F=float(q2[8]), p=[float(v) for v in p]))
        print("m %d  H %.3f  min R %.8f  F %.3f  b %.3f r %.3f ramp (%.2f,%.2f)(%.2f,%.2f) w_rel %.2f d_rel %.2f  %.0f s"
              % (m, H, R, q2[8], p[0], p[1], min(p[2], p[3]), min(p[4], p[5]), max(p[2], p[3]), max(p[4], p[5]), p[6], p[7], time.time() - t0), flush=True)
        json.dump(log, open("comb_m%d.json" % m, "w"), indent=1)
        if R < 1 - 1e-9:
            last = (H, q2.copy()); q = q2; H = round(H - step, 6)
        elif step > 0.05 and last is not None:
            H0, q = last; step = 0.05; H = round(H0 - step, 6)
        else:
            nonv += 1
            if nonv >= 2 or last is None:
                break
            q = q2; H = round(H - step, 6)
