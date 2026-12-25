"""Random paths for a particle in a tilted piecewise-linear periodic potential, without a time step.

Motion: dx = (F - V'(x)) dt + sqrt(2) dW   (kT = 1, free diffusion constant 1, period 1).
V is linear between the nodes of a uniform grid, so between two neighbouring nodes the drift c = F - V' is constant.

The walker is followed from kink to kink. Standing on node k it leaves the interval [x_(k-1), x_(k+1)] through one of
the two ends. For that local problem (start at the kink in the middle, drift cL on the left half, cR on the right half)
the probability of each exit and the mean and variance of the waiting time, given the exit, follow from the Laplace
transform u(lambda) = E[exp(-lambda tau); exit side], which solves u'' + c u' = lambda u on each half (local_exit below;
the derivatives in lambda are taken numerically at 50 digits). By the strong Markov property the waiting times of
successive jumps are independent given the sequence of nodes visited. So for the time T to advance by one period

    E[T]   = E[ sum of conditional means ],
    Var[T] = E[ sum of conditional variances ] + Var[ sum of conditional means ]      (law of total variance),

and both are estimated by drawing node sequences at random. Successive period-crossing times are independent and equally
distributed, so by the renewal theorem  v = 1/E[T]  and  D = Var[T] / (2 E[T]^3).  The mobility is taken as a
difference quotient (v(F+d) - v(F-d)) / (2d) from separate runs.

What this is and is not: the paths are random and no global formula for v, D or mu enters; the only analytic input is
the exit problem of ONE kink with its two neighbouring segments, which test_local.py checks against plain time-stepping.
It is not a time-stepped simulation of the whole potential (that costs about 1e13 steps for this example).
"""
import json
import sys
import time

import mpmath as mp
import numpy as np
from numba import njit, prange, set_num_threads


def local_exit(cL, cR, a, b, dps=50):
    """Start at 0 in [-a, b]; drift cL on (-a, 0), cR on (0, b). Returns pR, pL, mR, mL, vR, vL:
    exit probabilities, and mean and variance of the exit time given the exit side."""
    mp.mp.dps = dps
    cL, cR, a, b = mp.mpf(cL), mp.mpf(cR), mp.mpf(a), mp.mpf(b)

    def u0(lam, right):
        kL = mp.sqrt(cL * cL / 4 + lam)
        kR = mp.sqrt(cR * cR / 4 + lam)
        sL, chL = mp.sinh(kL * a), mp.cosh(kL * a)
        sR, chR = mp.sinh(kR * b), mp.cosh(kR * b)
        # left:  u = exp(-cL y/2) [A sinh(kL (y+a)) + GL cosh(kL (y+a))],  u(-a) = boundary value on the left
        # right: u = exp(-cR y/2) [B sinh(kR (b-y)) + GR cosh(kR (b-y))],  u(b)  = boundary value on the right
        GL = (0 if right else 1) * mp.exp(-cL * a / 2)
        GR = (1 if right else 0) * mp.exp(cR * b / 2)
        # continuity of u and u' at 0, unknowns A and B
        m11, m12, r1 = sL, -sR, GR * chR - GL * chL
        m21 = -cL / 2 * sL + kL * chL
        m22 = cR / 2 * sR + kR * chR
        r2 = -(-cL / 2 * GL * chL + kL * GL * sL) + (-cR / 2 * GR * chR - kR * GR * sR)
        det = m11 * m22 - m12 * m21
        A = (r1 * m22 - m12 * r2) / det
        return A * sL + GL * chL

    out = {}
    for right in (True, False):
        f0, f1, f2 = mp.taylor(lambda l: u0(l, right), 0, 2)        # f, f', f''/2 at lambda = 0
        p = f0
        m = -f1 / f0
        second = 2 * f2 / f0
        out[right] = (p, m, second - m * m)
    pR, mR, vR = out[True]
    pL, mL, vL = out[False]
    assert abs(pR + pL - 1) < mp.mpf(10) ** (-30), (pR, pL)
    return float(pR), float(pL), float(mR), float(mL), float(vR), float(vL)


def tables(vals_half, F):
    """vals_half: V at x = 0, h, ..., 1/2 (uniform grid), mirrored about 1/2. Returns the jump tables for one period."""
    K = len(vals_half) - 1
    V = [mp.mpf(str(v)) for v in vals_half] + [mp.mpf(str(v)) for v in vals_half[-2::-1]]     # M + 1 values, V[M] = V[0]
    M = 2 * K
    h = mp.mpf(1) / M
    F = mp.mpf(str(F))
    c = [F - (V[i + 1] - V[i]) / h for i in range(M)]                 # drift on segment i = (x_i, x_(i+1))
    T = np.zeros((6, M))
    for k in range(M):
        T[:, k] = local_exit(c[(k - 1) % M], c[k], h, h)
    return T, M


@njit(parallel=True, cache=True)
def simulate(pR, mR, mL, vR, vL, M, per_chunk, nchunk, seed):
    """Each chunk: per_chunk crossings of one period. Returns per chunk: sum of S, sum of S^2, sum of W, jumps,
    where S = sum of conditional means and W = sum of conditional variances along one crossing."""
    out = np.zeros((nchunk, 4))
    for ch in prange(nchunk):
        np.random.seed(seed + ch)
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        hops = 0.0
        for _ in range(per_chunk):
            pos = 0
            sm = 0.0
            sv = 0.0
            while pos < M:
                k = pos % M
                if np.random.random() < pR[k]:
                    sm += mR[k]
                    sv += vR[k]
                    pos += 1
                else:
                    sm += mL[k]
                    sv += vL[k]
                    pos -= 1
                hops += 1.0
            s1 += sm
            s2 += sm * sm
            s3 += sv
        out[ch, 0] = s1
        out[ch, 1] = s2
        out[ch, 2] = s3
        out[ch, 3] = hops
    return out


def estimate(out, per_chunk):
    """Global estimates and standard errors from the scatter of the chunks."""
    n = out.shape[0]
    def vD(rows):
        N = rows.shape[0] * per_chunk
        ET = rows[:, 0].sum() / N
        VT = rows[:, 2].sum() / N + rows[:, 1].sum() / N - ET * ET
        return 1 / ET, VT / (2 * ET ** 3), ET, VT
    v, D, ET, VT = vD(out)
    # jackknife over chunks
    jv = np.empty(n)
    jD = np.empty(n)
    for i in range(n):
        rows = np.delete(out, i, axis=0)
        jv[i], jD[i], _, _ = vD(rows)
    se_v = np.sqrt((n - 1) / n * ((jv - jv.mean()) ** 2).sum())
    se_D = np.sqrt((n - 1) / n * ((jD - jD.mean()) ** 2).sum())
    return dict(v=v, se_v=se_v, D=D, se_D=se_D, ET=ET, VarT=VT, crossings=n * per_chunk, jumps_per_crossing=out[:, 3].sum() / (n * per_chunk))


M16 = [0, "4.6", "6.8", "7.8", "9.2", "10.3", 16, 4, "15.9", "4.1", 16]
M30 = [0, "7.3", "9.9", "10.7", "11.6", "12.6", "13.4", "14.1", 15, "15.8", "16.6", "17.2", "18.3", 19, "20.6", "18.7", 30,
       "22.3", "11.3", "12.1", "29.8"]
M12 = [0, "3.4", "5.5", "6.4", "7.8", 12, 2, "12.01", 2, 12, "1.9"]
EXAMPLES = {"m16": M16, "m30": M30, "m12": M12}

if __name__ == "__main__":
    name, F, per_chunk, nchunk, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    threads = int(sys.argv[6]) if len(sys.argv) > 6 else 12
    set_num_threads(threads)
    t0 = time.time()
    T, M = tables(EXAMPLES[name], F)
    out = simulate(T[0], T[2], T[3], T[4], T[5], M, per_chunk, nchunk, seed)
    res = estimate(out, per_chunk)
    res.update(example=name, F=F, per_chunk=per_chunk, nchunk=nchunk, seed=seed, seconds=round(time.time() - t0, 1))
    print(json.dumps(res))
