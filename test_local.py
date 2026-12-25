"""Check local_exit (hop.py) against plain time-stepping of one kink with its two neighbouring segments.

Euler-Maruyama, dx = c(x) dt + sqrt(2 dt) N(0,1), c = cL for x < 0 and cR for x >= 0, start at 0, stop on leaving
[-a, b]. Two time steps are run so that the remaining step-size error can be seen. No formula enters the simulation.
"""
import json
import sys
import time

import numpy as np
from numba import njit, prange, set_num_threads

from hop import local_exit


@njit(parallel=True, cache=True)
def brute(cL, cR, a, b, dt, per_chunk, nchunk, seed):
    out = np.zeros((nchunk, 5))                 # exits right, sum t right, sum t^2 right, sum t left, sum t^2 left
    s = np.sqrt(2 * dt)
    for ch in prange(nchunk):
        np.random.seed(seed + ch)
        nr = 0.0
        t1r = 0.0
        t2r = 0.0
        t1l = 0.0
        t2l = 0.0
        for _ in range(per_chunk):
            x = 0.0
            n = 0
            while -a < x < b:
                c = cL if x < 0 else cR
                x += c * dt + s * np.random.standard_normal()
                n += 1
            t = n * dt
            if x >= b:
                nr += 1
                t1r += t
                t2r += t * t
            else:
                t1l += t
                t2l += t * t
        out[ch, 0] = nr
        out[ch, 1] = t1r
        out[ch, 2] = t2r
        out[ch, 3] = t1l
        out[ch, 4] = t2l
    return out


def summarize(out, per_chunk):
    N = out.shape[0] * per_chunk
    nr = out[:, 0].sum()
    nl = N - nr
    pR = nr / N
    mR = out[:, 1].sum() / nr
    vR = out[:, 2].sum() / nr - mR ** 2
    mL = out[:, 3].sum() / nl
    vL = out[:, 4].sum() / nl - mL ** 2
    se = dict(pR=np.sqrt(pR * (1 - pR) / N), mR=np.sqrt(vR / nr), mL=np.sqrt(vL / nl))
    return dict(pR=pR, mR=mR, mL=mL, vR=vR, vL=vL, se=se, n_right=int(nr), n_left=int(nl))


CASES = {
    "maximum, symmetric interval": (-20.0, 25.0, 0.05, 0.05),
    "slope": (30.0, 80.0, 0.05, 0.05),
    "well (depths 3 and 2.5 kT)": (60.0, -50.0, 0.05, 0.05),
    "well, unequal lengths": (70.0, -40.0, 0.05, 0.03),
    "slope against the drift": (-40.0, -15.0, 0.04, 0.05),
}

if __name__ == "__main__":
    set_num_threads(12)
    per_chunk = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    res = {}
    for name, (cL, cR, a, b) in CASES.items():
        pR, pL, mR, mL, vR, vL = local_exit(cL, cR, a, b)
        row = dict(exact=dict(pR=pR, mR=mR, mL=mL, vR=vR, vL=vL))
        for dt in (4e-8, 1e-8):
            t0 = time.time()
            s = summarize(brute(cL, cR, a, b, dt, per_chunk, 120, 1000), per_chunk)
            s["seconds"] = round(time.time() - t0, 1)
            row["dt=%g" % dt] = s
        res[name] = row
        e = row["exact"]
        print(name, "cL, cR, a, b =", cL, cR, a, b)
        print("   exact      pR %.6f  mR %.6e  mL %.6e  vR %.6e  vL %.6e" % (e["pR"], e["mR"], e["mL"], e["vR"], e["vL"]))
        for dt in (4e-8, 1e-8):
            s = row["dt=%g" % dt]
            print("   dt %-7g pR %.6f  mR %.6e  mL %.6e  vR %.6e  vL %.6e   ratios to exact: mR %.4f mL %.4f vR %.4f vL %.4f; "
                  "(pR - exact)/se %.2f; se(mR)/mR %.4f; %s s" % (dt, s["pR"], s["mR"], s["mL"], s["vR"], s["vL"], s["mR"] / e["mR"],
                  s["mL"] / e["mL"], s["vR"] / e["vR"], s["vL"] / e["vL"], (s["pR"] - e["pR"]) / s["se"]["pR"],
                  s["se"]["mR"] / s["mR"], s["seconds"]), flush=True)
    json.dump(res, open("test_local.json", "w"), indent=1)
