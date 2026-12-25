"""Path simulation of the 16 kT example of this note against the certified values. Run: python run_all.py [per_chunk nchunk]

Fixed before the first full run: example m16, forces 16.9, 17.4, 17.9, 18.4, 18.9, seeds 1000 * (index + 1), mobility from the
difference quotients with d = 0.5 and d = 1, compared with the SAME difference quotients of the certified velocities
(so the curvature of v(F) does not enter the test) and with the certified derivative.
"""
import json
import sys
import time

import numpy as np
from numba import set_num_threads

sys.path.insert(0, "../017_diffusion_vs_mobility")
from dmu import solve, mirror          # certified values (ball arithmetic)
from hop import EXAMPLES, tables, simulate, estimate

name = "m16"
FORCES = ["16.9", "17.4", "17.9", "18.4", "18.9"]
per_chunk = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
nchunk = int(sys.argv[2]) if len(sys.argv) > 2 else 240
set_num_threads(12)

vals = EXAMPLES[name]
K = len(vals) - 1
nodes = mirror([(str(i) + "/" + str(2 * K), v) for i, v in enumerate(vals)])
exact = {}
for F in FORCES:
    r = solve(nodes, F)
    exact[F] = {k: float(r[k].mid()) for k in ("v", "mu", "D", "R")}

sim = {}
for i, F in enumerate(FORCES):
    t0 = time.time()
    T, M = tables(vals, F)
    out = simulate(T[0], T[2], T[3], T[4], T[5], M, per_chunk, nchunk, 1000 * (i + 1))
    s = estimate(out, per_chunk)
    s["seconds"] = round(time.time() - t0, 1)
    sim[F] = s
    e = exact[F]
    print("F = %-5s crossings %.2e  jumps/crossing %.0f  %5.1f s" % (F, s["crossings"], s["jumps_per_crossing"], s["seconds"]))
    print("   v  simulated %.8f +- %.8f   certified %.8f   difference %+.2f standard errors" % (s["v"], s["se_v"], e["v"], (s["v"] - e["v"]) / s["se_v"]))
    print("   D  simulated %.8f +- %.8f   certified %.8f   difference %+.2f standard errors" % (s["D"], s["se_D"], e["D"], (s["D"] - e["D"]) / s["se_D"]), flush=True)

res = dict(example=name, per_chunk=per_chunk, nchunk=nchunk, exact=exact, sim=sim, tests={})
c = "17.9"
print()
for d, lo, hi in ((0.5, "17.4", "18.4"), (1.0, "16.9", "18.9")):
    q = (sim[hi]["v"] - sim[lo]["v"]) / (2 * d)
    se_q = np.hypot(sim[hi]["se_v"], sim[lo]["se_v"]) / (2 * d)
    q_exact = (exact[hi]["v"] - exact[lo]["v"]) / (2 * d)
    R = sim[c]["D"] / q
    se_R = R * np.hypot(sim[c]["se_D"] / sim[c]["D"], se_q / q)
    R_same = exact[c]["D"] / q_exact                       # certified D over the certified difference quotient
    t = dict(d=d, quotient=q, se_quotient=se_q, quotient_certified=q_exact, mu_certified=exact[c]["mu"],
             z_quotient=(q - q_exact) / se_q, R_sim=R, se_R=se_R, R_certified_same_quotient=R_same,
             R_certified=exact[c]["R"], z_R_vs_same_quotient=(R - R_same) / se_R, sigmas_below_one=(1 - R) / se_R)
    res["tests"]["d=%g" % d] = t
    print("difference quotient with d = %g: simulated %.8f +- %.8f; certified quotient %.8f (certified derivative %.8f); "
          "difference %+.2f standard errors" % (d, q, se_q, q_exact, exact[c]["mu"], t["z_quotient"]))
    print("   R = D/quotient at F = 17.9: simulated %.5f +- %.5f; certified with the same quotient %.5f (with the derivative %.5f); "
          "difference %+.2f standard errors; below 1 by %.1f standard errors" % (R, se_R, R_same, exact[c]["R"], t["z_R_vs_same_quotient"], t["sigmas_below_one"]))
json.dump(res, open("run_all.json", "w"), indent=1)
