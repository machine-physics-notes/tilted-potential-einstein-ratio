"""Added after the checker's remark that test_local.py only covers drifts up to 80 while the 16 kT example has drifts up to 258.
Same time-stepped test of local_exit for steep kinks (the deep wells of the example themselves cannot be time-stepped:
their exit takes about 2 time units). 120,000 walks per row; standard errors printed for every quantity."""
import json
import numpy as np
from numba import set_num_threads
from hop import local_exit
from test_local import brute

set_num_threads(10)
CASES = {
    "steep maximum": (-250.0, 220.0, 0.05, 0.05),
    "steep slope": (240.0, 90.0, 0.05, 0.05),
    "steep slope against the drift": (-230.0, -60.0, 0.05, 0.05),
    "steep narrow well (depths 3 and 2.6 kT)": (250.0, -220.0, 0.012, 0.012),
    # "steep well, one side shallow": (258.0, -74.0, 0.014, 0.05),   not run: about 2e6 steps per walk at dt = 1e-9
}
per_chunk, nchunk = 1000, 120
res = {}
for name, (cL, cR, a, b) in CASES.items():
    pR, pL, mR, mL, vR, vL = local_exit(cL, cR, a, b)
    print(name, "cL, cR, a, b =", cL, cR, a, b)
    print("   exact     pR %.6f  mR %.6e  mL %.6e  vR %.6e  vL %.6e" % (pR, mR, mL, vR, vL))
    for dt in (4e-9, 1e-9):
        o = brute(cL, cR, a, b, dt, per_chunk, nchunk, 5000)
        N = per_chunk * nchunk
        nr = o[:, 0].sum(); nl = N - nr
        p = nr / N
        row = dict(pR=p, se_pR=np.sqrt(p * (1 - p) / N))
        line = "   dt %-6g pR %.6f (%+.2f se)" % (dt, p, (p - pR) / row["se_pR"])
        for side, n, s1, s2, m_ex, v_ex in (("R", nr, o[:, 1].sum(), o[:, 2].sum(), mR, vR), ("L", nl, o[:, 3].sum(), o[:, 4].sum(), mL, vL)):
            if n < 50:
                line += "  %s: only %d exits" % (side, n); continue
            m = s1 / n; v = s2 / n - m * m
            se_m = np.sqrt(v / n)
            row["m" + side] = m; row["se_m" + side] = se_m; row["v" + side] = v; row["n" + side] = int(n)
            line += "  m%s %.5e = exact x %.4f (%+.2f se)  v%s = exact x %.3f (n %d)" % (side, m, m / m_ex, (m - m_ex) / se_m, side, v / v_ex, n)
        print(line, flush=True)
        res.setdefault(name, {})["dt=%g" % dt] = row
    res[name]["exact"] = dict(pR=pR, mR=mR, mL=mL, vR=vR, vL=vL)
json.dump(res, open("test_local_steep.json", "w"), indent=1)
