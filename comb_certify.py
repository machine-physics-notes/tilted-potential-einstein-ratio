"""Certify with dmu.py the lowest violating member of the comb family for each number of wells m.
Needs the search logs comb_m*.json written by comb.py (not included in the public folder); without them it stops.
The parameters are rounded to 6 decimals and the potential is rebuilt in exact rational arithmetic on the half period
[0, 1/2] (plateau centred at x = 0) and mirrored, so the certified potential is exactly mirror-symmetric."""
import json
import os
import sys
from fractions import Fraction as Fr

sys.path.insert(0, "../017_diffusion_vs_mobility")
from dmu import solve, mirror, show

MS = [6, 10, 15, 20, 30, 45, 60, 90, 130, 200, 400, 800]


def half_nodes(p, m, H):
    b, r, r1, r2, a1, a2, wrel, drel = [Fr("%.6f" % v) for v in p]
    r1, r2 = min(r1, r2), max(r1, r2)
    a1, a2 = min(a1, a2), max(a1, a2)
    H = Fr("%.6f" % H)
    Lp = 1 - b - 2 * r
    pitch = Lp / m
    w = wrel * pitch / 2
    d = drel * H
    out = []
    for k in range(m):
        c = Fr(2 * k + 1, 2) * pitch - Lp / 2
        if c < 0:
            continue
        if c == 0:
            out += [(c, H - d), (w, H)]
            continue
        if not out:
            out.append((Fr(0), H))
        if c - w > out[-1][0]:
            out.append((c - w, H))
        out += [(c, H - d), (c + w, H)]
    if Lp / 2 > out[-1][0]:
        out.append((Lp / 2, H))
    out += [(Lp / 2 + (1 - r2) * r, a2 * H), (Lp / 2 + (1 - r1) * r, a1 * H), (Lp / 2 + r, Fr(0)), (Fr(1, 2), Fr(0))]
    assert all(x1 > x0 for (x0, _), (x1, _) in zip(out, out[1:])) and Lp / 2 + r == Fr(1, 2) - b / 2
    return [("%d/%d" % (x.numerator, x.denominator), "%d/%d" % (v.numerator, v.denominator)) for x, v in out], float(H), float(d)


if __name__ == "__main__":
    if not any(os.path.exists("comb_m%d.json" % m) for m in MS):
        sys.exit("No search logs comb_m*.json here (comb.py writes them). Nothing done; comb_certify.json is left as it is. "
                 "To recompute the stored members run comb_check.py.")
    res = []
    for m in MS:
        f = "comb_m%d.json" % m
        if not os.path.exists(f):
            continue
        viol = [e for e in json.load(open(f)) if e["R"] < 1]
        if not viol:
            print("m %3d  no violation in this log" % m)
            continue
        e = min(viol, key=lambda e: e["H"])
        half, H, d = half_nodes(e["p"], e["m"], e["H"])
        F = "%.4f" % e["F"]
        r = solve(mirror(half), F)
        ok = bool(r["R"] < 1)
        print("m %3d  height %.3f kT  F %s  wells %.2f kT deep  R = %s  certified below 1: %s  v = %s  (search value %.8f)"
              % (m, H, F, d, show(r["R"], 10), ok, r["v"].mid().str(5, radius=False), e["R"]), flush=True)
        res.append(dict(m=m, H=H, F=F, p=["%.6f" % v for v in e["p"]], R=show(r["R"], 12), below_one=ok, half=half))
    json.dump(res, open("comb_certify.json", "w"), indent=1)
