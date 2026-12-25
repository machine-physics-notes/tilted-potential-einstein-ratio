"""Force window with R < 1 for each certified comb member (double precision scan around the certified force)."""
import json
from fractions import Fraction as Fr
import numpy as np
from comb import R_nu, GX, GW

for e in json.load(open("comb_certify.json")):
    h = [(float(Fr(x)), float(Fr(v))) for x, v in e["half"]]
    full = h + [(1 - x, v) for x, v in reversed(h[:-1])]
    x = np.array([p[0] for p in full]); V = np.array([p[1] for p in full])
    F0 = float(e["F"])
    Fs = F0 * np.exp(np.linspace(-0.25, 0.25, 4001))
    R = np.array([R_nu(x, V, f, GX, GW)[0] for f in Fs])
    below = Fs[R < 1]
    wide = np.array([R_nu(x, V, f, GX, GW)[0] for f in np.exp(np.linspace(np.log(0.05), np.log(20 * F0), 3000))])
    lo, hi = below.min(), below.max()
    contiguous = bool(np.all(np.diff(np.where(R < 1)[0]) == 1))
    print("m %3d  R < 1 for F from %.4f to %.4f  (width %.2f percent of the centre; one interval: %s; R at the certified force %.8f; smallest R on a wide scan %.6f)"
          % (e["m"], lo, hi, 100 * (hi - lo) / (0.5 * (hi + lo)), contiguous, R_nu(x, V, F0, GX, GW)[0], wide.min()), flush=True)
