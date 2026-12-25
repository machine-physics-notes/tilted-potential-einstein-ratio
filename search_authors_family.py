"""Replays the random search of Sasaki and Amari, sec. 5.4 (cosine series N = 3 and 5, c_n uniform in (-1,1),
W uniform in (0, 20), F uniform in (0, 2 max V')), with a larger sample, and reports the smallest R found."""
import numpy as np, sys, time, json
from fastR import R_batch, cos_series
t0 = time.time()
rng = np.random.default_rng(20261225)
M = 256
out = {}
for N, nsets, nwf in ((3, 4000, 300), (5, 8000, 100)):
    worst = []; nbelow = 0; total = 0
    for start in range(0, nsets, 200):
        c = rng.uniform(-1, 1, size=(200, N))
        cc = np.repeat(c, nwf, axis=0)
        W = rng.uniform(0, 20, size=cc.shape[0])
        V, amp, smax = cos_series(cc, W, M)
        F = rng.uniform(0, 1, size=cc.shape[0]) * 2 * smax
        F = np.maximum(F, 1e-3)
        R, v = R_batch(V, F)
        ok = np.isfinite(R)
        total += int(ok.sum()); below = ok & (R < 1 - 1e-7); nbelow += int(below.sum())
        for i in np.argsort(np.where(ok, R, 9))[:3]:
            worst.append((float(R[i]), [float(z) for z in cc[i]], float(W[i]), float(F[i]), float(v[i])))
    worst.sort()
    out[N] = dict(samples=total, below=nbelow, worst=worst[:10])
    print("N", N, "samples", total, "with R < 1 - 1e-7:", nbelow, "%.0f s" % (time.time() - t0), flush=True)
    for w in worst[:5]: print("   R %.8f c %s W %.3f F %.3f v %.3g" % (w[0], np.round(w[1], 4).tolist(), w[2], w[3], w[4]))
json.dump(out, open("search_authors_family.json", "w"), indent=1)
