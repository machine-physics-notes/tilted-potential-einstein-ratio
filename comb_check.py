"""Recompute, with guaranteed error bounds, the comb potentials stored in comb_certify.json. Run: python comb_check.py
Each entry holds the exact rational nodes of the half period [0, 1/2] (mirrored about 1/2), the force F, and the
number m of narrow wells per period."""
import json
import sys

sys.path.insert(0, "../017_diffusion_vs_mobility")
from dmu import solve, mirror, show
from fractions import Fraction as Fr

for e in json.load(open("comb_certify.json")):
    nodes = mirror(e["half"])
    V = [Fr(v) for _, v in e["half"]]
    xs = [Fr(x) for x, _ in e["half"]]
    wells = sum(1 for i in range(1, len(V) - 1) if V[i] < V[i - 1] and V[i] < V[i + 1])
    wells = 2 * wells + (1 if V[0] < V[1] else 0)                 # interior notches of both halves, plus one at x = 0
    r = solve(nodes, e["F"])
    print("wells cut into the plateau %3d   height %.3f kT   F %-8s  R = %s   below 1: %s   v = %s"
          % (wells, float(max(V) - min(V)), e["F"], show(r["R"], 10), bool(r["R"] < 1), r["v"].mid().str(5, radius=False)), flush=True)
