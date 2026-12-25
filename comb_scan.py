"""Run comb.py for a list of well counts, each started from the lowest violating member found for 90 wells.
Usage: comb_scan.py H_start m1 m2 ..."""
import json
import subprocess
import sys

e = min((x for x in json.load(open("comb_m90.json")) if x["R"] < 1), key=lambda x: x["H"])
q = json.dumps(e["p"] + [e["F"]])
H = sys.argv[1]
for m in sys.argv[2:]:
    out = subprocess.run([sys.executable, "comb.py", m, H, q], capture_output=True, text=True).stdout
    open("comb_m%s.out.txt" % m, "w").write(out)
    lines = [l for l in out.splitlines() if "min R 0." in l]
    print(lines[-1][:75] if lines else "m %s: no violation found from H = %s down" % (m, H), flush=True)
