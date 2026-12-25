"""Every number quoted in the note, with guaranteed error bounds. Run: python examples.py"""
import time
from dmu import solve, mirror, show
t0 = time.time()
def line(name, nodes, F, prec=600, want=None):
    r = solve(nodes, F, prec)
    R = r["R"]
    ok = "" if want is None else ("  below 1: %s" % (R < 1)) if want == "<1" else ("  above 1: %s" % (R > 1))
    print("%-34s F = %-7s R = %s%s   v = %s" % (name, F, show(R, 16), ok, r["v"].mid().str(6, radius=False)), flush=True)
    return r
print("Conjecture (i): symmetric potentials")
two_a = [(0, 0), ("0.45", 30), ("0.5", 6), ("0.55", 30), (1, 0)]
two_b = [(0, 0), ("0.45", 86), ("0.5", 30), ("0.55", 86), (1, 0)]
line("two wells, barrier 30", two_a, 20, want="<1")
line("two wells, barrier 86", two_b, 80, want="<1")
for F in (10, 15, 25, 30, 60):
    line("  same potential (30), other force", two_a, F, want=">1")
for F, w in (("17.65", ">1"), ("17.66", "<1"), ("21.00", "<1"), ("21.01", ">1")):
    line("  window edge", two_a, F, want=w)
def grid(vals):
    K = len(vals) - 1
    return mirror([(str(i) + "/" + str(2 * K), v) for i, v in enumerate(vals)])
m12 = grid([0, "3.4", "5.5", "6.4", "7.8", 12, 2, "12.01", 2, 12, "1.9"])
m16 = grid([0, "4.6", "6.8", "7.8", "9.2", "10.3", 16, 4, "15.9", "4.1", 16])
m30 = grid([0, "7.3", "9.9", "10.7", "11.6", "12.6", "13.4", "14.1", 15, "15.8", "16.6", "17.2", "18.3", 19, "20.6", "18.7", 30, "22.3", "11.3", "12.1", "29.8"])
line("moderate barrier 12.01", m12, "13.1", want="<1")
line("moderate barrier 16", m16, "17.9", want="<1")
line("moderate barrier 30", m30, "27.4", want="<1")
print("One well per period (V rises strictly on the half period)")
sa = mirror([(0, 0), ("0.445", 475), ("0.495", "475.01"), ("0.5", "515.91")])
sb = mirror([(0, 0), ("0.478", 1962), ("0.498", "1962.01"), ("0.5", "2027.71")])
sc = mirror([(0, 0), ("0.4547", "364.3"), ("0.4998", "364.31"), ("0.5", 400)])
line("staircase A, height 515.91", sa, 1000, want="<1")
line("staircase B, height 2027.71", sb, 4000, want="<1")
line("staircase C, height 400", sc, 743, want="<1")
sd = mirror([(0, 0), ("0.0067", "9.146"), ("0.0589", "23.236"), ("0.3731", "104.036"), ("0.4208", "117.276"), ("0.4209", "123.446"),
             ("0.4992", "123.447"), ("0.499201", "140.177"), ("0.5", "140.178")])
line("one well, height 140.178", sd, "251.9", want="<1")
line("  same, other force", sd, "251.5", want=">1")
line("  same, other force", sd, "252.3", want=">1")
for F in (900, 950, 1050, 1100):
    line("  staircase A, other force", sa, F, want=">1")
for F, w in (("999.17", ">1"), ("999.18", "<1"), ("1000.59", "<1"), ("1000.61", ">1")):
    line("  window edge", sa, F, want=w)
print("Conjecture (ii): one minimum, one maximum at a = 0.6")
flat = [(0, 0), ("0.3", 4), ("0.6", "4.004"), (1, 0)]
for F in ("-0.53", "-0.52", "-0.5", "-0.1", "-0.01", "-0.001", "0.001", "0.01", "0.1"):
    r = solve(flat, F)
    print("  F = %-6s R - 1 = %s" % (F, show(r["R"] - 1, 12)))
print("precision check: staircase B at 600, 2000 and 8000 bits")
for p in (600, 2000, 8000):
    print("  ", p, show(solve(sb, 4000, p)["R"], 25))
print("%.1f s" % (time.time() - t0))
