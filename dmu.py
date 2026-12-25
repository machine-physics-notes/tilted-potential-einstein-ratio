"""Velocity, differential mobility and diffusion coefficient of an overdamped Brownian particle in a tilted
periodic potential that is continuous and piecewise linear, with rigorous error bounds (ball arithmetic).

    dx = (F - V'(x)) dt + sqrt(2) dW,     kT = 1, bare diffusion constant 1, V(x+1) = V(x).

Method (no first-passage formulas are typed in; everything follows from two first-order equations).
With U = V - F x and s = U' (constant on each segment) let A and B be the periodic solutions of
        A' = s A + 1,          B' = -s B - 1.
Then B / int(B) is the stationary density, and with I = int_0^1 A = int_0^1 B, J = int_0^1 A B, K = int_0^1 A^2 B:
        v = 1/I,      mu = dv/dF = J / I^2,      D = K / I^3,      R = D/(mu kT) = K / (I J).
(B/I is the stationary density with current 1/I; x + chi(x) with 1 + chi' = A/I is a martingale plus v t, which gives D;
differentiating A' = s A + 1 in F and pairing with B gives dI/dF = -J.)

Numerics: A is propagated forward and B backward, the directions in which no information is lost, so the working
precision does not have to grow with the size of the exponents. Every number is a ball (midpoint, radius) of
python-flint (Arb); the printed digits are guaranteed if the radius printed beside them is small.

Input: nodes as a list of (x, V) with x rising from 0 to 1 and V(1) = V(0); numbers as strings or integers (read as
exact rationals). F > 0 or F < 0 (a negative force is handled by mirroring the potential).
"""
from fractions import Fraction
from flint import arb, fmpq, ctx


def _q(x):
    f = Fraction(str(x))
    return fmpq(f.numerator, f.denominator)


def solve(nodes, F, prec=600):
    """Returns dict of balls: v, mu, D, R. nodes: [(x0=0, V0), ..., (1, V0)]."""
    ctx.prec = prec
    X = [_q(a) for a, _ in nodes]
    V = [_q(b) for _, b in nodes]
    Fq = _q(F)
    assert X[0] == 0 and X[-1] == 1 and V[0] == V[-1], "nodes must run from x = 0 to x = 1 with equal V"
    assert all(X[i + 1] > X[i] for i in range(len(X) - 1)), "x must increase"
    assert Fq != 0, "F = 0 is the equilibrium case (R = 1); not handled"
    if Fq < 0:  # mirror: x -> 1 - x, F -> -F leaves v (in magnitude), mu and D unchanged
        X, V = [1 - x for x in reversed(X)], list(reversed(V))
        Fq = -Fq
    n = len(X) - 1
    hq = [X[i + 1] - X[i] for i in range(n)]
    sq = [(V[i + 1] - V[i]) / hq[i] - Fq for i in range(n)]
    assert all(s != 0 for s in sq), "a segment of the tilted potential is exactly flat; shift F slightly"
    h = [arb(x) for x in hq]
    s = [arb(x) for x in sq]
    c = [1 / x for x in s]                       # 1/s
    sh = [s[i] * h[i] for i in range(n)]
    e = [x.exp() for x in sh]                    # e^{s h}
    E1 = [sh[i].expm1() / s[i] for i in range(n)]            # int_0^h e^{s t} dt
    E2 = [(2 * sh[i]).expm1() / (2 * s[i]) for i in range(n)]  # int_0^h e^{2 s t} dt
    contraction = (-arb(Fq)).exp()               # e^{-F} = product of all e^{s h}
    # A forward: a -> (a + c) e - c on each segment. Periodic start value from the affine map a -> alpha a + beta.
    beta = arb(0)
    for i in range(n):
        beta = (beta + c[i]) * e[i] - c[i]
    a0 = beta / (1 - contraction)
    a = [a0]
    for i in range(n):
        a.append((a[-1] + c[i]) * e[i] - c[i])
    # B backward: B(left) = (B(right) + c) e - c on each segment.
    beta = arb(0)
    for i in reversed(range(n)):
        beta = (beta + c[i]) * e[i] - c[i]
    bN = beta / (1 - contraction)
    b = [None] * (n + 1)
    b[n] = bN
    for i in reversed(range(n)):
        b[i] = (b[i + 1] + c[i]) * e[i] - c[i]
    # On segment i: A = u e^{s t} - c, B = w e^{s (h - t)} - c, u = a_i + c, w = b_{i+1} + c.
    I = J = K = arb(0)
    for i in range(n):
        u, w, ci, hi, ei = a[i] + c[i], b[i + 1] + c[i], c[i], h[i], e[i]
        I += u * E1[i] - ci * hi
        J += u * w * ei * hi - ci * u * E1[i] - ci * w * E1[i] + ci * ci * hi
        K += (u * u * w * ei * E1[i] - ci * u * u * E2[i] - 2 * u * ci * w * ei * hi
              + 2 * u * ci * ci * E1[i] + ci * ci * w * E1[i] - ci ** 3 * hi)
    return dict(v=1 / I, mu=J / (I * I), D=K / I ** 3, R=K / (I * J),
                closure=(a[n] - a[0], b[0] - b[n]))


def mirror(half):
    """Half-period nodes [(0, V0), ..., (1/2, Vtop)] -> full symmetric period."""
    half = [(Fraction(str(a)), Fraction(str(b))) for a, b in half]
    assert half[0][0] == 0 and half[-1][0] == Fraction(1, 2)
    return half + [(1 - a, b) for a, b in reversed(half[:-1])]


def show(x, digits=15):
    """midpoint and radius of a ball as text"""
    return "%s  (radius %s)" % (x.mid().str(digits, radius=False), x.rad().str(3, radius=False))


if __name__ == "__main__":
    two = [(0, 0), ("0.45", 30), ("0.5", 6), ("0.55", 30), (1, 0)]
    r = solve(two, 20)
    for k in ("v", "mu", "D", "R"):
        print(k, show(r[k], 22))
