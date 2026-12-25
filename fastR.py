"""Fast double-precision R = D/(mu kT) for many smooth symmetric potentials at once (search tool, not a proof).
V is sampled on M equal segments and treated as piecewise linear; A forward, B backward as in dmu.py; trapezoid sums."""
import numpy as np

def R_batch(V, F):
    """V: (P, M) samples at x = i/M (periodic); F: (P,). Returns R (P,), v (P,)."""
    P, M = V.shape
    h = 1.0 / M
    s = (np.roll(V, -1, axis=1) - V) / h - F[:, None]
    x = s * h
    e = np.exp(x)
    small = np.abs(x) < 1e-6
    xs = np.where(small, 1.0, x)
    E1 = h * np.where(small, 1 + x / 2, np.expm1(xs) / xs)
    beta = np.zeros(P)
    for i in range(M):
        beta = beta * e[:, i] + E1[:, i]
    den = -np.expm1(-F)
    A = np.empty((P, M)); a = beta / den
    for i in range(M):
        A[:, i] = a
        a = a * e[:, i] + E1[:, i]
    beta = np.zeros(P)
    for i in range(M - 1, -1, -1):
        beta = beta * e[:, i] + E1[:, i]
    B = np.empty((P, M)); b = beta / den
    for i in range(M - 1, -1, -1):
        b = b * e[:, i] + E1[:, i]
        B[:, i] = b
    I = A.mean(axis=1); J = (A * B).mean(axis=1); K = (A * A * B).mean(axis=1)
    return K / (I * J), 1 / I

def cos_series(c, W, M):
    """c: (P, N) coefficients, W: (P,) heights. V = A sum c_n cos(2 pi n x), scaled so that max - min = W (on a fine grid)."""
    P, N = c.shape
    xf = np.arange(4 * M) / (4 * M)
    n = np.arange(1, N + 1)
    basis_f = np.cos(2 * np.pi * np.outer(n, xf))            # (N, 4M)
    Vf = c @ basis_f
    amp = W / (Vf.max(axis=1) - Vf.min(axis=1))
    dV = -(c * (2 * np.pi * n)) @ np.sin(2 * np.pi * np.outer(n, xf))
    slope_max = amp * np.abs(dV).max(axis=1)                 # authors' F_max uses max V'
    return (Vf[:, ::4] * amp[:, None]), amp, slope_max
