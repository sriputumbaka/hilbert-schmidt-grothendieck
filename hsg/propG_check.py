"""propG_check.py -- numerical sanity check of Proposition G (NOTES section 10):
for unit vectors in R^r,  G_A <= k_r * E[s s^T]  in the PSD order, where s_x = sign<u_x, gamma>, gamma uniform on the sphere,
E[s s^T] = (2/pi) arcsin(G_A) entrywise, k_r = pi/r * (Gamma((r+1)/2)/Gamma(r/2))^2  (k_2 = pi^2/8, k_3 = 4/3, k_r -> pi/2).
Hence ||sum M u v^T||_F <= sqrt(k_r) * beta when one party's vectors lie in R^r."""
import numpy as np
from math import gamma, pi, sqrt
rng = np.random.default_rng(0)
for r in (2, 3, 4, 5):
    k = pi / r * (gamma((r + 1) / 2) / gamma(r / 2))**2; worst = np.inf; tightest = np.inf
    for _ in range(2000):
        n = rng.integers(3, 30); U = rng.standard_normal((n, r)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        G = np.clip(U @ U.T, -1, 1); ev = np.linalg.eigvalsh(k * (2 / pi) * np.arcsin(G) - G); worst = min(worst, ev.min())
        ev2 = np.linalg.eigvalsh(0.98 * k * (2 / pi) * np.arcsin(G) - G); tightest = min(tightest, ev2.min())
    print(f"r={r}: k_r={k:.6f} sqrt(k_r)={sqrt(k):.6f}; min eigenvalue of k_r*(2/pi)arcsin(G)-G over 2000 random sets: {worst:.2e}; with 0.98*k_r: {tightest:.2e}")
