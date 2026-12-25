"""limit_L.py -- thin-ellipse limit.  For W = diag(c,s), s -> 0, a_x = (0 or pi) + s*alpha_x near a classical maximiser eps:
   beta - G = s^2 * L(alpha) + O(s^4),
   L = 1/2 [ sum_x gamma_x (1+alpha_x^2) - sum_{y in Z} | sum_x M_xy eps_x (1 + i alpha_x)^2 | ],
Z = columns with (M^T eps)_y = 0, gamma_x = eps_x sum_{y notin Z} sign((M^T eps)_y) M_xy.  Minimise L numerically (floating point)."""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
M = np.array(json.loads(sys.argv[1]), float); n = M.shape[0]; rng = np.random.default_rng(0)
S = [np.array(s) for s in itertools.product((1, -1), repeat=n) if s[0] == 1]
beta = max(abs(M.T @ s).sum() for s in S); res = []
for e in S:
    p = M.T @ e
    if abs(p).sum() < beta: continue
    Z = p == 0; gam = e * (M[:, ~Z] @ np.sign(p[~Z]))
    L = lambda al: 0.5 * (gam @ (1 + al**2) - abs((M[:, Z] * e[:, None]).T @ (1 + 1j * al)**2).sum())
    best = min((minimize(L, rng.normal(0, 2, n), method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-13, maxiter=40000)) for _ in range(40)), key=lambda r: r.fun)
    print("eps", e, "col sums", p, "gamma", gam, f"min L = {best.fun:.8f} at alpha =", np.round(best.x, 4)); res.append(best.fun)
print(f"beta={beta:.0f}: tight sign vectors {len(res)}, min over all of min L = {min(res):.8f}  (predicted slope of beta-Phi in (1-k): {min(res)/2:.6f})")
