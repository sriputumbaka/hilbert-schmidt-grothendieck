"""profile_k.py -- Phi(k) = max over Alice angles a of sum_y sqrt((|z_y|^2 + k Re z_y^2)/2), z_y = sum_x M_xy e^{i a_x}.
sup_k Phi(k) = sup ||sum M u v^T||_F over planar vectors (Bob eliminated, W = diag(c,s), k = c^2 - s^2). Floating point, multistart."""
import sys, json, numpy as np
from scipy.optimize import minimize
M = np.array(json.loads(sys.argv[1]), float); R = int(sys.argv[2]); rng = np.random.default_rng(1)
def G(a, k):
    z = M.T @ np.exp(1j * a); return np.sqrt(np.maximum((abs(z)**2 + k * (z**2).real) / 2, 0)).sum()
KS = [float(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else [0, .2, .4, .6, .8, .9, .95, .99, .999, 1]
for k in KS:
    best = (0, None)
    for _ in range(R):
        r = minimize(lambda a: -G(a, k), rng.uniform(0, 2*np.pi, M.shape[0]), method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-13, maxiter=20000))
        if -r.fun > best[0]: best = (-r.fun, r.x)
    print(f"k={k:<8} Phi={best[0]:.12f} slope={(abs(M.T@np.ones(M.shape[0])).sum()*0+0) if k==1 else 0:.0f}  a(deg)={np.round(np.degrees((best[1]-best[1][0])%(2*np.pi)),2)} a0={np.degrees(best[1][0])%360:.2f}", flush=True)
