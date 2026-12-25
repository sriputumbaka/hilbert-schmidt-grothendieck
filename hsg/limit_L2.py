"""limit_L2.py -- thin-ellipse limit along a tight EDGE of the cube.
Tight sign vector eps with one coordinate x0 free (a_x0 = phi arbitrary), the others a_x = (0|pi) + s*alpha_x:
  beta - G = s^2 L(alpha, phi) + higher order,
  L = 1/2 sum_{y notin Z} [ p_y + sig_y sum_{x!=x0} M_xy eps_x alpha_x^2 - (M_x0y sin phi)^2 / p_y ]
      - 1/2 sum_{y in Z} | sum_{x!=x0} M_xy eps_x (1+i alpha_x)^2 |,
  p_y(phi) = | base_y + M_x0y cos phi |, base_y = sum_{x!=x0} M_xy eps_x, Z = {y: base_y = 0 and M_x0y = 0}.
Minimises L (floating point) and checks the prediction against G itself at small s."""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
M = np.array(json.loads(sys.argv[1]), float); n = M.shape[0]; rng = np.random.default_rng(0)
S = [np.array(s) for s in itertools.product((1, -1), repeat=n)]
beta = max(abs(M.T @ s).sum() for s in S); tight = {tuple(int(v) for v in s) for s in S if abs(M.T @ s).sum() == beta}
def G(a, s):
    c = np.sqrt(1 - s * s); return np.hypot(c * (M.T @ np.cos(a)), s * (M.T @ np.sin(a))).sum()
out = []
for e in sorted(tight):
    if e[0] != 1: continue
    for x0 in range(1, n):
        f = list(e); f[x0] = -f[x0]
        if e[x0] != 1 or tuple(f) not in tight: continue
        ee = np.array(e, float); rest = [x for x in range(n) if x != x0]
        base = M[rest].T @ ee[rest]; Z = (base == 0) & (M[x0] == 0); nz = ~Z
        if (abs(base) < abs(M[x0])).any(): continue   # a column changes sign inside: value drops below beta, not a tight edge
        sig = np.sign(base); Me = M[rest] * ee[rest][:, None]
        def L(v):
            al, phi = v[:-1], v[-1]; p = abs(base + M[x0] * np.cos(phi))
            if p[nz].min() < 1e-6: return 1e6
            return 0.5 * (p[nz] + sig[nz] * (Me[:, nz].T @ al**2) - (M[x0, nz] * np.sin(phi))**2 / p[nz]).sum() \
                   - 0.5 * abs(Me[:, Z].T @ (1 + 1j * al)**2).sum()
        best = None
        for _ in range(10):
            r = minimize(L, np.r_[rng.normal(0, 1, n - 1), rng.uniform(0.3, np.pi - 0.3)], method="Nelder-Mead",
                         options=dict(xatol=1e-9, fatol=1e-12, maxiter=4000))
            if best is None or r.fun < best.fun: best = r
        al, phi = best.x[:-1], best.x[-1]; chk = []
        for s in (1e-2, 1e-3):
            a = np.zeros(n); a[rest] = np.where(ee[rest] > 0, 0, np.pi) + s * al; a[x0] = phi
            chk.append((beta - G(a, s)) / s**2)
        print("edge eps", e, "free x", x0 + 1, f"min L = {best.fun:.8f} alpha = {np.round(al, 5)} phi = {np.degrees(phi) % 360:.3f} deg; "
              f"direct (beta-G)/s^2 at s=1e-2, 1e-3: {chk[0]:.6f}, {chk[1]:.6f}", flush=True)
        out.append(best.fun)
print(f"beta={beta:.0f}: tight edges (eps_1=+1) {len(out)}" + (f", min L over edges = {min(out):.8f}, predicted slope in (1-k) = {min(out)/2:.6f}" if out else ""))
