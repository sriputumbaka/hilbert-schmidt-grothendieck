"""models.py -- rigorous upper bounds for the 'model constants' rho of a tight face (NOTES section 11).
Model inequality for pinned variables z in R^d (z_x = +-sqrt(u_x)), budget form R(z) = sum gamma_x z_x^2 and type-II columns m_y:
     sum_y sqrt( (m_y . z^2)^2 + sigma (m_y . z)^2 )  <=  R(z) + sigma * rho/2      for all z and all sigma >= 0.
One column with intercept a >= |P| (P = m.z^2, Q = m.z):  sqrt(P^2 + sigma Q^2) <= a + sigma b for all sigma >= 0
     iff  Q^2 <= 2 b (a + sqrt(a^2 - P^2)).                                    (square and take the discriminant)
 single(gamma, m): rho <= sup_z Q^2 / (R + sqrt((R-P)(R+P)))   -- needs gamma_x >= |m_x|.
 pair(gamma, m, (i,j)): a second column e_j - e_i gets the intercept k (z_i^2 + z_j^2), k in [1,3], for which its b is at most 1/(2k)
     (proof: a^2 - P^2 >= 4 k^2 z_i^2 z_j^2, so a + sqrt(..) >= k (|z_i|+|z_j|)^2 >= k (z_j - z_i)^2), or its exact value when computable;
     the other column gets the intercept R - k (z_i^2 + z_j^2), which must be >= |P| on the box (checked).
Everything is homogeneous of degree 0, so z ranges over the boundary of the cube [-1,1]^d, one coordinate fixed to +1 (z -> -z symmetry).
prove(kind, gamma, m, pair, target) returns the number of boxes if  rho <= target  is PROVED, else raises."""
import itertools, numpy as np
from ivnp import I, DN, UP, linlo
KGRID = [1 + i / 8 for i in range(17)]
def _ub(kind, gamma, m, pair, lo, hi):
    d = len(gamma); Z = [I(lo[:, i], hi[:, i]) for i in range(d)]; T = [z.sqr() for z in Z]
    Q = I(np.zeros(len(lo)))
    for i in range(d):
        if m[i] != 0: Q = Q + Z[i] * float(m[i])
    Q2 = Q.sqr()
    def one(g):     # upper bound of Q^2/(a + sqrt((a-P)(a+P))) with a = g.t ; inf where the intercept condition is not verified
        lm = linlo([g[i] - m[i] for i in range(d)], T); lp = linlo([g[i] + m[i] for i in range(d)], T); al = linlo(list(g), T)
        ok = (lm >= 0) & (lp >= 0) & (al > 0)
        den = DN(al + DN(np.sqrt(np.maximum(DN(lm * lp), 0.0))))
        return np.where(ok, UP(Q2.hi / np.where(ok, den, 1.0)), np.inf)
    if kind == "single": return one(list(gamma))
    i, j = pair; best = np.full(len(lo), np.inf); D2 = (Z[j] - Z[i]).sqr()
    for k in KGRID:
        g = list(gamma); g[i] -= k; g[j] -= k; r1 = one(g)
        a4 = linlo([k if x in (i, j) else 0.0 for x in range(d)], T)
        l1 = linlo([(k + 1 if x == i else k - 1 if x == j else 0.0) for x in range(d)], T); l2 = linlo([(k - 1 if x == i else k + 1 if x == j else 0.0) for x in range(d)], T)
        den = DN(a4 + DN(np.sqrt(np.maximum(DN(l1 * l2), 0.0)))); pos = den > 0
        rp = np.minimum(UP(1.0 / k), np.where(pos, UP(D2.hi / np.where(pos, den, 1.0)), np.inf))
        best = np.minimum(best, UP(r1 + rp))
    return best
def prove(kind, gamma, m, pair, target, maxboxes=5e7):
    gamma = [float(g) for g in gamma]; m = [float(v) for v in m]; d = len(gamma)
    if kind == "pair": assert all(gamma[x] >= 0 for x in range(d))
    boxes = []
    for f in range(d):
        lo = -np.ones(d); hi = np.ones(d); lo[f] = hi[f] = 1.0; boxes.append(np.r_[lo, hi])
    cur = np.array(boxes); n = 0
    while len(cur):
        n += len(cur); assert n < maxboxes, "model: too many boxes (not proved)"
        ub = _ub(kind, gamma, m, pair, cur[:, :d], cur[:, d:]); B = cur[ub > target]
        if len(B) == 0: break
        w = B[:, d:] - B[:, :d]; j = w.argmax(1); r = np.arange(len(B)); assert w[r, j].min() > 1e-9, "model: STUCK (not proved)"
        mid = 0.5 * (B[r, j] + B[r, d + j]); B1, B2 = B.copy(), B.copy(); B1[r, d + j] = mid; B2[r, j] = mid; cur = np.concatenate([B1, B2])
    return n
def estimate(kind, gamma, m, pair, samples=200000, seed=0):
    """floating-point estimate of the same quantity (used only to pick a target)."""
    rng = np.random.default_rng(seed); d = len(gamma); best = 0
    for sc in (1.0, 1e-1, 1e-2, 1e-3):
        Z = rng.uniform(-1, 1, (samples, d)) * np.where(rng.random((samples, d)) < 0.5, 1.0, sc); Z[np.arange(samples), rng.integers(0, d, samples)] = 1.0
        best = max(best, np.nanmax(np.where(np.isfinite(_ub(kind, list(map(float, gamma)), list(map(float, m)), pair, Z, Z)), _ub(kind, list(map(float, gamma)), list(map(float, m)), pair, Z, Z), np.nan)))
    return best
if __name__ == "__main__":
    for name, args in (("a  face (0,1,1,0): gamma (3,3), column (-1,1)", ("single", [3, 3], [-1, 1], None)),
                       ("f  vertex (1,-1,1,-1): gamma (3,1,1,1), column (1,1,-1,-1)", ("single", [3, 1, 1, 1], [1, 1, -1, -1], None)),
                       ("b  edge (1,-1,-1,0): gamma (2,2,2), columns (2,-1,-1) and e3-e2", ("pair", [2, 2, 2], [2, -1, -1], (1, 2))),
                       ("e  vertex (1,1,1,1): gamma (1,2,2,1), columns (1,-1,-1,1) and e3-e2", ("pair", [1, 2, 2, 1], [1, -1, -1, 1], (1, 2)))):
        est = estimate(*args); tgt = np.ceil((est + 0.04) * 100) / 100
        print(f"model {name}: estimate {est:.5f}; PROVED rho <= {tgt} with {prove(*args, tgt)} boxes", flush=True)
