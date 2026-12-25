"""models2.py -- general, recursive, rigorous upper bounds for model constants (NOTES sections 11.3 and 12.2).
Model(gamma, cols):  the least rho with
      sum_y sqrt( (m_y . t)^2 + sigma (m_y . z)^2 )  <=  gamma . t + sigma * rho / 2      for all z in R^d, sigma >= 0,   t = z^2 coordinatewise,
where gamma_x >= sum_y |m_xy| (this holds for every tight face; it is asserted).  Write P_y = m_y.t, Q_y = m_y.z, R = gamma.t, S = R - sum|P_y| >= 0.
Tangent-line fact (one column, intercept a >= |P|, slope b >= 0):  sqrt(P^2 + sigma Q^2) <= a + sigma b for all sigma >= 0  if  Q^2 <= 2 b (a + sqrt(a^2 - P^2)).
Certificates for a box of directions z (homogeneity: max|z_x| = 1, one coordinate fixed to +1):
 (i)  shares: a_y = |P_y| + theta_y S with constants theta_y >= 0, sum theta_y = 1 (any choice is valid; chosen per box among candidates):
          rho <= sum_y Q_y^2 / (a_y + sqrt(theta_y S (2|P_y| + theta_y S))).
 (ii) nesting: split the columns into OUTER (each with a definite sign s_y of P_y on the box) and NESTED (nonempty or empty).
          Outer columns take a_y = |P_y| exactly: slope Q_y^2/(2|P_y|).  The nested columns then face the model with budget
          gamma' = gamma - sum_outer s_y m_y   (gamma' . t = R - sum_outer |P_y|,  and gamma'_x >= sum_nested |m_xy|), so
          rho <= sum_outer Q_y^2/|P_y| + rho(Model(gamma', nested)),   the latter proved recursively (strictly fewer columns).
     This handles directions where some columns vanish at a smaller scale than the others (0/0 for interval arithmetic in (i)).
prove(gamma, cols, target) -> number of boxes, if rho <= target is PROVED (raises otherwise).  constant(gamma, cols) -> proved target, memoised."""
import itertools, numpy as np
from ivnp import I, DN, UP, linlo
_memo = {}; LOG = []
def _key(gamma, cols):
    d = len(gamma); supp = [x for x in range(d) if any(c[x] != 0 for c in cols)]
    assert all(g >= 0 for g in gamma), "negative budget coefficient"
    cs = []
    for c in cols:
        c = [int(c[x]) for x in supp]; s = 1 if next(v for v in c if v) > 0 else -1; cs.append(tuple(s * v for v in c))
    g = tuple(float(gamma[x]) for x in supp)
    assert all(g[i] >= sum(abs(c[i]) for c in cs) - 1e-12 for i in range(len(g))), f"budget condition gamma >= sum|m| fails: {g} {cs}"
    order = sorted(range(len(g)), key=lambda i: (g[i], tuple(c[i] for c in sorted(cs))))     # light canonicalisation (not essential)
    return tuple(g[i] for i in order), tuple(sorted(tuple(c[i] for i in order) for c in cs))
def _ub(gamma, cols, lo, hi, rng=None):
    d = len(gamma); C = len(cols); B = len(lo); Z = [I(lo[:, i], hi[:, i]) for i in range(d)]; T = [z.sqr() for z in Z]
    Q2 = []; APlo = []; APhi = []; sgn = []
    for c in cols:
        q = I(np.zeros(B)); p = I(np.zeros(B))
        for x in range(d):
            if c[x] != 0: q = q + Z[x] * float(c[x]); p = p + T[x] * float(c[x])
        a = p.abs(); Q2.append(q.sqr().hi); APlo.append(a.lo); APhi.append(a.hi); sgn.append(np.where(p.lo > 0, 1, np.where(p.hi < 0, -1, 0)))
    best = np.full(B, np.inf)
    # ---- (ii) nesting, including the case of no nested column ----
    for outer in itertools.chain.from_iterable(itertools.combinations(range(C), k) for k in range(1, C + 1)):
        nested = [y for y in range(C) if y not in outer]; ok = np.ones(B, bool); cost = np.zeros(B)
        for y in outer:
            ok &= sgn[y] != 0; cost = UP(cost + np.where(APlo[y] > 0, UP(Q2[y] / np.where(APlo[y] > 0, APlo[y], 1.0)), np.inf))
        if not ok.any(): continue
        if not nested: best = np.where(ok, np.minimum(best, cost), best); continue
        for s in itertools.product((1, -1), repeat=len(outer)):
            mk = ok.copy()
            for y, sy in zip(outer, s): mk &= sgn[y] == sy
            if not mk.any(): continue
            g2 = [gamma[x] - sum(sy * cols[y][x] for y, sy in zip(outer, s)) for x in range(d)]
            if any(v < 0 for v in g2): continue        # cannot happen on a nonempty sign region when gamma >= sum|m|; skip defensively
            rs = constant(g2, [cols[y] for y in nested], margin=0.01); best = np.where(mk, np.minimum(best, UP(cost + rs)), best)
    # ---- (i) shares of the slack ----
    S = np.full(B, -np.inf)
    for s in itertools.product((1, -1, 0), repeat=C):
        mk = np.ones(B, bool)
        for y in range(C): mk &= sgn[y] == s[y]
        if not mk.any(): continue
        g2 = [gamma[x] - sum(s[y] * cols[y][x] for y in range(C)) for x in range(d)]; v = linlo(g2, T)
        for y in range(C):
            if s[y] == 0: v = DN(v - APhi[y])
        S = np.where(mk, v, S)
    S = np.maximum(S, 0.0)                               # S >= 0 exactly (gamma >= sum|m|)
    zc = 0.5 * (lo + hi); qc = np.stack([np.abs(zc @ np.array(c, float)) for c in cols], 1) + 1e-300
    cands = [np.full((B, C), 1.0 / C), qc / qc.sum(1, keepdims=True), qc**2 / (qc**2).sum(1, keepdims=True)]
    for y in range(C):
        for wgt in (0.97, 0.75):
            th = np.full((B, C), (1 - wgt) / max(C - 1, 1)); th[:, y] = wgt if C > 1 else 1.0; cands.append(th)
    for th in cands:
        th = th / th.sum(1, keepdims=True) * (1 - 1e-12)   # sum theta <= 1 (rounding-safe); any such theta is valid
        tot = np.zeros(B)
        for y in range(C):
            e = DN(th[:, y] * S); a = DN(APlo[y] + e); rad = DN(e * DN(2 * APlo[y] + e)); den = DN(a + DN(np.sqrt(np.maximum(rad, 0.0))))
            tot = UP(tot + np.where(Q2[y] == 0, 0.0, np.where(den > 0, UP(Q2[y] / np.where(den > 0, den, 1.0)), np.inf)))
        best = np.minimum(best, tot)
    return best
def prove(gamma, cols, target, maxboxes=3e7):
    d = len(gamma); boxes = []
    for f in range(d):
        lo = -np.ones(d); hi = np.ones(d); lo[f] = hi[f] = 1.0; boxes.append(np.r_[lo, hi])
    cur = np.array(boxes); n = 0
    while len(cur):
        nxt = []
        for i in range(0, len(cur), 200000):
            Bx = cur[i:i + 200000]; n += len(Bx); assert n < maxboxes, f"model {gamma} {cols}: too many boxes (not proved)"
            ub = _ub(gamma, cols, Bx[:, :d], Bx[:, d:]); Bx = Bx[ub > target]
            if len(Bx) == 0: continue
            w = Bx[:, d:] - Bx[:, :d]; j = w.argmax(1); r = np.arange(len(Bx))
            if w[r, j].min() < 1e-6:
                b = Bx[w[r, j].argmin()]; raise AssertionError(f"model {gamma} {cols} target {target}: STUCK near z = {0.5 * (b[:d] + b[d:])} (not proved)")
            mid = 0.5 * (Bx[r, j] + Bx[r, d + j]); B1, B2 = Bx.copy(), Bx.copy(); B1[r, d + j] = mid; B2[r, j] = mid; nxt += [B1, B2]
        cur = np.concatenate(nxt) if nxt else np.zeros((0, 2 * d))
    return n
def estimate(gamma, cols, samples=60000, seed=0):
    rng = np.random.default_rng(seed); d = len(gamma); best = 0.0
    for sc in (1.0, 1e-1, 1e-2, 1e-3):
        Zs = rng.uniform(-1, 1, (samples, d)) * np.where(rng.random((samples, d)) < 0.5, 1.0, sc); Zs[np.arange(samples), rng.integers(0, d, samples)] = 1.0
        v = _ub(gamma, cols, Zs, Zs); v = v[np.isfinite(v)]
        if len(v): best = max(best, float(v.max()))
    return best
def constant(gamma, cols, margin=0.04):
    g, cs = _key(gamma, cols)
    if (g, cs) not in _memo:
        est = estimate(list(g), [list(c) for c in cs]); tgt = float(np.ceil((est + margin) * 100) / 100)
        for attempt in range(12):          # a larger target is a weaker but still valid constant
            try: nb = prove(list(g), [list(c) for c in cs], tgt); break
            except AssertionError as e:
                if attempt == 11: raise
                tgt = round(tgt + 0.03, 2)
        _memo[(g, cs)] = tgt
        LOG.append(f"  model gamma={g} columns={cs}: estimate {est:.4f}, PROVED rho <= {tgt} ({nb} boxes)"); print(LOG[-1], flush=True)
    return _memo[(g, cs)]
if __name__ == "__main__":
    constant([3, 3], [[-1, 1]]); constant([3, 1, 1, 1], [[1, 1, -1, -1]]); constant([2, 2, 2], [[2, -1, -1], [0, 1, -1]]); constant([1, 2, 2, 1], [[1, -1, -1, 1], [0, -1, 1, 0]])
