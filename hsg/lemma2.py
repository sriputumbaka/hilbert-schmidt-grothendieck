"""lemma2.py -- rigorous proof that G(a,sigma) <= beta for ALL angles and ALL sigma in [0, sigma1], for matrices whose classical
maximisers form faces of the cube (Gisin II).  Run from the hsg directory:  python lemma2.py M_json beta sigma1
G = sum_y sqrt((1-sigma) P_y^2 + sigma Q_y^2), P = M^T cos a, Q = M^T sin a.

Charts as in lemma_iv.c: cos a_x = eps_x (1 - 2u_x), sin a_x = eps_x w_x, u = q^2/(1+q^2), w = 2q/(1+q^2), q in [-1,1].
P_y = p_y - 2 sum_x M_xy eps_x u_x (p_y integer), Q_y = sum_x M_xy eps_x w_x.

Certificates for a box of q's (each is a complete proof that G <= beta on the box for the stated sigma range):
 A     N + sum_y min(s0 |Q_y|, sigma1 max(0, Q_y^2/(2|P_y|) - |P_y|/2)) <= beta   (sigma <= sigma1 only; s0 >= sqrt(sigma1)).
       Each term: sqrt((1-s)P^2+sQ^2) <= |P| + sqrt(s)|Q|, and (concavity, tangent at 0) <= |P| + s(Q^2-P^2)/(2|P|).
 FACE  for a tight face Phi (pinned set T with signs = chart signs there, type-I columns with signs sig_y, type-II columns):
       if every type-I column keeps its sign on the box and  R1 := sum_{y in I} (|P_y|/2 - Q_y^2/(2|P_y|)) >= rho_Phi,  then G <= beta
       for every sigma in [0,1].  Proof: each term is concave in sigma, so for y in I  sqrt((1-s)P^2+sQ^2) <= |P| + s(Q^2-P^2)/(2|P|);
       sum_I sig_y P_y = beta - 2 sum_T gamma_x u_x =: beta - R0 identically (it is affine in X and equals beta on the face);
       for y in II, P_y and Q_y involve pinned coordinates only, |w_x| <= 2 sqrt(u_x), and the model inequality (models.py, proved
       by its own interval computation; now models2.py, general and recursive) gives sum_II sqrt(P^2 + s Q^2) <= R0 + s rho_Phi.
 FA    for a tight face whose type-I columns keep their signs on the box: N = beta - R0 + sum_II |P_y| exactly, so (as in A)
       G <= beta - R0 + sum_II|P_y| + ex, ex = sum_y min(s0|Q_y|, sigma1 max(0, Q_y^2/(2|P_y|) - |P_y|/2));  certified if R0 - sum_II|P_y| >= ex.  (sigma <= sigma1)
 C1    one column z set aside, the others nonzero: R0 = beta - sum_{y!=z}|P_y| > 0, R1 as above over y != z, R1 >= 0 and
       Q_z^2 <= 2 R0 R1.   (R0 >= |P_z| because N(X) <= beta; then (R0 + s R1)^2 >= P_z^2 + s Q_z^2.)   Any sigma in [0,1].
"""
import sys, json, itertools, time, numpy as np
from ivnp import I, DN, UP
M = np.array(json.loads(sys.argv[1]), float); beta = float(sys.argv[2]); sig1 = float(sys.argv[3]); n, m = M.shape; Mi = M.astype(int)
assert beta == max(abs(M.T @ np.array(s)).sum() for s in itertools.product((1, -1), repeat=n))
t0 = time.time()
# ---------- tight faces (exact integer arithmetic) ----------
from fractions import Fraction
def Nval(X): return sum(abs(sum(int(Mi[x, y]) * X[x] for x in range(n))) for y in range(m))
faces = []
for pat in itertools.product((1, -1, 0), repeat=n):
    free = [x for x in range(n) if pat[x] == 0]
    if Nval([Fraction(p) for p in pat]) != beta: continue
    if any(Nval([pat[x] if pat[x] else v[free.index(x)] for x in range(n)]) != beta for v in itertools.product((1, -1), repeat=len(free))): continue
    pinned = [x for x in range(n) if pat[x] != 0]
    base = [sum(int(Mi[x, y]) * pat[x] for x in pinned) for y in range(m)]
    II = [y for y in range(m) if base[y] == 0 and all(Mi[x, y] == 0 for x in free)]; Icols = [y for y in range(m) if y not in II]
    if any(base[y] == 0 for y in Icols): continue      # a type-I column vanishing at the centre would change sign on the face: impossible on a tight face; skip defensively
    sg = {y: (1 if base[y] > 0 else -1) for y in Icols}
    gam = {x: pat[x] * sum(sg[y] * int(Mi[x, y]) for y in Icols) for x in pinned}
    assert sum(gam.values()) == beta and all(sum(sg[y] * int(Mi[x, y]) for y in Icols) == 0 for x in free)   # sum_I sig_y P_y = beta - 2 sum gamma u
    faces.append(dict(pat=pat, pinned=pinned, I=Icols, II=II, sig=sg, gamma=gam))
# ---------- model constants ----------
import models2
def model_rho(f):
    """proved model constant of the face (models2.py: general recursive prover; any number of type-II columns)."""
    if not f["II"]: return 0.0
    cols = [[int(Mi[x, y]) * f["pat"][x] for x in f["pinned"]] for y in f["II"]]
    return models2.constant([f["gamma"][x] for x in f["pinned"]], cols)
for f in faces: f["rho"] = model_rho(f)
print(f"tight faces {len(faces)} (all signs); model constants proved in {time.time()-t0:.0f}s", flush=True)
s0 = UP(np.sqrt(sig1)) * (1 + 1e-12); assert DN(s0 * s0) >= sig1
ufun = lambda q: I(q).sqr().divpos(I(q).sqr() + 1.0); wfun = lambda q: (I(q) * 2.0).divpos(I(q).sqr() + 1.0)
def certify(E, QL, QH):
    B = len(E); U, W = [], []
    for x in range(n):
        ql, qh = QL[:, x], QH[:, x]; amin = np.where((ql <= 0) & (qh >= 0), 0.0, np.minimum(np.abs(ql), np.abs(qh))); amax = np.maximum(np.abs(ql), np.abs(qh))
        U.append(I(ufun(amin).lo, ufun(amax).hi)); W.append(I(wfun(ql).lo, wfun(qh).hi))      # u increasing in |q|, w increasing on [-1,1]
    P, Q2hi, APlo, APhi, half = [], [], [], [], []
    for y in range(m):
        me = E * M[:, y][None, :]; py = me.sum(1); acc = I(np.zeros(B)); q = I(np.zeros(B))
        for x in range(n):
            if M[x, y] != 0: acc = acc + U[x] * I(me[:, x]); q = q + W[x] * I(me[:, x])
        Py = -(acc * 2.0 - I(py)); P.append(Py); a = Py.abs(); APlo.append(a.lo); APhi.append(a.hi); Q2hi.append(q.sqr().hi)
        pos = a.lo > 0; half.append(np.where(pos, DN(DN(0.5 * a.lo) - UP(Q2hi[-1] / np.where(pos, DN(2 * a.lo), 1.0))), -np.inf))   # lower bound of |P|/2 - Q^2/(2|P|)
    nub = np.zeros(B); ex = np.zeros(B)
    for y in range(m):      # per column: f_y(sigma) <= |P| + min(s0 |Q|, sigma1 * max(0, Q^2/(2|P|) - |P|/2))   (triangle inequality / tangent at sigma = 0)
        nub = UP(nub + APhi[y]); ex = UP(ex + np.minimum(UP(s0 * UP(np.sqrt(Q2hi[y]))), UP(sig1 * np.maximum(0.0, -half[y]))))
    ok = UP(nub + ex) <= beta; kind = np.where(ok, 1, 0)
    for f in faces:
        match = np.ones(B, bool)
        for x in f["pinned"]: match &= E[:, x] == f["pat"][x]
        if not match.any(): continue
        r1 = np.zeros(B)
        for y in f["I"]:
            match &= (P[y].lo > 0) if f["sig"][y] > 0 else (P[y].hi < 0); r1 = DN(r1 + half[y])
        new = match & (r1 >= f["rho"]) & ~ok; ok |= new; kind = np.where(new, 2, kind)
        # FA: with the type-I signs fixed, N = beta - R0 + sum_II |P_y| exactly, so G <= N + ex <= beta if R0 - sum_II|P_y| >= ex.
        # two rigorous lower bounds of R0 - sum_II |P_y|: interval difference, and the coefficientwise form 2 sum_T (gamma_x - sum_II |m_xy|) u_x
        r0 = np.zeros(B); cw = np.zeros(B); p2 = np.zeros(B)
        for x in f["pinned"]:
            r0 = DN(r0 + DN(2.0 * f["gamma"][x] * U[x].lo)); c = f["gamma"][x] - sum(abs(int(Mi[x, y])) for y in f["II"])
            if c > 0: cw = DN(cw + DN(2.0 * c * U[x].lo))
            elif c < 0: cw = DN(cw + DN(2.0 * c * U[x].hi))
        for y in f["II"]: p2 = UP(p2 + APhi[y])
        new = match & (np.maximum(DN(r0 - p2), cw) >= ex) & ~ok; ok |= new; kind = np.where(new, 4, kind)
    for z in range(m):
        r1 = np.zeros(B); nhi = np.zeros(B); good = np.ones(B, bool)
        for y in range(m):
            if y != z: good &= APlo[y] > 0; r1 = DN(r1 + half[y]); nhi = UP(nhi + APhi[y])
        r0 = DN(beta - nhi); new = good & (r0 > 0) & (r1 >= 0) & (Q2hi[z] <= DN(2 * DN(np.where(good & (r0 > 0) & (r1 >= 0), r0 * r1, 0.0)))) & ~ok
        ok |= new; kind = np.where(new, 3, kind)
    return ok, kind
boxes = []
for e in itertools.product((1, -1), repeat=n - 1):
    for c in itertools.product(range(2), repeat=n):
        boxes.append([1] + list(e) + [-1.0 + k for k in c] + [0.0 + k for k in c])
cur = np.array(boxes); examined = 0; cnt = np.zeros(5, int); minw = np.inf; depth = 0
while len(cur):
    nxt = []; depth += 1
    for i in range(0, len(cur), 100000):
        B = cur[i:i + 100000]; ok, kind = certify(B[:, :n], B[:, n:2 * n], B[:, 2 * n:]); examined += len(B); cnt += np.bincount(kind, minlength=5); B = B[~ok]
        if len(B) == 0: continue
        w = B[:, 2 * n:] - B[:, n:2 * n]; j = w.argmax(1); r = np.arange(len(B)); mid = 0.5 * (B[r, n + j] + B[r, 2 * n + j]); minw = min(minw, w[r, j].min())
        if minw < 1e-7:
            b = B[w[r, j].argmin()]; print("STUCK (not proved). example box: eps", b[:n], "q lo", b[n:2 * n], "q hi", b[2 * n:], "; remaining", len(cur)); sys.exit(3)
        B1, B2 = B.copy(), B.copy(); B1[r, 2 * n + j] = mid; B2[r, n + j] = mid; nxt += [B1, B2]
    cur = np.concatenate(nxt) if nxt else np.zeros((0, 3 * n))
    if len(cur) > float(__import__("os").environ.get("LEMMA2_MAXOPEN", 6e6)):
        c = (cur[:, n:2*n] + cur[:, 2*n:]) / 2; idx = np.random.default_rng(0).integers(0, len(cur), 12)
        print("ABORT (not proved): too many open boxes", len(cur), "; sample of open boxes (eps | q centre | width):")
        for i in idx: print("   ", cur[i, :n].astype(int), np.round(c[i], 5), f"{(cur[i, 2*n:] - cur[i, n:2*n]).max():.2e}")
        sys.exit(3)
    print(f"  depth {depth}: open boxes {len(cur)}, examined {examined}, smallest width {minw:.2e}", flush=True)
print(f"PROVED (lemma2): G <= {beta:g} for all angles and all sigma in [0, {sig1!r}]; boxes examined {examined}; split {cnt[0]}, certified A {cnt[1]}, FACE {cnt[2]}, C1 {cnt[3]}, FA {cnt[4]}; smallest split width {minw:.3g}; {time.time()-t0:.0f}s")
