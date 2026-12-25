"""verify_iv.py -- INDEPENDENT second implementation (Python/numpy, own interval arithmetic, own boxes and splitting)
of the two rigorous computations in bnb_iv.c and lemma_iv.c.  Nothing is read from the C programs.

  main  M beta sigma0 : G(a,tau) <= beta for all angles and all tau in [1/2, 1-sigma0]
  lemma M beta sigma1 : G(a,sigma) <= beta for all angles and all sigma in [0, sigma1]
(G = sum_y sqrt(tau P_y^2 + (1-tau) Q_y^2), P = M^T cos a, Q = M^T sin a, sigma = 1 - tau.)
Taking sigma0 < sigma1 the two statements overlap and give G <= beta for all tau in [1/2, 1]; tau < 1/2 is symmetric.

Interval arithmetic: IEEE doubles, each +,-,*,/,sqrt result widened by one ulp with np.nextafter.  No trig functions:
unit vectors are R^k ((1-q^2)/(1+q^2), 2q/(1+q^2)) with q a double (exact dyadic rational).
Differences from the C code: charts q in [-7/16, 7/16] (main), breadth-first batches, different split rule."""
import sys, json, itertools, time, numpy as np
DN = lambda x: np.nextafter(x, -np.inf); UP = lambda x: np.nextafter(x, np.inf)
class I:
    __slots__ = ("lo", "hi")
    def __init__(s, lo, hi=None): s.lo = np.asarray(lo, float); s.hi = s.lo if hi is None else np.asarray(hi, float)
    def __add__(s, o): o = o if isinstance(o, I) else I(o); return I(DN(s.lo + o.lo), UP(s.hi + o.hi))
    def __sub__(s, o): o = o if isinstance(o, I) else I(o); return I(DN(s.lo - o.hi), UP(s.hi - o.lo))
    def __neg__(s): return I(-s.hi, -s.lo)
    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o); p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return I(DN(np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))), UP(np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))))
    def sqr(s):
        l, h = np.abs(s.lo), np.abs(s.hi); mx = np.maximum(l, h); mn = np.where((s.lo <= 0) & (s.hi >= 0), 0.0, np.minimum(l, h))
        return I(np.maximum(DN(mn * mn), 0.0), UP(mx * mx))
    def divpos(s, o):      # o.lo > 0 required (asserted)
        assert np.all(o.lo > 0); p = [s.lo / o.lo, s.lo / o.hi, s.hi / o.lo, s.hi / o.hi]
        return I(DN(np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))), UP(np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))))
    def sqrt(s): return I(np.maximum(DN(np.sqrt(np.maximum(s.lo, 0.0))), 0.0), UP(np.sqrt(np.maximum(s.hi, 0.0))))
    def abs(s): return I(np.where(s.lo >= 0, s.lo, np.where(s.hi <= 0, -s.hi, 0.0)), np.maximum(np.abs(s.lo), np.abs(s.hi)))
def lin(coefs, ivs):       # sum_x coefs[x] * ivs[x]  (coefs exact small integers)
    acc = I(np.zeros_like(ivs[0].lo))
    for c, v in zip(coefs, ivs):
        if c != 0: acc = acc + v * float(c)
    return acc

mode = sys.argv[1]; M = np.array(json.loads(sys.argv[2]), float); beta = float(sys.argv[3]); sig = float(sys.argv[4]); n, m = M.shape
assert beta == max(abs(M.T @ np.array(s)).sum() for s in itertools.product((1, -1), repeat=n)), "beta mismatch"
roww = np.abs(M).sum(1); t0 = time.time()

def epoint(k, q):          # exact-point enclosure of R^k e(q); k int array, q float array
    Q = I(q); q2 = Q.sqr(); den = q2 + 1.0; cx = (-(q2 - 1.0)).divpos(den); cy = (Q * 2.0).divpos(den)
    lo = np.where(k == 0, cx.lo, np.where(k == 1, -cy.hi, np.where(k == 2, -cx.hi, cy.lo)))
    hi = np.where(k == 0, cx.hi, np.where(k == 1, -cy.lo, np.where(k == 2, -cx.lo, cy.hi)))
    lo2 = np.where(k == 0, cy.lo, np.where(k == 1, cx.lo, np.where(k == 2, -cy.hi, -cx.hi)))
    hi2 = np.where(k == 0, cy.hi, np.where(k == 1, cx.hi, np.where(k == 2, -cy.lo, -cx.lo)))
    return I(lo, hi), I(lo2, hi2)

if mode == "main":
    combos = np.array(list(itertools.product(range(3), repeat=n)))
    def bound(K, QL, QH, TL, TH):
        VX, VY = [], []
        for x in range(n):
            x0, y0 = epoint(K[:, x], QL[:, x]); x1, y1 = epoint(K[:, x], QH[:, x])
            den = x0 * x1 + y0 * y1 + 1.0; xa = (x0 + x1).divpos(den); ya = (y0 + y1).divpos(den)
            VX.append([x0, x1, xa]); VY.append([y0, y1, ya])
        tm = 0.5 * (TL + TH); h = UP(np.maximum(UP(TH - tm), UP(tm - TL))); TM = I(tm); OM = -(TM - 1.0); TT = I(TL, TH); OT = -(TT - 1.0)
        best = np.full(len(K), -np.inf); bestD = np.zeros(len(K))
        for c in combos:
            Gs = I(np.zeros(len(K))); D = I(np.zeros(len(K))); direct = np.zeros(len(K))
            for y in range(m):
                P = lin(M[:, y], [VX[x][c[x]] for x in range(n)]); Q = lin(M[:, y], [VY[x][c[x]] for x in range(n)])
                P2, Q2 = P.sqr(), Q.sqr(); r = (TM * P2 + OM * Q2).sqrt(); tang = r.lo > 1e-6
                rs = I(np.where(tang, r.lo, 1.0), np.where(tang, r.hi, 1.0)); d = (P2 - Q2).divpos(rs * 2.0)
                Gs = Gs + I(np.where(tang, r.lo, 0.0), np.where(tang, r.hi, 0.0)); D = D + I(np.where(tang, d.lo, 0.0), np.where(tang, d.hi, 0.0))
                rr = (TT * P2 + OT * Q2).sqrt(); direct = UP(direct + np.where(tang, 0.0, rr.hi))
            tb = UP(np.maximum(np.abs(D.lo), np.abs(D.hi)) * h); tot = UP(UP(Gs.hi + tb) + direct)
            upd = tot > best; best = np.where(upd, tot, best); bestD = np.where(upd, tb, bestD)
        return best, bestD
    R = 7.0 / 16
    init = [(k, a) for k in range(4) for a in (0, 1)]
    boxes = []
    for c in itertools.product(init[:4], *([init] * (n - 1))):      # x=1: k in {0,1} only (half circle [-47.3, 137.3] degrees)
        boxes.append([b[0] for b in c] + [(-R if b[1] == 0 else 0.0) for b in c] + [(0.0 if b[1] == 0 else R) for b in c] + [0.5, 1.0 - sig])
    cur = np.array(boxes); examined = leaves = 0; maxleaf = -np.inf; minw = np.inf
    while len(cur):
        nxt = []
        for i in range(0, len(cur), 4000):
            B = cur[i:i + 4000]; K = B[:, :n].astype(int); QL, QH, TL, TH = B[:, n:2 * n], B[:, 2 * n:3 * n], B[:, 3 * n], B[:, 3 * n + 1]
            ub, tb = bound(K, QL, QH, TL, TH); examined += len(B); done = ub <= beta; leaves += int(done.sum())
            if done.any(): maxleaf = max(maxleaf, ub[done].max())
            B = B[~done]
            if len(B) == 0: continue
            w = B[:, 2 * n:3 * n] - B[:, n:2 * n]; blame = np.concatenate([roww[None, :] * w * w, 2.0 * tb[~done][:, None]], axis=1); j = blame.argmax(1); r = np.arange(len(B))
            lo = np.where(j < n, B[r, n + np.minimum(j, n - 1)], B[r, 3 * n]); hi = np.where(j < n, B[r, 2 * n + np.minimum(j, n - 1)], B[r, 3 * n + 1]); mid = 0.5 * (lo + hi)
            minw = min(minw, (hi - lo).min()); assert minw > 1e-12, "STUCK: not proved"
            B1, B2 = B.copy(), B.copy(); cH = np.where(j < n, 2 * n + np.minimum(j, n - 1), 3 * n + 1); cL = np.where(j < n, n + np.minimum(j, n - 1), 3 * n)
            B1[r, cH] = mid; B2[r, cL] = mid; nxt += [B1, B2]
        cur = np.concatenate(nxt) if nxt else np.zeros((0, 3 * n + 2))
    print(f"PROVED (verify_iv main): G <= {beta:g} for all angles, tau in [0.5, {1.0 - sig!r}]; boxes {examined}, leaves {leaves}, largest leaf bound {maxleaf!r}, smallest split {minw:.3g}, {time.time()-t0:.0f}s")

if mode == "lemma":
    s0 = UP(np.sqrt(sig)) * (1 + 1e-12); assert DN(s0 * s0) >= sig; c0 = DN(1.0 - sig)
    def certify(E, QL, QH):
        B = len(E); U, W, I1 = [], [], []
        for x in range(n):
            ql, qh = QL[:, x], QH[:, x]; amin = np.where((ql <= 0) & (qh >= 0), 0.0, np.minimum(np.abs(ql), np.abs(qh))); amax = np.maximum(np.abs(ql), np.abs(qh))
            f = lambda q: I(q).sqr().divpos(I(q).sqr() + 1.0); g = lambda q: (I(q) * 2.0).divpos(I(q).sqr() + 1.0)
            U.append(I(f(amin).lo, f(amax).hi)); W.append(I(g(ql).lo, g(qh).hi))
            I1.append(I(I(np.ones(B)).divpos(I(amax).sqr() + 1.0).lo, I(np.ones(B)).divpos(I(amin).sqr() + 1.0).hi))
        P, Q, AP, p = [], [], [], []
        for y in range(m):
            me = E * M[:, y][None, :]; py = me.sum(1); acc = I(np.zeros(B)); q = I(np.zeros(B))
            for x in range(n):
                if M[x, y] != 0: acc = acc + U[x] * I(me[:, x]); q = q + W[x] * I(me[:, x])
            Py = -(acc * 2.0 - I(py)); P.append(Py); Q.append(q); AP.append(Py.abs()); p.append(py)
        nub = np.zeros(B); qub = np.zeros(B)
        for y in range(m): nub = UP(nub + AP[y].hi); qub = UP(qub + Q[y].abs().hi)
        ok = UP(nub + UP(s0 * qub)) <= beta
        for z in range(-1, m):
            r1 = np.zeros(B); nhi = np.zeros(B); good = np.ones(B, bool)
            for y in range(m):
                if y == z: continue
                pos = AP[y].lo > 0; good &= pos; ap = I(np.where(pos, AP[y].lo, 1.0), np.where(pos, AP[y].hi, 1.0))
                t = Q[y].sqr().divpos(ap * (2 * c0)); r1 = DN(DN(r1 + DN(0.5 * ap.lo)) - t.hi); nhi = UP(nhi + ap.hi)
            if z < 0: ok |= good & (r1 >= 0); continue
            tight = good & (p[z] == 0); sumabs = np.zeros(B)
            for y in range(m):
                if y != z: sumabs += np.abs(p[y]); tight &= np.where(p[y] > 0, P[y].lo > 0, np.where(p[y] < 0, P[y].hi < 0, False))
            tight &= sumabs == beta; S = np.zeros(B)
            for x in range(n):
                mx = M[x, z] * E[:, x]; g = np.zeros(B)
                for y in range(m):
                    if y != z: g += E[:, x] * np.sign(p[y]) * M[x, y]
                need = mx != 0; tight &= ~need | (g > 0)
                S = UP(S + np.where(need & (g > 0), UP(UP(mx * mx / np.where(g > 0, g, 1.0)) * I1[x].hi), 0.0))
            ok |= tight & (r1 >= S)
            r0 = DN(beta - nhi); pos = r0 > 0; needv = UP(Q[z].sqr().hi / np.where(pos, DN(2 * r0), 1.0)); ok |= good & pos & (r1 >= needv)
        return ok
    boxes = []
    for e in itertools.product((1, -1), repeat=n - 1):
        for c in itertools.product(range(3), repeat=n):
            boxes.append([1] + list(e) + [-1 + 2 * k / 3 for k in c] + [-1 + 2 * (k + 1) / 3 if k < 2 else 1.0 for k in c])
    cur = np.array(boxes); examined = cert = 0; minw = np.inf
    while len(cur):
        nxt = []
        for i in range(0, len(cur), 50000):
            B = cur[i:i + 50000]; ok = certify(B[:, :n], B[:, n:2 * n], B[:, 2 * n:]); examined += len(B); cert += int(ok.sum()); B = B[~ok]
            if len(B) == 0: continue
            w = B[:, 2 * n:] - B[:, n:2 * n]; j = w.argmax(1); r = np.arange(len(B)); mid = 0.5 * (B[r, n + j] + B[r, 2 * n + j]); minw = min(minw, w[r, j].min())
            assert minw > 1e-12, "STUCK: not proved"
            B1, B2 = B.copy(), B.copy(); B1[r, 2 * n + j] = mid; B2[r, n + j] = mid; nxt += [B1, B2]
        cur = np.concatenate(nxt) if nxt else np.zeros((0, 3 * n))
    print(f"PROVED (verify_iv lemma): G <= {beta:g} for all angles, sigma in [0, {sig!r}]; boxes {examined}, certified {cert}, smallest split {minw:.3g}, {time.time()-t0:.0f}s")
