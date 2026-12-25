"""tight_faces.py -- all faces of the cube [-1,1]^n on which N(X) = ||M^T X||_1 is identically beta (exact integer/half-integer arithmetic).
A face is given by a pattern in {+1,-1,0}^n (0 = free coordinate).  N is convex, so N == beta on the face iff N = beta at its centre
and at all its vertices.  For each tight face: type-II columns (identically zero on the face), type-I columns with their signs,
gamma_x = eps_x * sum_{y in I} sign_y M_xy for the pinned x, and whether it is maximal."""
import sys, json, itertools, numpy as np
from fractions import Fraction
M = np.array(json.loads(sys.argv[1]), dtype=int); n, m = M.shape
beta = max(abs(M.T @ np.array(s)).sum() for s in itertools.product((1, -1), repeat=n))
def N(X): return sum(abs(sum(int(M[x, y]) * X[x] for x in range(n))) for y in range(m))
faces = []
for pat in itertools.product((1, -1, 0), repeat=n):
    free = [x for x in range(n) if pat[x] == 0]
    if N([Fraction(p) for p in pat]) != beta: continue
    if any(N([pat[x] if pat[x] else v[free.index(x)] for x in range(n)]) != beta for v in itertools.product((1, -1), repeat=len(free))): continue
    faces.append(pat)
def sub(a, b): return all(b[x] == 0 or a[x] == b[x] for x in range(n))      # face a contained in face b
out = []
for f in sorted(faces, key=lambda p: (-sum(1 for v in p if v == 0), p)):
    if f[next(x for x in range(n) if f[x] != 0)] != 1 and any(v != 0 for v in f): continue   # up to global sign: first pinned coordinate +1
    maximal = not any(g != f and sub(f, g) for g in faces)
    pinned = [x for x in range(n) if f[x] != 0]; free = [x for x in range(n) if f[x] == 0]
    base = [sum(int(M[x, y]) * f[x] for x in pinned) for y in range(m)]
    II = [y for y in range(m) if base[y] == 0 and all(M[x, y] == 0 for x in free)]
    I = [y for y in range(m) if y not in II]
    # sign of type-I columns at the face centre (nonzero there: affine and not identically zero on the face... centre value = base)
    sig = {y: (1 if base[y] > 0 else -1 if base[y] < 0 else 0) for y in I}
    gam = {x: f[x] * sum(sig[y] * int(M[x, y]) for y in I) for x in pinned}
    out.append(dict(face=f, dim=len(free), maximal=maximal, II=II, sig=sig, gamma=gam, base=base))
    print("face", f, "dim", len(free), "maximal" if maximal else "", "| zero cols", [y + 1 for y in II], "| col values at centre", base, "| gamma", {x + 1: g for x, g in gam.items()})
print(f"beta={beta}: tight faces (up to global sign) {len(out)}; by dimension", {d: sum(1 for o in out if o['dim'] == d) for d in range(n + 1)})
