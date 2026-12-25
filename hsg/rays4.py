"""rays4.py -- finite reduction of the 4 x N case (NOTES section 12).
For n = 4 Alice settings: (S) for all N and all M  <=>  for every Alice configuration the ellipse E lies in a zonotope
Z_lambda = sum_a lambda_a [-a, a] (a = the 8 sign patterns up to sign).  h_Z is linear on each cone of the arrangement {<a,m> = 0}
and h_E is convex and positively homogeneous, so E in Z_lambda  <=>  h_E(r) <= h_Z(r) at the RAYS r of the arrangement.
By LP duality, (S) for 4 x N  <=>  (S) for the matrices M_mu = [mu_j r_j] where mu is a vertex of
   Pi = { mu >= 0 : sum_j mu_j |<a, r_j>| <= 1 for the 8 patterns a }.
This script lists the rays (exact integers), enumerates the vertices of Pi with cddlib (NOTE: this build is floating point; the result is confirmed by an exact enumeration in hsg/indep4N/rays.py) and classifies the
resulting matrices up to row permutations/sign flips (column order and signs are irrelevant)."""
import itertools, json, sys, time, numpy as np, sympy as sp
from fractions import Fraction
from math import gcd
n = 4
pats = [np.array((1,) + p) for p in itertools.product((1, -1), repeat=n - 1)]
rays = set()
for tri in itertools.combinations(range(len(pats)), 3):
    A = sp.Matrix([list(map(int, pats[i])) for i in tri])
    ns = A.nullspace()
    if len(ns) != 1: continue
    v = ns[0]; den = sp.ilcm(*[sp.Rational(x).q for x in v]); v = [int(x * den) for x in v]; g = 0
    for x in v: g = gcd(g, abs(x))
    v = [x // g for x in v]
    if next(x for x in v if x) < 0: v = [-x for x in v]
    rays.add(tuple(v))
rays = sorted(rays); J = len(rays); print("rays (up to sign):", J); print(rays)
A = np.array([[abs(int(np.dot(a, r))) for r in rays] for a in pats])
if len(sys.argv) > 1 and sys.argv[1] == "vertices":
    import cdd
    t0 = time.time(); rows = [[1] + [-int(x) for x in A[i]] for i in range(len(pats))] + [[0] + [1 if k == j else 0 for k in range(J)] for j in range(J)]
    mat = cdd.matrix_from_array([[Fraction(x) for x in r] for r in rows], rep_type=cdd.RepType.INEQUALITY)
    G = cdd.copy_generators(cdd.polyhedron_from_matrix(mat)); V = [[Fraction(x) for x in r[1:]] for r in G.array if r[0] == 1]
    print("vertices of Pi:", len(V), f"({time.time()-t0:.0f}s)")
    perms = list(itertools.permutations(range(n))); signs = list(itertools.product((1, -1), repeat=n))
    def canon(cols):      # cols: list of integer 4-vectors (with multiplicity scaling); canonical form under row perms/signs, column sign/order
        best = None
        for p in perms:
            for s in signs:
                c = []
                for v in cols:
                    w = [s[i] * v[p[i]] for i in range(n)]
                    if next(x for x in w if x) < 0: w = [-x for x in w]
                    c.append(tuple(w))
                c = tuple(sorted(c))
                if best is None or c < best: best = c
        return best
    classes = {}
    for mu in V:
        if not any(mu): continue
        den = 1
        for x in mu: den = den * x.denominator // gcd(den, x.denominator)
        cols = [tuple(int(mu[j] * den) * r for r in rays[j]) for j in range(J) if mu[j]]
        g = 0
        for c in cols:
            for x in c: g = gcd(g, abs(x))
        cols = [tuple(x // g for x in c) for c in cols]
        classes.setdefault(canon(cols), 0); classes[canon(cols)] += 1
    out = []
    for c, cnt in sorted(classes.items(), key=lambda kv: (len(kv[0]), kv[0])):
        Mx = np.array(c).T; beta = max(abs(Mx.T @ a).sum() for a in pats)
        print(f"columns {len(c)}  beta {beta}  orbit {cnt}  M^T rows = columns: {c}"); out.append(dict(cols=[list(v) for v in c], beta=int(beta), orbit=cnt))
    print("classes:", len(out)); json.dump(out, open("hsg/out/rays4_classes.json", "w"))
