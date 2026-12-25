"""pi_sample.py -- RECONNAISSANCE ONLY (sampling is not enumeration): vertices of the polytope Pi_n = {mu >= 0, A mu <= 1} of the
n x N reduction (NOTES 12.1), found by linear programmes with random objectives, verified exactly, classified under signed
permutations of the rows.  usage: pi_sample.py n samples seed [out.json]"""
import sys, itertools, json, time, numpy as np, sympy as sp
from fractions import Fraction
from math import gcd
from scipy.optimize import linprog
n, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
pats = [np.array((1,) + p) for p in itertools.product((1, -1), repeat=n - 1)]; rays = set()
for sub in itertools.combinations(range(len(pats)), n - 1):
    ns = sp.Matrix([list(map(int, pats[i])) for i in sub]).nullspace()
    if len(ns) != 1: continue
    v = ns[0]; den = sp.ilcm(*[sp.Rational(x).q for x in v]); v = [int(x * den) for x in v]; g = 0
    for x in v: g = gcd(g, abs(x))
    v = [x // g for x in v]
    if next(x for x in v if x) < 0: v = [-x for x in v]
    rays.add(tuple(v))
rays = sorted(rays); J = len(rays); R = np.array(rays); A = np.abs(np.array(pats) @ R.T)       # 2^(n-1) x J, integers
perms = list(itertools.permutations(range(n))); signs = list(itertools.product((1, -1), repeat=n))
def canon(cols):
    C = np.array(cols); best = None
    for p in perms:
        Cp = C[:, p]
        for s in signs:
            D = Cp * np.array(s); first = D[np.arange(len(D)), (D != 0).argmax(1)]; D = D * np.where(first < 0, -1, 1)[:, None]
            key = tuple(sorted(map(tuple, D)))
            if best is None or key < best: best = key
    return best
def exact_vertex(x):
    supp = [j for j in range(J) if x[j] > 1e-9]; act = [i for i in range(len(pats)) if A[i] @ x > 1 - 1e-9]
    if len(supp) == 0 or len(act) < len(supp): return None
    Ms = sp.Matrix([[int(A[i, j]) for j in supp] for i in act])
    if Ms.rank() != len(supp): return None
    sol = Ms.solve_least_squares(sp.ones(len(act), 1)) if len(act) > len(supp) else Ms.LUsolve(sp.ones(len(act), 1))
    mu = [sp.nsimplify(v) for v in sol]
    if any(v <= 0 for v in mu) or any((Ms * sp.Matrix(mu))[i] != 1 for i in range(len(act))): return None
    full = np.zeros(J, dtype=object); 
    for j, v in zip(supp, mu): full[j] = Fraction(int(v.p), int(v.q))
    if any(sum(int(A[i, j]) * full[j] for j in supp) > 1 for i in range(len(pats))): return None
    return supp, [full[j] for j in supp]
classes = {}; t0 = time.time(); bad = 0; hist = []
for it in range(samples):
    mode = it % 3                      # three objective families: sparse, dense log-normal relative to column sums, dense relative to a random pattern mix
    if mode == 0:
        k = rng.integers(1, min(J, 2 ** (n - 1)) + 4); c = np.zeros(J); idx = rng.choice(J, size=min(k, J), replace=False); c[idx] = rng.exponential(1, len(idx)) / A[:, idx].max(0)
    elif mode == 1: c = np.exp(rng.normal(0, rng.choice([0.05, 0.2, 0.5]), J)) * A.sum(0)
    else: w = rng.dirichlet(np.ones(len(pats)) * rng.choice([0.3, 1, 3])); c = (w @ A) * np.exp(rng.normal(0, rng.choice([0.02, 0.1, 0.3]), J))
    r = linprog(-c, A_ub=A, b_ub=np.ones(len(pats)), bounds=[(0, None)] * J, method="highs-ds")
    ev = exact_vertex(r.x) if r.status == 0 else None
    if ev is None: bad += 1; continue
    supp, mu = ev; den = 1
    for v in mu: den = den * v.denominator // gcd(den, v.denominator)
    cols = [tuple(int(v * den) * x for x in rays[j]) for j, v in zip(supp, mu)]; g = 0
    for cc in cols:
        for x in cc: g = gcd(g, abs(x))
    key = canon([tuple(x // g for x in cc) for cc in cols]); classes[key] = classes.get(key, 0) + 1
    if (it + 1) % max(1, samples // 10) == 0: hist.append((it + 1, len(classes))); print(f"  samples {it+1}: classes found {len(classes)}  (not exact vertices: {bad})  {time.time()-t0:.0f}s", flush=True)
ncols = {}
for key in classes: ncols[len(key)] = ncols.get(len(key), 0) + 1
once = sum(1 for v in classes.values() if v == 1)
print(f"n={n}: rays {J}; samples {samples}; distinct classes found {len(classes)} (seen once: {once}); by number of columns {dict(sorted(ncols.items()))}")
if len(sys.argv) > 4: json.dump([dict(cols=[[int(x) for x in c] for c in k], hits=int(v)) for k, v in sorted(classes.items(), key=lambda kv: -kv[1])], open(sys.argv[4], "w"))
