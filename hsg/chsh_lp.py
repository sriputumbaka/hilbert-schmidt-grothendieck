"""chsh_lp.py -- which extreme 4 x N classes follow from CHSH and trivial inequalities alone?
For M (4 x N) maximise <M,Z> over the relaxation {Z : |Z_xy| <= 1, all CHSH inequalities on every 2x2 minor}.  If the maximum
equals beta(M), LP duality gives M = sum lambda_k F_k (F_k trivial or CHSH, entrywise, with cancellations allowed) and
sum lambda_k beta(F_k) = beta(M); then (S) for M follows from the seminorm property and the CHSH identity.
Floating-point LP (HiGHS); a dual solution is rationalised and verified exactly when the maximum equals beta."""
import json, itertools, sys, numpy as np
from fractions import Fraction
from scipy.optimize import linprog
cl = json.load(open("hsg/out/rays4_classes.json")); res = []; dec = {}
for k, c in enumerate(cl):
    M = np.array(c["cols"]).T; n, N = M.shape; beta = c["beta"]; rows = []; terms = []
    for x in range(n):
        for y in range(N):
            for s in (1, -1):
                F = np.zeros((n, N)); F[x, y] = s; rows.append(F.flatten()); terms.append((1, F))
    for x1, x2 in itertools.combinations(range(n), 2):
        for y1, y2 in itertools.combinations(range(N), 2):
            for e in itertools.product((1, -1), repeat=4):
                if e[0] * e[1] * e[2] * e[3] != -1: continue
                F = np.zeros((n, N)); F[x1, y1], F[x1, y2], F[x2, y1], F[x2, y2] = e; rows.append(F.flatten()); terms.append((2, F))
    Aub = np.array(rows); b = np.array([t[0] for t in terms], float)
    r = linprog(-M.flatten().astype(float), A_ub=Aub, b_ub=b, bounds=[(None, None)] * (n * N), method="highs")
    val = -r.fun; lam = -r.ineqlin.marginals; ok = False
    if abs(val - beta) < 1e-7:      # exact verification of the decomposition
        L = [Fraction(float(v)).limit_denominator(24) if v > 1e-9 else Fraction(0) for v in lam]
        S = sum((L[i] * terms[i][1].astype(int).astype(object) for i in range(len(L)) if L[i]), np.zeros((n, N), dtype=object))
        ok = bool((S == M).all()) and sum(L[i] * terms[i][0] for i in range(len(L))) == beta
    if ok: dec[k] = [(str(L[i]), terms[i][1].astype(int).tolist()) for i in range(len(L)) if L[i]]
    res.append((k, N, beta, val, ok)); print(f"class {k:2d} cols {N} beta {beta:2d}: CHSH-relaxation maximum {val:.6f}  ->  {'DECOMPOSABLE (exactly verified)' if ok else ('decomposable? (not verified)' if abs(val-beta)<1e-7 else 'NOT implied by CHSH')}")
print("not implied by CHSH:", [k for k, N, b, v, ok in res if v > b + 1e-7])
json.dump(dec, open("hsg/out/chsh_decomp.json", "w"))
