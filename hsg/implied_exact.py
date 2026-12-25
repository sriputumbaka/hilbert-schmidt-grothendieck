"""implied_exact.py -- EXACT certificates that the hard classes 16,17,18,19,20,22,23 follow from the atoms 14,15,21,24,25, CHSH and
trivial matrices by elementary steps (NOTES 13.2).  A certificate for M is a list of terms (lambda_k > 0, B_k', assignment) where B_k'
is a row-symmetric image (row permutation and row signs) of an atom, of the CHSH matrix or of the trivial matrix, and the
assignment sends each column j of B_k' to a column y_j of M with a sign e_j; F_k = sum_j e_j B_k'[:,j] placed in column y_j.
Checked in exact rational arithmetic:  M = sum lambda_k F_k   and   sum lambda_k beta(B_k) = beta(M).
Then G_M <= sum lambda_k G_{F_k} <= sum lambda_k G_{B_k'} <= sum lambda_k beta(B_k) = beta(M)  (seminorm; triangle inequality).
The certificates are found by a floating-point LP with constraint generation and then rationalised."""
import json, itertools, numpy as np
from fractions import Fraction
from scipy.optimize import linprog
cl = json.load(open("hsg/out/rays4_classes.json")); n = 4; ATOMS = [14, 15, 21, 24, 25]; TARGETS = [16, 17, 18, 19, 20, 22, 23]
syms = [(np.array(p), np.array(s)) for p in itertools.permutations(range(n)) for s in itertools.product((1, -1), repeat=n)]
mats = {k: np.array(cl[k]["cols"]).T for k in range(26)}
base = {"trivial": (np.array([[1], [0], [0], [0]]), 1), "CHSH": (np.array([[1, 1], [1, -1], [0, 0], [0, 0]]), 2)}
for k in ATOMS: base[f"class{k}"] = (mats[k], cl[k]["beta"])
def images(B):
    seen = {}
    for p, s in syms:
        Bp = B[p] * s[:, None]; seen[tuple(sorted(tuple(c * (1 if c[np.nonzero(c)[0][0]] > 0 else -1)) for c in Bp.T))] = Bp
    return list(seen.values())
imgs = [(name, im, b) for name, (B, b) in base.items() for im in images(B)]
def is_image(Bp, B): return any((sorted(map(tuple, (B[p] * s[:, None]).T)) == sorted(map(tuple, Bp.T))) for p, s in syms)
out = {}
for k in TARGETS:
    M = mats[k]; N = M.shape[1]; beta = cl[k]["beta"]; cons = []; meta = []; rng = np.random.default_rng(k)
    def add(name, Bp, b, Z):
        F = np.zeros((n, N), dtype=int); asg = []
        for j in range(Bp.shape[1]):
            d = Bp[:, j] @ Z; y = int(np.abs(d).argmax()); e = 1 if d[y] >= 0 else -1; F[:, y] += e * Bp[:, j]; asg.append((y, e))
        cons.append(F.flatten()); meta.append((name, Bp.copy(), b, asg))
    for name, im, b in imgs: add(name, im, b, rng.standard_normal((n, N)))
    for it in range(500):
        r = linprog(-M.flatten().astype(float), A_ub=np.array(cons, float), b_ub=np.array([m[2] for m in meta], float), bounds=[(-2, 2)] * (n * N), method="highs")
        assert r.status == 0, r.message
        Z = r.x.reshape(n, N); viol = 0
        for name, im, b in imgs:
            if sum(np.abs(im[:, j] @ Z).max() for j in range(im.shape[1])) > b + 1e-8: add(name, im, b, Z); viol += 1
        if viol == 0: break
    assert np.abs(Z).max() <= 1 + 1e-7      # the auxiliary box [-2,2] is inactive at the optimum (trivial inequalities are in the base)
    lam = -r.ineqlin.marginals; terms = []
    for i, l in enumerate(lam):
        if l > 1e-9: terms.append((Fraction(float(l)).limit_denominator(60), i))
    # exact verification
    S = np.zeros((n, N), dtype=object); tot = Fraction(0)
    for l, i in terms:
        name, Bp, b, asg = meta[i]; B0, b0 = base[name]; assert b0 == b and is_image(Bp, B0)
        F = np.zeros((n, N), dtype=object)
        for j, (y, e) in enumerate(asg): F[:, y] += e * Bp[:, j].astype(object)
        S += l * F; tot += l * b
    ok = bool((S == M.astype(object)).all()) and tot == beta
    used = sorted({meta[i][0] for _, i in terms})
    print(f"class {k} (beta {beta}): LP value {-r.fun:.6f}; {len(terms)} terms using {used}; exact certificate {'VERIFIED' if ok else 'FAILED'}", flush=True)
    out[k] = dict(verified=ok, terms=[dict(lam=str(l), base=meta[i][0], image=meta[i][1].tolist(), assign=meta[i][3]) for l, i in terms])
json.dump(out, open("hsg/out/implied_certificates.json", "w")); print("all verified:", all(v["verified"] for v in out.values()))
