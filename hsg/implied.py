"""implied.py -- which extreme 4 x N classes are IMPLIED by others through elementary steps?
If B (4 x K) satisfies (S), then so does every matrix F obtained from a row-symmetric image of B by adding some of its columns
(with signs) into common columns: G_F <= G_B by the triangle inequality for the seminorm h.  Hence M satisfies (S) whenever
M = sum lambda_k F_k (entrywise) with sum lambda_k beta(B_k) = beta(M).  By LP duality this holds iff the maximum of <M,Z> over
   R(base) = { Z in R^{4 x N} : for every B in base and every row symmetry B',  sum_j max_y |<b'_j, z_y>| <= beta(B) }
equals beta(M).  Solved by constraint generation (floating-point LP; a tool for finding structure, not a proof by itself)."""
import json, itertools, sys, numpy as np
from scipy.optimize import linprog
cl = json.load(open("hsg/out/rays4_classes.json")); n = 4
syms = [(np.array(p), np.array(s)) for p in itertools.permutations(range(n)) for s in itertools.product((1, -1), repeat=n)]
def images(B):
    seen = {}
    for p, s in syms:
        Bp = (B[p] * s[:, None]); key = tuple(sorted(tuple(c * (1 if c[np.nonzero(c)[0][0]] > 0 else -1)) for c in Bp.T)); seen[key] = Bp
    return list(seen.values())
triv = np.array([[1], [0], [0], [0]]); chsh = np.array([[1, 1], [1, -1], [0, 0], [0, 0]])
def lpmax(M, base):
    N = M.shape[1]; cons = []; rhs = []; imgs = [(im, b) for B, b in base for im in images(B)]
    def add(Bp, b, Z):
        F = np.zeros((n, N))
        for j in range(Bp.shape[1]):
            d = Bp[:, j] @ Z; y = np.abs(d).argmax(); F[:, y] += np.sign(d[y] if d[y] != 0 else 1) * Bp[:, j]
        cons.append(F.flatten()); rhs.append(b)
    rng = np.random.default_rng(0)
    for im, b in imgs:
        for _ in range(3): add(im, b, rng.standard_normal((n, N)))
    for it in range(400):
        r = linprog(-M.flatten().astype(float), A_ub=np.array(cons), b_ub=np.array(rhs, float), bounds=[(-1, 1)] * (n * N), method="highs")
        Z = r.x.reshape(n, N); viol = 0
        for im, b in imgs:
            if sum(np.abs(im[:, j] @ Z).max() for j in range(im.shape[1])) > b + 1e-7: add(im, b, Z); viol += 1
        if viol == 0: return -r.fun
    return -r.fun
hard = list(range(14, 26)); base = [(triv, 1), (chsh, 2)]; mats = {k: np.array(cl[k]["cols"]).T for k in range(26)}
print("maximum of <M,Z> over R(base); base = CHSH + trivial + listed classes")
order = sys.argv[1:] and [int(x) for x in sys.argv[1].split(",")] or []
atoms = []
for step in range(len(hard) + 1):
    vals = {k: lpmax(mats[k], base) for k in hard if k not in atoms}
    print(f" atoms {atoms}: " + ", ".join(f"{k}:{v:.3f}/{cl[k]['beta']}" for k, v in vals.items()), flush=True)
    rest = [k for k, v in vals.items() if v > cl[k]["beta"] + 1e-6]
    if not rest: break
    nxt = next((k for k in order if k in rest), min(rest, key=lambda k: (len(cl[k]["cols"]), k))); atoms.append(nxt); base.append((mats[nxt], cl[nxt]["beta"]))
print("generating set (atoms):", atoms, "; implied:", [k for k in hard if k not in atoms])
print("irreducibility: maximum of <M,Z> over R(CHSH + trivial + the other eleven hard classes)")
for k in hard:
    v = lpmax(mats[k], [(triv, 1), (chsh, 2)] + [(mats[j], cl[j]["beta"]) for j in hard if j != k])
    print(f"  class {k}: {v:.4f} / beta {cl[k]['beta']}  ->  {'IRREDUCIBLE (not implied by the others)' if v > cl[k]['beta'] + 1e-6 else 'implied by the others'}", flush=True)
