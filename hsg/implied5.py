"""implied5.py -- RECONNAISSANCE for 5 x N (floating point; sampling; not a proof).
Take sampled extreme 5 x N matrices (hsg/out/pi5_sample_seed1.json) and ask which are implied, by the elementary steps of
NOTES 13.2 (row symmetries, column merging, nonnegative combinations with additive beta), by CHSH, trivial matrices and the five
4-row atoms (classes 14,15,21,24,25 padded with a zero row).  Those that are not are candidates for new 5-row atoms; they are then
added greedily to see how many atoms the sample needs.   usage: implied5.py how_many seed"""
import json, itertools, sys, time, numpy as np
from scipy.optimize import linprog
n = 5; cl4 = json.load(open("hsg/out/rays4_classes.json")); S5 = json.load(open("hsg/out/pi5_sample_seed1.json"))
syms = [(np.array(p), np.array(s)) for p in itertools.permutations(range(n)) for s in itertools.product((1, -1), repeat=n) if s[0] == 1]
def images(B):
    seen = {}
    for p, s in syms:
        Bp = B[p] * s[:, None]; seen[tuple(sorted(tuple(c * (1 if c[np.nonzero(c)[0][0]] > 0 else -1)) for c in Bp.T))] = Bp
    return list(seen.values())
def beta(M): return max(np.abs(M.T @ np.array((1,) + s)).sum() for s in itertools.product((1, -1), repeat=n - 1))
pad = lambda B: np.vstack([B, np.zeros((1, B.shape[1]), int)])
base = [("trivial", pad(np.array([[1], [0], [0], [0]]))), ("CHSH", pad(np.array([[1, 1], [1, -1], [0, 0], [0, 0]])))] + [(f"A{k}", pad(np.array(cl4[k]["cols"]).T)) for k in (14, 15, 21, 24, 25)]
IMG = [(name, im, beta(im)) for name, B in base for im in images(B)]
print("base images:", {name: sum(1 for x in IMG if x[0] == name) for name, _ in base}, flush=True)
def lpmax(M, IMG, iters=300):
    N = M.shape[1]; cons = []; rhs = []; rng = np.random.default_rng(0)
    def add(Bp, b, Z):
        D = Bp.T @ Z; y = np.abs(D).argmax(1); e = np.sign(D[np.arange(len(y)), y]); e[e == 0] = 1
        F = np.zeros((n, N)); np.add.at(F.T, y, (Bp * e).T); cons.append(F.flatten()); rhs.append(b)
    for name, im, b in IMG[::max(1, len(IMG) // 400)]: add(im, b, rng.standard_normal((n, N)))
    for it in range(iters):
        r = linprog(-M.flatten().astype(float), A_ub=np.array(cons), b_ub=np.array(rhs, float), bounds=[(-1, 1)] * (n * N), method="highs")
        Z = r.x.reshape(n, N); viol = [(np.abs(im.T @ Z).max(1).sum() - b, i) for i, (name, im, b) in enumerate(IMG)]
        viol = sorted([v for v in viol if v[0] > 1e-7], reverse=True)[:60]
        if not viol: return -r.fun
        for _, i in viol: add(IMG[i][1], IMG[i][2], Z)
    return -r.fun
rng = np.random.default_rng(int(sys.argv[2])); idx = rng.choice(len(S5), size=min(int(sys.argv[1]), len(S5)), replace=False); t0 = time.time(); res = []
for c, i in enumerate(idx):
    M = np.array(S5[i]["cols"]).T; b = beta(M); v = lpmax(M, IMG); res.append((int(i), M.shape[1], int(b), float(v)))
    if (c + 1) % 20 == 0: print(f"  tested {c+1}: not implied so far {sum(1 for r in res if r[3] > r[2] + 1e-6)}  [{time.time()-t0:.0f}s]", flush=True)
not_imp = [r for r in res if r[3] > r[2] + 1e-6]
print(f"sampled classes tested {len(res)}; implied by CHSH + the five 4-row atoms: {len(res) - len(not_imp)}; NOT implied: {len(not_imp)}")
print("ratio (LP value / beta) of the non-implied ones: max %.4f, median %.4f" % (max(r[3] / r[2] for r in not_imp), np.median([r[3] / r[2] for r in not_imp])) if not_imp else "")
json.dump(dict(tested=res), open(f"hsg/out/implied5_seed{sys.argv[2]}.json", "w"))
# greedy: add non-implied matrices as hypothetical atoms (fewest columns first) and see how many are needed for this sample
atoms = []; todo = sorted(not_imp, key=lambda r: (r[1], r[0]))
while todo:
    i = todo[0][0]; M = np.array(S5[i]["cols"]).T; atoms.append(i); IMG += [(f"S{i}", im, beta(im)) for im in images(M)]
    todo = [r for r in todo[1:] if lpmax(np.array(S5[r[0]]["cols"]).T, IMG) > r[2] + 1e-6]
    print(f"  hypothetical atom added: sample {i} ({M.shape[1]} columns, beta {beta(M)}); still not implied: {len(todo)}  [{time.time()-t0:.0f}s]", flush=True)
print("hypothetical 5-row atoms needed for this sample:", len(atoms))
for i in atoms: print("   ", S5[i]["cols"])
