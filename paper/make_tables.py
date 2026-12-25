"""make_tables.py -- generate the three LaTeX tables of the manuscript from the recorded outputs, and re-verify Table 2 exactly.
Run from the repository root:  .venv/bin/python paper/make_tables.py"""
import json, re, ast, itertools, numpy as np
from fractions import Fraction
cl = json.load(open("hsg/out/rays4_classes.json"))
def beta(M): return max(int(abs(M.T @ np.array(s)).sum()) for s in itertools.product((1, -1), repeat=M.shape[0]))
vec = lambda v: "(" + ",".join(str(x) for x in v) + ")"
# ---- Table 1
L = [r"\begin{table}[ht]\footnotesize\centering", r"\caption{The $26$ classes of extreme $4\times N$ matrices (Proposition~\ref{prop:26}). Columns are listed as vectors of $\R^4$; ``orbit'' is the number of vertices of $\Pi$ in the class.}\label{tab:classes}",
     r"\begin{tabular}{rrrr>{\raggedright\arraybackslash}p{0.68\textwidth}}\toprule class & cols & $\beta$ & orbit & columns\\\midrule"]
tot = 0
for k, c in enumerate(cl):
    M = np.array(c["cols"]).T; assert beta(M) == c["beta"]; tot += c["orbit"]
    L.append(f"{k} & {len(c['cols'])} & {c['beta']} & {c['orbit']} & {', '.join('$'+vec(v)+'$' for v in c['cols'])}\\\\")
assert tot == 987
L += [r"\bottomrule\end{tabular}\end{table}"]; open("paper/tables_classes.tex", "w").write("\n".join(L) + "\n")
# ---- Table 2 (decompositions; parsed from the independent verifier's output and re-verified here exactly)
dj = json.load(open("hsg/out/chsh_decomp.json")); dec = {int(k): dict(cols=cl[int(k)]["cols"], beta=cl[int(k)]["beta"], terms=[(Fraction(l), np.array(F)) for l, F in v]) for k, v in dj.items()}
def kind(F):
    nz = np.argwhere(F != 0)
    if len(nz) == 1 and abs(F[tuple(nz[0])]) == 1: return 1
    rows = sorted(set(nz[:, 0])); cols = sorted(set(nz[:, 1]))
    if len(nz) == 4 and len(rows) == 2 and len(cols) == 2 and all(abs(F[r, c]) == 1 for r in rows for c in cols) and np.prod([F[r, c] for r in rows for c in cols]) == -1: return 2
    raise AssertionError("term is neither trivial nor CHSH")
L = [r"\begin{table}[ht]\footnotesize\centering", r"\caption{Decompositions of representatives of the classes $0$--$13$ into trivial and CHSH matrices with additive $\beta$ (Proposition~\ref{prop:small}). Each term is written as $\lambda\times$ a $4\times N$ matrix, rows separated by semicolons.}\label{tab:decomp}",
     r"\begin{tabular}{rr>{\raggedright\arraybackslash}p{0.8\textwidth}}\toprule class & $\beta$ & $M=\sum_k\lambda_kF_k$\\\midrule"]
for k in range(14):
    d = dec[k]; M = np.array(d["cols"]).T; assert sorted(map(tuple, d["cols"])) == sorted(map(tuple, cl[k]["cols"])) and beta(M) == d["beta"] == cl[k]["beta"]
    S = sum(lam * F.astype(object) for lam, F in d["terms"]); assert (np.array(S, dtype=object) == M).all(), k
    assert sum(lam * kind(F) for lam, F in d["terms"]) == d["beta"] and all(beta(F) == kind(F) for _, F in d["terms"])
    terms = " + ".join((("" if lam == 1 else (str(lam.numerator) if lam.denominator == 1 else f"\\tfrac{{{lam.numerator}}}{{{lam.denominator}}}")) + "[" + ";\\,".join("\\ ".join("{" + str(int(v)) + "}" for v in row) for row in F) + "]") for lam, F in d["terms"])
    L.append(f"{k} & {d['beta']} & ${terms}$\\\\")
L += [r"\bottomrule\end{tabular}\end{table}"]; open("paper/tables_decomp.tex", "w").write("\n".join(L) + "\n")
print("Table 2 re-verified exactly: 14 decompositions, all terms trivial/CHSH, sums and betas match")
# ---- Table 3 (runs)
def grab(path, pat):
    try: m = re.findall(pat, open(path).read())
    except FileNotFoundError: return None
    return int(m[-1]) if m else None
p3m = {int(a): int(b) for a, b in re.findall(r"class (\d+) tau.*?PROVED\s+charts \d+ boxes (\d+)", open("hsg/indep4N/main_summary_0.999.txt").read())}
p3t = {int(a): int(b) for a, b in re.findall(r"class (\d+) sigma1=2e-3 : PROVED\s+charts \d+ boxes (\d+)", open("hsg/indep4N/thin_summary_2e-3.txt").read())}
L = [r"\begin{table}[ht]\footnotesize\centering", r"\caption{Numbers of boxes examined in the proofs of Propositions~\ref{prop:main} ($\tfrac12\le\tau\le0.999$) and~\ref{prop:thin} ($0\le\sigma\le0.002$) for the classes $14$--$25$, by program. All runs ended with every box certified.}\label{tab:runs}",
     r"\begin{tabular}{rrrrrrrr}\toprule & & & \multicolumn{3}{c}{main region} & \multicolumn{2}{c}{thin region}\\\cmidrule(lr){4-6}\cmidrule(lr){7-8} class & cols & $\beta$ & (P1) & (P2) & (P3) & (P1) & (P3)\\\midrule"]
fmt = lambda v: "--" if v is None else f"{v:,}".replace(",", "{,}")
for k in range(14, 26):
    a = grab(f"hsg/out/4N/class{k:02d}_main_1e-3.txt", r"PROVED.*?boxes examined (\d+)"); b = grab(f"hsg/out/4N/class{k:02d}_verifymain_1e-3.txt", r"PROVED.*?boxes (\d+)")
    t = grab(f"hsg/out/4N/class{k:02d}_lemma_2e-3.txt", r"PROVED.*?boxes examined (\d+)")
    assert None not in (a, b, t, p3m.get(k), p3t.get(k)), (k, a, b, t)
    L.append(f"{k} & {len(cl[k]['cols'])} & {cl[k]['beta']} & {fmt(a)} & {fmt(b)} & {fmt(p3m[k])} & {fmt(t)} & {fmt(p3t[k])}\\\\")
L += [r"\bottomrule\end{tabular}\end{table}"]; open("paper/tables_runs.tex", "w").write("\n".join(L) + "\n"); print("tables written")
