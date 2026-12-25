"""rays_n.py -- number of rays of the sign-pattern arrangement in R^n (the finite set of column directions that controls n x N).
Exact integer arithmetic (fraction-free null space via sympy)."""
import itertools, sys, sympy as sp
from math import gcd
n = int(sys.argv[1]); pats = [(1,) + p for p in itertools.product((1, -1), repeat=n - 1)]; rays = set()
for sub in itertools.combinations(pats, n - 1):
    A = sp.Matrix(sub); ns = A.nullspace()
    if len(ns) != 1: continue
    v = ns[0]; den = sp.ilcm(*[sp.Rational(x).q for x in v]); v = [int(x * den) for x in v]; g = 0
    for x in v: g = gcd(g, abs(x))
    v = [x // g for x in v]
    if next(x for x in v if x) < 0: v = [-x for x in v]
    rays.add(tuple(v))
types = {}
for r in rays: k = tuple(sorted(abs(x) for x in r)); types[k] = types.get(k, 0) + 1
print(f"n={n}: sign patterns (up to sign) {len(pats)}, rays (up to sign) {len(rays)}; by sorted absolute values: {types}")
