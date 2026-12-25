# cross-check of my exact double-description vertex list against (floating-point) cddlib
import rays, cdd
from fractions import Fraction as F
for n in (3,4):
    pats,rs,A,V=rays.run(n); J=len(rs)
    rows=[[1.0]+[-float(x) for x in row] for row in A]+[[0.0]+[1.0 if k==j else 0.0 for k in range(J)] for j in range(J)]
    g=cdd.copy_generators(cdd.polyhedron_from_matrix(cdd.matrix_from_array(rows,rep_type=cdd.RepType.INEQUALITY)))
    Vc=set(tuple(F(x).limit_denominator(1000) for x in r[1:]) for r in g.array if r[0]==1)
    print("n",n,"my exact DD vertices",len(V),"cddlib(float, rationalised) vertices",len(Vc),"same set:",set(V)==Vc, "max denominator",max(x.denominator for v in V for x in v))
