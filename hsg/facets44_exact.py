"""Exact (rational, cddlib) facet enumeration of the 4x4 local correlation polytope conv{s t^T},
then classification under row/column permutations, sign flips and transpose.
Independent of facets44.py (sampling).  Usage: facets44_exact.py enum | classify"""
import itertools, numpy as np, json, sys, time
from fractions import Fraction
n=4; RAW="hsg/out/facets44_exact_raw.json"
V=np.array([np.outer(s,t).flatten() for s in itertools.product([1,-1],repeat=n) if s[0]==1
            for t in itertools.product([1,-1],repeat=n)])
if sys.argv[1]=="enum":
    import cdd
    t0=time.time()
    mat=cdd.matrix_from_array([[1]+[Fraction(int(x)) for x in v] for v in V],rep_type=cdd.RepType.GENERATOR)
    H=cdd.copy_inequalities(cdd.polyhedron_from_matrix(mat))
    out=[]
    for r in H.array:
        r=[Fraction(x) for x in r]; den=int(np.lcm.reduce([x.denominator for x in r]))
        ri=[int(x*den) for x in r]; g=int(np.gcd.reduce(np.abs(ri[1:]))); assert ri[0]%g==0
        out.append([x//g for x in ri])
    json.dump(dict(lin=sorted(H.lin_set),rows=out),open(RAW,"w"))
    print("vertices",len(V),"inequalities",len(out),"equalities",len(H.lin_set),"seconds",round(time.time()-t0,1))
else:
    d=json.load(open(RAW)); assert not d["lin"]
    perms=[list(p) for p in itertools.permutations(range(n))]
    sg=np.array(list(itertools.product([1,-1],repeat=n)))
    w=3**np.arange(15,-1,-1,dtype=object)
    def canon(M):
        best=None
        for T in (M,M.T):
            A=np.stack([T[p][:,q] for p in perms for q in perms])          # 576 x 4 x 4
            A=(A[:,None,:,:]*sg[None,:,:,None]).reshape(-1,n,n)            # row signs
            first=np.take_along_axis(A,(A!=0).argmax(axis=1)[:,None,:],axis=1)[:,0,:]
            A=A*np.where(first<0,-1,1)[:,None,:]                            # column signs: first nonzero positive
            F=A.reshape(-1,16); k=np.lexsort(F.T[::-1])[-1]; c=tuple(int(x) for x in F[k])
            if best is None or c>best: best=c
        return best
    classes={}
    for r in d["rows"]:
        a=-np.array(r[1:]).reshape(n,n); k=(r[0],canon(a)); classes[k]=classes.get(k,0)+1
    res=[]
    for (b,c),cnt in sorted(classes.items()):
        M=np.array(c).reshape(n,n); tight=2*int(((V@M.flatten())==b).sum())
        print("beta",b,"facets in class",cnt,"tight (s,t) pairs",tight); print(M); res.append(dict(beta=b,count=cnt,tight=tight,M=M.tolist()))
    print("total facets",len(d["rows"]),"classes",len(res)); json.dump(res,open("hsg/out/facets44_exact.json","w"))
