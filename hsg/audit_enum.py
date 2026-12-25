# audit_enum.py -- third exact enumeration of the vertices of Pi and their classes (run from the repository or package root)
import itertools, numpy as np, json, math
from fractions import Fraction as Fr
rays=[]
for i,j in itertools.combinations(range(4),2):
    for e in (1,-1):
        v=[0]*4; v[i]=1; v[j]=e; rays.append(tuple(v))
rays+= [(1,)+s for s in itertools.product((1,-1),repeat=3)]
S=[(1,)+s for s in itertools.product((1,-1),repeat=3)]
A=np.array([[abs(sum(a*b for a,b in zip(s,r))) for r in rays] for s in S])
verts=set(); verts.add(tuple([Fr(0)]*20))
for j in range(1,9):
    cs=np.array(list(itertools.combinations(range(20),j)))
    for rs in itertools.combinations(range(8),j):
        sub=A[np.array(rs)][:,cs].transpose(1,0,2).astype(float)   # (ncs, j, j)
        det=np.linalg.det(sub); ok=np.abs(det)>0.5
        if not ok.any(): continue
        sol=np.linalg.solve(sub[ok],np.ones((ok.sum(),j,1)))[:,:,0]
        cso=cs[ok]
        good=(sol>1e-9).all(axis=1)
        for mu_s,c in zip(sol[good],cso[good]):
            mu=np.zeros(20); mu[c]=mu_s
            if (A@mu<=1+1e-9).all():
                # exact solve
                M=[[Fr(int(A[r,cc])) for cc in c]+[Fr(1)] for r in rs]
                n=j
                for col in range(n):
                    p=next(r for r in range(col,n) if M[r][col]!=0); M[col],M[p]=M[p],M[col]
                    M[col]=[x/M[col][col] for x in M[col]]
                    for r in range(n):
                        if r!=col and M[r][col]!=0: M[r]=[x-M[r][col]*y for x,y in zip(M[r],M[col])]
                ex=[Fr(0)]*20
                for i,cc in enumerate(c): ex[cc]=M[i][n]
                assert all(x>0 for x in (ex[cc] for cc in c))
                assert all(sum(int(A[s,q])*ex[q] for q in range(20))<=1 for s in range(8))
                verts.add(tuple(ex))
    print(j,len(verts),flush=True)
print('vertices',len(verts))
# classes
perms=list(itertools.permutations(range(4))); signs=list(itertools.product((1,-1),repeat=4))
def canon(mu):
    cols=[[m*x for x in rays[q]] for q,m in enumerate(mu) if m!=0]
    den=1
    for c in cols:
        for x in c: den=den*x.denominator//math.gcd(den,x.denominator)
    cols=[[int(x*den) for x in c] for c in cols]
    g=0
    for c in cols:
        for x in c: g=math.gcd(g,abs(x))
    cols=[[x//g for x in c] for c in cols]
    best=None
    for p in perms:
        for s in signs:
            cc=[]
            for c in cols:
                d=[s[i]*c[p[i]] for i in range(4)]
                f=next(x for x in d if x)
                if f<0: d=[-x for x in d]
                cc.append(tuple(d))
            cc=tuple(sorted(cc))
            if best is None or cc<best: best=cc
    return best
from collections import Counter
C=Counter(canon(v) for v in verts if any(v))
print('classes',len(C))
cl=json.load(open('hsg/out/rays4_classes.json'))
T=Counter()
for c in cl:
    mu=[Fr(0)]*20
    for col in c['cols']:
        g=0
        for x in col:g=math.gcd(g,abs(x))
        r=tuple(x//g for x in col)
        if next(x for x in r if x)<0: r=tuple(-x for x in r)
        mu[rays.index(r)]+=g
    T[canon(mu)]=c['orbit']
print('match table orbits:', dict(C)==dict(T))
