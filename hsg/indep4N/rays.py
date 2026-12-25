# Independent exact computation: rays, polytope Pi, vertices, classes (n=4 and n=3).
# Vertex enumeration: own exact (integer) double-description method; no cddlib.
import sys, json, itertools
from fractions import Fraction as F
import sympy
from math import gcd
from functools import reduce
def prim(v):
    g=reduce(gcd,[abs(x) for x in v]); return tuple(x//g for x in v)
def dd(ineqs,dim):
    """cone {x in R^dim : x>=0, <h,x> >=0 for h in ineqs}; returns extreme rays (primitive integer). exact."""
    rays=[tuple(1 if i==j else 0 for i in range(dim)) for j in range(dim)]
    cons=[tuple(1 if i==j else 0 for i in range(dim)) for j in range(dim)]  # constraints so far
    for h in ineqs:
        val=[sum(a*b for a,b in zip(h,r)) for r in rays]
        pos=[i for i,v in enumerate(val) if v>0]; neg=[i for i,v in enumerate(val) if v<0]; zer=[i for i,v in enumerate(val) if v==0]
        zs=[frozenset(k for k,c in enumerate(cons) if sum(a*b for a,b in zip(c,r))==0) for r in rays]
        new=[]
        for i in pos:
            for j in neg:
                common=zs[i]&zs[j]
                if len(common)<dim-2: continue
                # adjacency: no other ray contains common in its zero set
                if any(k!=i and k!=j and common<=zs[k] for k in range(len(rays))): continue
                r=prim([val[i]*b-val[j]*a for a,b in zip(rays[i],rays[j])])
                new.append(r)
        rays=[rays[i] for i in pos+zer]+new
        assert len(set(rays))==len(rays)
        cons.append(tuple(h))
    return rays
def run(n):
    pats=[(1,)+p for p in itertools.product([1,-1],repeat=n-1)]
    rays=set()
    for trip in itertools.combinations(pats,n-1):
        Mx=sympy.Matrix(trip)
        ns=Mx.nullspace()
        if len(ns)!=1: continue
        v=ns[0]; den=reduce(sympy.ilcm,[sympy.fraction(x)[1] for x in v]); v=[int(x*den) for x in v]
        v=list(prim(v))
        f=next(x for x in v if x!=0)
        if f<0: v=[-x for x in v]
        rays.add(tuple(v))
    rays=sorted(rays)
    for r in rays:
        orth=[p for p in pats if sum(a*b for a,b in zip(p,r))==0]
        assert sympy.Matrix(orth).rank()==n-1
    A=[[abs(sum(a*b for a,b in zip(p,r))) for r in rays] for p in pats]
    J=len(rays)
    # homogenised cone: (x0,mu) >=0, x0 - A mu >= 0
    ext=dd([[1]+[-x for x in row] for row in A],J+1)
    assert all(e[0]>0 for e in ext), "unbounded direction"
    V=[tuple(F(x,e[0]) for x in e[1:]) for e in ext]
    # exact verification that each is a vertex: feasible and active constraints have rank J
    for mu in V:
        act=[]
        for j in range(J):
            assert mu[j]>=0
            if mu[j]==0: act.append([1 if k==j else 0 for k in range(J)])
        for row in A:
            s=sum(a*m for a,m in zip(row,mu)); assert s<=1
            if s==1: act.append(row)
        assert sympy.Matrix(act).rank()==J
    return pats,rays,A,V
def canon(n,cols):
    best=None
    for perm in itertools.permutations(range(n)):
        for sg in itertools.product([1,-1],repeat=n):
            cc=[]
            for c in cols:
                d=[sg[i]*c[perm[i]] for i in range(n)]
                f=next(x for x in d if x!=0)
                if f<0: d=[-x for x in d]
                cc.append(tuple(d))
            cc=tuple(sorted(cc))
            if best is None or cc<best: best=cc
    return best
def classes(n,rays,A,V):
    cl={}
    for mu in V:
        if all(x==0 for x in mu): continue
        assert max(sum(a*m for a,m in zip(row,mu)) for row in A)==1
        den=reduce(lambda a,b:a*b//gcd(a,b),[x.denominator for x in mu]); im=[int(x*den) for x in mu]
        g=reduce(gcd,im); im=[x//g for x in im]
        cols=[[m*x for x in r] for m,r in zip(im,rays) if m]
        k=canon(n,cols); cl.setdefault(k,0); cl[k]+=1
    return cl
if __name__=="__main__":
    for n in (3,4):
        pats,rays,A,V=run(n)
        print("n",n,"patterns",len(pats),"rays",len(rays),rays)
        print(" vertices",len(V),"nonzero",sum(1 for v in V if any(v)))
        cl=classes(n,rays,A,V)
        print(" classes",len(cl))
        res=[]
        for k in sorted(cl,key=lambda k:(len(k),k)):
            beta=max(sum(abs(sum(s[i]*c[i] for i in range(n))) for c in k) for s in itertools.product([1,-1],repeat=n))
            print("  ncol",len(k),"beta",beta,"orbit-count",cl[k],"cols",k)
            res.append({"cols":k,"beta":beta,"count":cl[k]})
        json.dump(res,open("my_classes_n%d.json"%n,"w"))
