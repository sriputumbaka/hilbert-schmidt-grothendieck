import itertools, numpy as np, sympy as sp
G1=np.array([[-2,2,1,1],[1,2,-2,-1],[1,1,2,-2],[2,1,1,2]])
G2=np.array([[2,1,1,0],[1,-1,-1,-1],[1,-1,-1,1],[0,-1,1,0]])
S=[np.array(s) for s in itertools.product([1,-1],repeat=4)]
for name,M in (("GisinI",G1),("GisinII",G2)):
    vals=[(int(s@M@t),np.outer(s,t).flatten()) for s in S for t in S]
    b=max(v for v,_ in vals); T=[list(map(int,x)) for v,x in vals if v==b]
    A=sp.Matrix([[1]+r for r in T])   # affine rank
    print(name,"beta",b,"tight",len(T),"affine rank",A.rank(),"(facet iff 16)")
