# exact enumeration of tight faces for a 4xN integer matrix; emits face data + list of models
import json, itertools, sys
from fractions import Fraction as F
n=4
def analyse(cols):
    N=len(cols); M=[[cols[y][x] for y in range(N)] for x in range(n)]
    def P(X): return [sum(M[x][y]*X[x] for x in range(n)) for y in range(N)]
    def Nf(X): return sum(abs(p) for p in P(X))
    cube=list(itertools.product([1,-1],repeat=n))
    beta=max(Nf(v) for v in cube)
    faces=[]
    for pat in itertools.product([1,-1,0],repeat=n):
        verts=[v for v in cube if all(p==0 or p==vv for p,vv in zip(pat,v))]
        if not(all(Nf(v)==beta for v in verts) and Nf(pat)==beta): continue
        T=[x for x in range(n) if pat[x]!=0]; Fr=[x for x in range(n) if pat[x]==0]
        Pc=P(pat)
        II=[y for y in range(N) if all(P(v)[y]==0 for v in verts)]
        I=[y for y in range(N) if y not in II]
        sig={}
        for y in I:
            assert Pc[y]!=0
            sig[y]=1 if Pc[y]>0 else -1
            assert all(P(v)[y]*sig[y]>=0 for v in verts)
        for y in II:
            assert all(M[x][y]==0 for x in Fr) and sum(M[x][y]*pat[x] for x in T)==0
        gam={x:pat[x]*sum(sig[y]*M[x][y] for y in I) for x in T}
        for x in Fr: assert sum(sig[y]*M[x][y] for y in I)==0
        assert sum(gam.values())==beta
        mc=[[M[x][y]*pat[x] for x in T] for y in II]   # type-II columns on T
        for i,x in enumerate(T): assert gam[x]>=sum(abs(c[i]) for c in mc)
        faces.append(dict(pat=pat,T=T,II=II,sig=sig,gam=gam,mc=mc))
    return M,beta,faces
def model_of(face):
    """reduced model: coords in support of II columns; canonical key"""
    T=face["T"]; mc=face["mc"]; g=[face["gam"][x] for x in T]
    supp=[i for i in range(len(T)) if any(c[i]!=0 for c in mc)]
    if not mc: return None
    best=None
    for perm in itertools.permutations(supp):
        cc=[]
        for c in mc:
            d=[c[i] for i in perm]
            f=next(x for x in d if x!=0)
            if f<0: d=[-x for x in d]
            cc.append(tuple(d))
        key=(tuple(g[i] for i in perm),tuple(sorted(cc)))
        if best is None or key<best: best=key
    return best
if __name__=="__main__":
    cls=json.load(open("classes_indexed.json"))
    allmodels={}
    for c in cls:
        if len(c["cols"])<4: continue
        M,beta,faces=analyse(c["cols"]); assert beta==c["beta"]
        bydim={}
        for f in faces: bydim[f["pat"].count(0)]=bydim.get(f["pat"].count(0),0)+1
        ms={}
        for f in faces:
            k=model_of(f)
            if k: ms[k]=ms.get(k,0)+1; allmodels.setdefault(k,[]).append(c["idx"])
        print("class",c["idx"],"N",len(c["cols"]),"beta",beta,"tight faces",len(faces),"by dim",sorted(bydim.items()),"max #II",max(len(f["II"]) for f in faces),"models",len(ms))
    print("distinct models over all classes:",len(allmodels))
    for k in sorted(allmodels,key=lambda k:(len(k[1]),len(k[0]),k)): print("  gamma",k[0],"cols",k[1],"classes",sorted(set(allmodels[k])))
