import json, itertools
from fractions import Fraction as F
import rays, numpy as np
from scipy.optimize import linprog
mine=json.load(open("my_classes_n4.json"))
auth=json.load(open("../out/rays4_classes.json"))
ka={rays.canon(4,c["cols"]):(c["beta"],c["orbit"]) for c in auth}
km={tuple(map(tuple,c["cols"])):(c["beta"],c["count"]) for c in mine}
print("author classes",len(auth),"mine",len(mine),"identical sets (cols,beta,orbit):",ka==km, "sum orbits",sum(v[1] for v in km.values()))
# order index mapping: author's index for each of my classes
order=[rays.canon(4,c["cols"]) for c in auth]
json.dump([{"idx":i,"cols":auth[i]["cols"],"beta":auth[i]["beta"]} for i in range(len(auth))],open("classes_indexed.json","w"))
# --- classes with <=3 columns: exact decomposition into trivial + CHSH normals with additive beta
def decomp(cols,beta):
    n=4; N=len(cols); M=np.array(cols).T  # 4 x N
    gens=[]  # (matrix, beta)
    for x in range(n):
        for y in range(N):
            for s in (1,-1):
                E=np.zeros((n,N),int); E[x,y]=s; gens.append((E,1))
    for x1,x2 in itertools.combinations(range(n),2):
        for y1,y2 in itertools.combinations(range(N),2):
            for sg in itertools.product([1,-1],repeat=4):
                if sg[0]*sg[1]*sg[2]*sg[3]!=-1: continue
                E=np.zeros((n,N),int); E[x1,y1]=sg[0];E[x1,y2]=sg[1];E[x2,y1]=sg[2];E[x2,y2]=sg[3]; gens.append((E,2))
    Aeq=np.array([g[0].ravel() for g in gens]).T; c=np.array([g[1] for g in gens])
    r=linprog(c,A_eq=Aeq,b_eq=M.ravel(),bounds=(0,None),method="highs-ds")
    lam=[F(float(v)).limit_denominator(64) for v in r.x]
    S=sum((l*g[0].astype(object) for l,g in zip(lam,gens) if l), np.zeros((n,N),dtype=object))
    ok=(S==M).all() and sum(l*g[1] for l,g in zip(lam,gens))==beta and all(l>=0 for l in lam)
    return ok,[(str(l),g[0].tolist()) for l,g in zip(lam,gens) if l]
for i,c in enumerate(auth):
    if len(c["cols"])<=3:
        ok,d=decomp(c["cols"],c["beta"])
        print("class",i,"cols",c["cols"],"beta",c["beta"],"exact additive decomposition into trivial/CHSH:",ok, "terms",len(d))
        for t in d: print("    ",t)
