# floating-point attack on every model inequality MI(rho) proved by modelprove (all levels): sup_{z,sigma} 2(sum sqrt(P^2+sigma Q^2) - g.t)/sigma vs rho
import re, numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(7)
seen={}
for l in open("models_out.txt"):
    m=re.search(r"MODEL level (\d) g=\(([-\d,]+)\) cols=((?:\([-\d,]+\))+) : PROVED rho <= ([\d.]+) \(float estimate ([\d.]+)",l)
    if m:
        g=tuple(map(int,m.group(2).split(","))); cols=tuple(tuple(map(int,c.split(","))) for c in re.findall(r"\(([-\d,]+)\)",m.group(3)))
        seen[(g,cols)]=(float(m.group(4)),float(m.group(5)))
print("distinct models incl. sub-models:",len(seen))
worst=-9; n=0
for (g,cols),(rho,est) in seen.items():
    g=np.array(g,float); C=np.array(cols,float)
    def F(z,sig):
        t=z*z; P=t@C.T; Q=z@C.T
        return 2*(np.sqrt(P**2+sig[...,None]*Q**2).sum(-1)-t@g)/sig
    best=-9
    for _ in range(6):
        z=rng.standard_normal((200000,len(g)))*10.0**rng.uniform(-3,0,(200000,len(g))); sig=10.0**rng.uniform(-8,3,200000)
        v=F(z,sig); i=np.argmax(v); best=max(best,v[i]); n+=200000
        for j in np.argsort(v)[-3:]:
            r=minimize(lambda x:-F(x[:-1],np.array(np.exp(x[-1]))),np.concatenate([z[j],[np.log(sig[j])]]),method="Nelder-Mead",options=dict(maxiter=4000,xatol=1e-10,fatol=1e-12))
            best=max(best,-r.fun)
    worst=max(worst,best-rho)
    print("g",tuple(g.astype(int)),"cols",cols,"proved rho %.5f  prover est %.5f  attack sup %.5f  margin %.5f"%(rho,est,best,rho-best), "VIOLATION" if best>rho else "")
print("samples",n,"max(attack sup - rho) =",worst)
