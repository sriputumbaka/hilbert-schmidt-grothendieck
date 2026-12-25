# floating-point falsification attempts on all 26 matrices (NOT part of any proof)
import json, numpy as np, itertools, sys, time
from scipy.optimize import minimize
rng=np.random.default_rng(20261225)
cls=json.load(open("classes_indexed.json"))
def G(a,tau,M):  # a: (...,4), tau: (...)
    P=np.cos(a)@M; Q=np.sin(a)@M
    return np.sqrt(tau[...,None]*P**2+(1-tau[...,None])*Q**2).sum(-1)
tot={"random":0,"thin":0,"opt":0,"direct":0}
for c in cls:
    M=np.array(c["cols"],float).T; beta=c["beta"]; t0=time.time()
    worst={}
    # 1. uniform random
    w=-9
    for _ in range(4):
        a=rng.uniform(0,2*np.pi,(500000,4)); tau=rng.uniform(0,1,500000); w=max(w,(G(a,tau,M)-beta).max()); tot["random"]+=500000
    worst["random"]=w
    # 2. thin: sigma tiny, angles near sign vertices at matching multi-scales
    w=-9
    for _ in range(4):
        n=500000; sig=10.0**(-rng.uniform(1,12,n)); base=np.pi*rng.integers(0,2,(n,4))
        sc=np.sqrt(sig)[:,None]*10.0**rng.uniform(-2,2,(n,4))
        free=rng.random((n,4))<0.25
        a=base+sc*rng.standard_normal((n,4)); a=np.where(free,rng.uniform(0,2*np.pi,(n,4)),a)
        w=max(w,(G(a,1-sig,M)-beta).max()); tot["thin"]+=n
    worst["thin"]=w
    # 3. optimisation, two parametrisations (tau = sin^2 phi ; sigma = exp(-s^2) scaled angles)
    w=-9
    def f1(x): return -G(x[:4],np.sin(x[4])**2,M)
    def f2(x):
        sig=np.exp(-x[4]**2-1); return -G(base0+np.sqrt(sig)*x[:4],np.array(1-sig),M)
    for k in range(150):
        x0=np.concatenate([rng.uniform(0,2*np.pi,4),rng.uniform(0,np.pi,1)])
        r=minimize(f1,x0,method="BFGS" if k%2 else "Nelder-Mead",options=dict(maxiter=2000)); w=max(w,-r.fun-beta)
        base0=np.pi*rng.integers(0,2,4)+np.where(rng.random(4)<0.25,rng.uniform(0,2*np.pi,4),0)
        x0=np.concatenate([rng.standard_normal(4)*10.0**rng.uniform(-1,1.5,4),rng.uniform(0,5,1)])
        r=minimize(f2,x0,method="Nelder-Mead",options=dict(maxiter=3000,xatol=1e-12,fatol=1e-15)); w=max(w,-r.fun-beta); tot["opt"]+=2
    worst["opt"]=w
    # 4. direct: random unit vectors in dimensions 2..5 for both parties, ||sum M u v^T||_F - beta
    w=-9
    for d in (2,3,4,5):
        n=100000; U=rng.standard_normal((n,4,d)); U/=np.linalg.norm(U,axis=-1,keepdims=True)
        V=rng.standard_normal((n,M.shape[1],d)); V/=np.linalg.norm(V,axis=-1,keepdims=True)
        T=np.einsum('xy,nxi,nyj->nij',M,U,V); w=max(w,(np.sqrt((T**2).sum((1,2)))-beta).max()); tot["direct"]+=n
    worst["direct"]=w
    print("class %2d N=%d beta=%2d  max(G-beta): random %.3e thin %.3e optimised %.3e direct(any dim) %.3e  [%.0fs]"%(c["idx"],M.shape[1],beta,worst["random"],worst["thin"],worst["opt"],worst["direct"],time.time()-t0),flush=True)
print("totals",tot)
