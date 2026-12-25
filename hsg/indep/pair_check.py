# float check: pair models, sup_z min_k [rho_other(k) + pair term], pair term = 1/k only  vs  min(1/k, exact)
import numpy as np
rng=np.random.default_rng(5)
def run(g,m,pm,ij,ks,exact):
    n=400000; d=len(g); z=rng.standard_normal((n,d)); z[rng.random((n,d))<0.25]*=10.0**rng.uniform(-4,0,(n,d))[rng.random((n,d))<0.25].mean() if False else 1
    z[rng.random((n,d))<0.2]=0; z=z[np.abs(z).max(1)>0]; z/=np.abs(z).max(1,keepdims=True); u=z*z
    best=np.full(len(z),np.inf)
    for k in ks:
        gp=np.zeros(d); gp[list(ij)]=k; go=g-gp
        a=u@go; P=u@m; Q=z@m; adm=(a-P>=0)&(a+P>=0)
        with np.errstate(all='ignore'):
            ro=np.where(Q==0,0,Q*Q/(a+np.sqrt(np.maximum(0,(a-P)*(a+P)))))
            ap=u@gp; Pp=u@pm; Qp=z@pm
            rp=np.where(Qp==0,0,Qp*Qp/(ap+np.sqrt(np.maximum(0,(ap-Pp)*(ap+Pp)))))
        rp=np.minimum(rp,1/k) if exact else np.full(len(z),1/k)
        t=np.where(adm,ro+rp,np.inf); best=np.minimum(best,t)
    return best.max()
ks=1+np.arange(33)/16
for name,g,m,pm,ij in [("M3",np.array([2.,2,2]),np.array([2.,-1,-1]),np.array([0.,1,-1]),(1,2)),("M4",np.array([1.,2,2,1]),np.array([1.,-1,-1,1]),np.array([0.,-1,1,0]),(1,2))]:
    print(name,"sup with 1/k only:",max(run(g,m,pm,ij,ks,False) for _ in range(5)),"  with min(1/k,exact):",max(run(g,m,pm,ij,ks,True) for _ in range(5)))
