# two-sided mutation test of mainN: claim G <= beta - off on tau in [0.5,0.999] with off = 0.9*gap (true, must be PROVED) and 1.1*gap (false, must fail)
import json, numpy as np, subprocess
from scipy.optimize import minimize
rng=np.random.default_rng(1)
cls=json.load(open("classes_indexed.json"))
for idx in (9,19,25,14):
    c=cls[idx]; M=np.array(c["cols"],float).T; beta=c["beta"]
    def G(x):
        a=x[:4]; tau=0.5+0.499*np.sin(x[4])**2
        P=np.cos(a)@M; Q=np.sin(a)@M; return -np.sqrt(tau*P**2+(1-tau)*Q**2).sum()
    best=0
    for k in range(400):
        x0=np.concatenate([np.pi*rng.integers(0,2,4)+0.05*rng.standard_normal(4),[np.pi/2+0.1*rng.standard_normal()]]) if k%2 else rng.uniform(0,2*np.pi,5)
        r=minimize(G,x0,method="BFGS",options=dict(gtol=1e-12)); best=max(best,-r.fun)
    gap=beta-best
    out=[]
    for fac in (0.9,1.1):
        res=[]
        for ch in range(8):
            r=subprocess.run(["./main_mut","class%02d.txt"%idx,str(ch),"0.5","0.999",repr(float(fac*gap))],capture_output=True,text=True)
            res.append("NOT PROVED" not in r.stdout and "PROVED" in r.stdout)
        out.append("off=%.2f*gap: charts proved %d/8"%(fac,sum(res)))
    print("class",idx,"numerical max G on region = beta - %.6e"%gap,";",out[0],";",out[1],flush=True)
