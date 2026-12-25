# floating-point falsification: (1) chart identity, (2) face-certificate chain G <= 6 - sigma (R1 - rho), (3) C1, (4) direct maximisation of G
import numpy as np, re
from scipy.optimize import minimize
rng=np.random.default_rng(777)
M=np.array([[2,1,1,0],[1,-1,-1,-1],[1,-1,-1,1],[0,-1,1,0]],float)
def G(a,s): 
    P=np.cos(a)@M; Q=np.sin(a)@M
    return np.sqrt((1-s)*P**2+s*Q**2).sum(-1)
faces=[]
for line in open("faces_gen.h"):
    mm=re.match(r"\{\{(.*?)\},\{(.*?)\},\{(.*?)\},(.*?)\},",line)
    if mm: faces.append(tuple(np.array(list(map(float,g.split(",")))) for g in mm.groups()[:3])+(float(mm.group(4)),))
assert len(faces)==50
# (1) chart
z=rng.uniform(-0.7071,0.7071,(1000,4)); eps=rng.choice([-1.,1.],(1000,4))
a=2*np.arcsin(z)+np.where(eps<0,np.pi,0)
assert np.abs(np.cos(a)-eps*(1-2*z*z)).max()<1e-13 and np.abs(np.sin(a)-eps*2*z*np.sqrt(1-z*z)).max()<1e-13
# (2) face chain
nviol=0; ntest=0; worst=-1
for pat,isI,sig,rho in faces:
    for rep in range(40):
        n=20000
        z=rng.uniform(-0.7071,0.7071,(n,4))
        scale=10.0**rng.uniform(-7,0,(n,4)) if rep%2 else 10.0**rng.uniform(-7,0,(n,1))
        pin=pat!=0
        z[:,pin]*=scale[:,pin] if rep%2 else scale
        e=np.where(pat!=0,pat,rng.choice([-1.,1.],(n,4)))
        X=e*(1-2*z*z); Y=e*2*z*np.sqrt(1-z*z)
        P=X@M; Q=Y@M
        I=isI>0
        okm=((P[:,I]*sig[I])>0).all(1)
        with np.errstate(divide='ignore',invalid='ignore'):
            R1=(np.abs(P[:,I])/2-Q[:,I]**2/(2*np.abs(P[:,I]))).sum(1)
        okm&=(R1>=rho)
        for s in [1.0,0.3,1e-2,2e-5,1e-8,10.0**rng.uniform(-12,0)]:
            g=np.sqrt((1-s)*P**2+s*Q**2).sum(1)
            exc=(g-(6-s*(R1-rho)))[okm]
            ntest+=okm.sum()
            if exc.size: worst=max(worst,exc.max()); nviol+=(exc>1e-12).sum()
print("face chain: tests",ntest,"violations(>1e-12)",nviol,"max excess",worst)
# (3) C1 pointwise
nviol=0;ntest=0;worst=-1
for rep in range(200):
    n=50000
    z=rng.uniform(-0.7071,0.7071,(n,4))*(10.0**rng.uniform(-5,0,(n,4)) if rep%2 else 1.0)
    e=rng.choice([-1.,1.],(n,4)); X=e*(1-2*z*z); Y=e*2*z*np.sqrt(1-z*z); P=X@M; Q=Y@M
    for c in range(4):
        o=[y for y in range(4) if y!=c]
        aP=np.abs(P[:,o]); R0=6-aP.sum(1); R1=(aP/2-Q[:,o]**2/(2*aP)).sum(1)
        okm=(R1>=0)&(Q[:,c]**2<=2*R1*(R0+np.sqrt(np.maximum(0,R0**2-P[:,c]**2))))
        for s in [1.0,1e-2,2e-5,1e-9]:
            g=np.sqrt((1-s)*P**2+s*Q**2).sum(1)[okm]; ntest+=okm.sum()
            if g.size: worst=max(worst,g.max()-6); nviol+=(g>6+1e-12).sum()
print("C1 pointwise: tests",ntest,"violations",nviol,"max G-6",worst)
# (4) direct maximisation
for s in [2e-5,1e-5,1e-6,1e-7]:
    best=-1
    for t in range(300):
        v=rng.choice([0,np.pi],4)
        a0=v+rng.standard_normal(4)*10.0**rng.uniform(-3,0)
        if t%3==0: a0=rng.uniform(0,2*np.pi,4)
        r=minimize(lambda a:-G(a,s),a0,method="Nelder-Mead",options=dict(xatol=1e-12,fatol=1e-15,maxiter=4000))
        best=max(best,-r.fun)
    print(f"sigma={s:g}: max G found {best:.12f}, (6-G)/sigma = {(6-best)/s:.4f}")
