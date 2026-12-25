# floating-point falsification of the model inequalities with the proved constants
import numpy as np
rng=np.random.default_rng(12345)
models={
 "M1":(np.array([3.,3.]),[np.array([-1.,1.])],0.375),
 "M2":(np.array([3.,1,1,1]),[np.array([1.,1,-1,-1])],2.0625),
 "M3":(np.array([2.,2,2]),[np.array([2.,-1,-1]),np.array([0.,1,-1])],2.375),
 "M4":(np.array([1.,2,2,1]),[np.array([1.,-1,-1,1]),np.array([0.,-1,1,0])],2.375),
}
for name,(g,cols,rho) in models.items():
    worst=-np.inf; worstrho=0; viol=0; total=0
    for rep in range(60):
        n=500000; d=len(g)
        z=rng.standard_normal((n,d))*10.0**rng.uniform(-6,0,(n,d))
        if rep%3==1: z=rng.standard_normal((n,d))
        if rep%3==2:
            z=rng.standard_normal((n,d)); z[rng.random((n,d))<0.3]*=1e-4
        z/=np.abs(z).max(axis=1,keepdims=True)
        sig=10.0**rng.uniform(-12,6,n)
        if rep%2: sig=10.0**rng.uniform(-3,2,n)
        u=z*z
        lhs=sum(np.sqrt((u@m)**2+sig*(z@m)**2) for m in cols)
        a=u@g
        rhs=a+sig*rho/2
        rel=(lhs-rhs)/rhs
        viol+=int((rel>1e-13).sum()); total+=n
        worst=max(worst,rel.max())
        worstrho=max(worstrho,(2*(lhs-a)/sig)[sig>1e-6].max())
    print(f"{name}: samples {total}, violations(rel>1e-13) {viol}, max (lhs-rhs)/rhs {worst:.3e}, max sampled 2(lhs-a)/sigma {worstrho:.5f} (rho proved {rho})")
