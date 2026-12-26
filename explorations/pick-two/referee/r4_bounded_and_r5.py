"""(a) R4 with bounded maximum valence: greedy boarding slots. F=Z^4. Bundle j has spacing l_j and needs one boarding
and one leaving slot per worldline per ~l_j of proper time; each slot takes an unused F point (proper time>=1, close by).
Counting: slots of bundles i<=j in a 4-ball of radius rho number at most C*sum_i(rho/l_i+1)^4, against ~rho^4 F points.
We run it in a 4D box and record the furthest F point needed. (b) R5: ball bound against the sphere bound."""
import numpy as np
rng=np.random.default_rng(5); X=60
used={}; far=0; cnt=0; nl=0
for j in range(14):
    l=6*1.35**j; h=min(1.8,.3*j); n=rng.normal(size=3); n/=np.linalg.norm(n)
    u=np.r_[np.cosh(h),np.sinh(h)*n]; v=u[1:]/u[0]; off=rng.random(3)*l; m=int(2*X/l)+3
    G=np.stack(np.meshgrid(*[np.arange(-m,m+1)]*3),-1).reshape(-1,3)*l+off
    for x0 in G:
        t=np.arange(0,X,1/8.); inside=(np.abs(x0+np.outer(t,v))<X/2).all(1)
        if not inside.any(): continue
        nl+=1
        for k in range(int(np.ceil(t[inside][0]/u[0])),int(t[inside][-1]/u[0]),max(1,int(l//2))):
            p=np.r_[0,x0]+k*u
            for sg in (-1,1):
                best=None
                for R in range(2,12):
                    g=np.arange(-R,R+1); Q=np.stack(np.meshgrid(np.arange(1,R+1)*sg,g,g,g,indexing='ij'),-1).reshape(-1,4)+np.round(p).astype(int)
                    d=Q-p; ok=(d[:,0]*sg>0)&(d[:,0]**2-(d[:,1:]**2).sum(1)>=1)
                    for q in Q[ok][np.argsort((d[ok]**2).sum(1))]:
                        if tuple(q) not in used: best=q;break
                    if best is not None: break
                used[tuple(best)]=j; cnt+=1; far=max(far,np.linalg.norm(best-p))
print("worldlines",nl,"slots",cnt,"distinct F points used",len(used),"of",X**4,"; furthest boarding link (Euclidean) %.2f"%far)
from math import sinh,sqrt,cosh,acosh
V=lambda r:sinh(2*r)-2*r
for d,h in ((.1,4),(.5,4),(1,4),(2,6)):
    # largest cap of S_h within d of any y, by brute force
    s=np.linspace(max(h-d,1e-3),h+d,200001); c=(cosh(h)*np.cosh(s)-cosh(d))/(sinh(h)*np.sinh(s)); fr=(1-c.min())/2
    print("R5 d=%.1f h=%.1f claimed bound %.4g, sphere bound %.4g (formula %.4g)"%(d,h,V(h)/V(d),1/fr,2/(1-sqrt(1-(sinh(d)/sinh(h))**2))))
