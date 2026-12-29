"""Spin-1/2 toy in D=2. psi=(R,L). Free hop = slash-derivative of the averaged scalar hop (1/2)(1-exp(-rho u v)):
   R->R weight  sqrt2 d/dv = (rho u/sqrt2) e^{-rho u v},   L->L weight (rho v/sqrt2) e^{-rho u v}
(bounded by the size of the interval, boost covariant; the average of each is the right null delta function).
Mass: at each sprinkled point the wave swaps R<->L with factor -i m/rho. Source: an R-mover at 0. Look at the point (T,0).
Renewal prediction for the mean square: s = m/sqrt2 per unit proper time at every density (rho>>m^2)."""
import numpy as np
rng=np.random.default_rng(11)
m=1.
def run(T,rho):
    L=T/np.sqrt(2); N=rng.poisson(rho*L*L)
    u=rng.random(N)*L; v=rng.random(N)*L; o=np.argsort(u+v); u=np.r_[0,u[o],L]; v=np.r_[0,v[o],L]
    du=u[None]-u[:,None]; dv=v[None]-v[:,None]; C=(du>0)&(dv>0)          # C[y,x]
    e=np.where(C,np.exp(-rho*np.clip(du*dv,0,700/rho)),0)*rho/np.sqrt(2)
    A=e*np.clip(du,0,None); B=e*np.clip(dv,0,None)
    n=N+2; R=np.zeros(n,complex); Lf=np.zeros(n,complex); R[0]=0
    k=-1j*m/rho
    # field R(x) = A[0,x]*1 + k sum_z A[z,x] Lf(z);  Lf(x) = k sum_z B[z,x] R(z)
    for x in range(1,n):
        R[x]=A[0,x]+k*(A[1:x,x]@Lf[1:x]); Lf[x]=k*(B[1:x,x]@R[1:x])
    return R[-1],Lf[-1]
print(" rho  T  webs |  |psi|: rms     median | average field is of size m/sqrt2*|J|")
for rho in (2,6,18):
    rows=[]
    for T in (4,8,12,16,20):
        if rho*T*T/2>3700: continue
        n=int(min(1500,3e8/(rho*T*T/2)**2)); n=max(n,40)
        f=np.array([run(T,rho) for _ in range(n)]); a=np.sqrt((abs(f)**2).sum(1))
        r=np.sqrt((a**2).mean()); rows.append((T,r,np.median(a)))
        print(f"{rho:4d} {T:3d} {n:5d} | {r:10.4g} {np.median(a):10.4g} | mean R {abs(f[:,0].mean()):.3g} mean L {abs(f[:,1].mean()):.3g}",flush=True)
    q=np.array(rows); g=np.polyfit(q[1:,0],np.log(q[1:,1]),1)[0]; g2=np.polyfit(q[1:,0],np.log(q[1:,2]),1)[0]
    print(f"   fitted rate per unit time from T=8: rms {g:.3f}, median {g2:.3f}; theory rms {m/8**.5:.3f}")
