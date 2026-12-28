# Theorem 6 on its own background: independent labels m^2 +- Delta. Compare M_Delta with the mean squares.
import numpy as np, subprocess, mpmath as mp
from scipy.special import j0
def Mexact(t,D2,rho,m2):
    mp.mp.dps=60; K=200; F=[mp.mpf(-m2/2)**k*mp.binomial(2*k,k)/4 for k in range(K)]; M=[mp.mpf(0)]*K
    for k in range(K): M[k]=F[k]+mp.mpf(D2)/rho*sum(F[i]*M[k-1-i] for i in range(k))
    V=mp.mpf(t)**2/2; return float(sum(M[k]*V**k/mp.factorial(k)**2 for k in range(K)))
rng=np.random.default_rng(5); m2=.625; D=.375
print("labels 0.625+-0.375, rho 1. K0 = sum over chains of (-1/rho)^k prod(mu-m2) prod J0/2: should equal the bound")
for t,nw,nx in ((12,2000,1000),(20,1500,400),(30,1000,150)):
    s=[]
    for w in range(nw):
        n=rng.poisson(t*t/2); u=np.sort(rng.random(n))*t/2**.5; v=rng.random(n)*t/2**.5; L=t/2**.5
        d=D*rng.choice([-1,1],n); A=np.zeros((n,n)); du=u[None,:]-u[:,None]; dv=v[None,:]-v[:,None]; c=(du>0)&(dv>0)
        A[c]=.5*j0(np.sqrt(2*m2*du[c]*dv[c])); a=.5*j0(np.sqrt(2*m2*u*v)); b=.5*j0(np.sqrt(2*m2*(L-u)*(L-v)))
        psi=np.linalg.solve(np.eye(n)+(A*d[:,None]).T,a); s.append(.5*j0(m2**.5*t)-(psi*d)@b)
    s=np.array(s)**2
    o=subprocess.run(['/tmp/claude-0/s/766337036446/scratchpad/referee2/ref2h','H',str(t),'1',str(nx),'9','1','1'],capture_output=True,text=True).stdout
    d=np.array([[float(y) for y in l.split()] for l in o.splitlines() if l[0]!='#'])
    f=lambda x:"%.4g+-%.2g"%(x.mean(),x.std()/len(x)**.5)
    print("tau %d bound M=%.5f  wave^2 %.5f | mean squares: K0 %s  chain %s  X %s  M %s  Mraw %s"%(t,Mexact(t,D*D,1,m2),.25*j0(m2**.5*t)**2,f(s),f(d[:,1]**2),f(d[:,2]**2),f(d[:,3]**2),f(d[:,4]**2)))
    print("       averages: true %.4f chain %s X %s M %s Mraw %s"%(.5*j0(m2**.5*t),f(d[:,1]),f(d[:,2]),f(d[:,3]),f(d[:,4])),flush=True)
