# random (u,w)(t) profiles: U-bound property test with cs^2 from minimised E, exact in the profile
import numpy as np
from scipy.linalg import cholesky_banded,cho_solve_banded
rng=np.random.default_rng(5);res=[];uns=unsv=0
def ev(n,t,u,w):
    d=n+1;dt=t[1]-t[0];cum=lambda y:np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2)*dt])
    lR=d*t-cum(u)-cum(w);R=np.exp(lR-lR.max());x=cum(R)+R[0]/d;R/=x[-1];x/=x[-1];C=np.exp(-cum(w));C/=C[-1]
    f=1-x;m=lambda y:(y[1:]+y[:-1])/2
    G=C*(n-1+u+w);pot=-n*np.diff(G);kin=2*n*m(u)*m(C)*m(f)/m(R)/dt   # r e^2 = 2n u C f/R
    kin=np.minimum(kin,1e8);k=len(t)-1;D=np.zeros(k+1);D[:-1]+=pot/3+kin;D[1:]+=pot/3+kin;O=pot/6-kin
    ab=np.zeros((2,k));ab[1]=D[1:];ab[0,1:]=O[1:]
    try:c=cholesky_banded(ab)
    except np.linalg.LinAlgError:return None,R[-1]/(2*n),C[0],None
    rh=np.zeros(k);rh[0]=-O[0];z=cho_solve_banded((c,False),rh);z=np.concatenate([[1],z]);E=(pot*(z[1:]**2+z[1:]*z[:-1]+z[:-1]**2)/3).sum()+(kin*np.diff(z)**2).sum()-n*(G[0]-(n-1)*C[0])
    cs=(1+E/(n*C[0]))/n;return cs,R[-1]/(2*n),C[0],E
def U(n,S):return (n+1)/(2*n)*np.exp(2-2*(n+1)/(n*(2-S))) if S<2 else 0.
if __name__=='__main__':
    for it in range(12000):
        n=int(rng.integers(2,7));d=n+1;t=np.linspace(-14,0,2501)
        g=lambda:sum(rng.uniform(0,1.2)*d*(0.5*(np.tanh((t-a)/s1)-np.tanh((t-b)/s2))) for a,b,s1,s2 in [(lambda a:(a,a+rng.exponential(2.),rng.uniform(.1,1),rng.uniform(.05,1)))(-rng.uniform(0,7)) for _ in range(rng.integers(1,4))])
        u=np.maximum(g(),0)+1e-9;w=np.maximum(g(),0)*(rng.random()<.6)
        cs,v,H,E=ev(n,t,u,w)
        if cs is None:uns+=1;continue
        S=(1-cs)*H;b=U(n,S)
        if b>0:res.append((v/b,n,H,cs,v,b,(1+cs)/2 if H==1 else 0))
    res.sort();print('stable with S<2:',len(res),'unstable',uns,'violations',sum(r[0]<1 for r in res));
    far=[r for r in res if r[5]<.85*(r[1]+1)/(2*r[1])];print('closest away from conformal');[print(np.round(r,4)) for r in far[:6]]
    ne=[r for r in res if r[2]==1];print('neutral',len(ne),'violating vB^2>=(1+cs^2)/2:',sum(r[4]<r[6]-1e-6 for r in ne),' violating vB^2>=cs^2:',sum(r[4]<r[3] for r in ne))
    # approach to sharpness
    for n in (2,3):
        for a in (.1,.3,.5):
            for r0 in (1e-1,1e-2,1e-3,1e-4):
                d=n+1;t1=2*a/(1-a);x1=1-np.exp(-t1);T=x1/(r0*d)   # R=r0*d const then u=0 to horizon
                # exact piecewise: use x grid instead of t : R(x); u=d on (r0,x1)
                N=4000;tau=np.concatenate([np.linspace(0,-np.log(1-r0),200),np.linspace(-np.log(1-r0),t1-np.log(1-r0),N)[1:]])
                mid=(tau[1:]+tau[:-1])/2;um=np.where(mid>-np.log(1-r0),d,0.)*1.
                # max of int u[-(eta^2)'-2eta'^2]: closed form
                Lam=d*t1/(2+t1)*(1-r0)**0;R1=d*r0+d*(1-r0)*np.exp(-t1);cs=(1-Lam)/n
                print('n%d a%.1f r0 %.0e cs2 %.5f vB2 %.6f U %.6f'%(n,a,r0,cs,R1/(2*n),U(n,1-cs))) if r0 in(1e-2,1e-4) else 0
    bad=[(1-r[0],r[5]/((r[1]+1)/(2*r[1]))) for r in res if r[0]<1]
    print('worst violation (1-ratio):',max(bad) if bad else 0)
    # dt refinement on a fixed set
    rng=np.random.default_rng(7)
    for it in range(400):
        n=int(rng.integers(2,5));a=-rng.uniform(1,5);b=min(a+rng.exponential(2),-.1);A=rng.uniform(.3,1.1)*(n+1);out=[]
        for N in (1251,2501,5001):
            t=np.linspace(-14,0,N);u=A*.5*(np.tanh((t-a)/.3)-np.tanh((t-b)/.2))+1e-9;cs,v,H,E=ev(n,t,u,0*t)
            out.append((v/U(n,1-cs)-1) if cs is not None else np.nan)
        if it%40==0:print(n,round(a,2),round(b,2),round(A,2),np.round(out,7))
