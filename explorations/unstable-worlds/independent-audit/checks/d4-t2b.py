# flat-wall limit: (-d_s^2 - nu^2) g = mu2 e^{2s} g, s=ln(z/z0); wall s=0, exterior s in(-S,0), interior (0,D). mu2 in 1/L^2 (wall proper time)
import numpy as np
from scipy.linalg import eigh, eig
rng=np.random.default_rng(4)
def mats(nu,S,D,h):
    a=int(round(S/h)); b=int(round(D/h)); s=h*(np.arange(1,a+b)-a); n=len(s)
    K=np.diag(h*np.exp(2*s)); V=np.diag(np.full(n,2/h-nu**2*h))-np.diag(np.full(n-1,1/h),1)-np.diag(np.full(n-1,1/h),-1)
    return s,K,V,a-1
def bottom(K,V,k=3): return eigh(V,K,eigvals_only=True,subset_by_index=(0,k-1))
x={1.3982:.18314,1.7889:.34588,.6708:.012044}
# A. localised growth: <u0,u(t)>/<u0,u0> with u0=interior Dirichlet mode, random passive walls (5 wall fields), measure rate of the projection
for nu in (1.3982,1.7889):
    s,K,V,iw=mats(nu,0.1,5.,.05); n=len(s)
    ins=s>1e-9; e,u=eigh(V[np.ix_(ins,ins)],K[np.ix_(ins,ins)],subset_by_index=(0,0)); G0=np.sqrt(-e[0])
    worst=9
    for t in range(12):
        m=5; Kt=np.zeros((n+m,n+m)); Vt=Kt.copy(); Kt[:n,:n]=K; Vt[:n,:n]=V
        Kt[iw,iw]+=10**rng.uniform(-3,3); Vt[iw,iw]+=rng.choice([-1,1])*10**rng.uniform(-2,4) if t%2 else 10**rng.uniform(-2,5)
        Kt[range(n,n+m),range(n,n+m)]=10**rng.uniform(-2,2,m); Vt[range(n,n+m),range(n,n+m)]=10**rng.uniform(-2,3,m)*rng.choice([-1,1],m)
        c=10**rng.uniform(-2,2,m); Vt[iw,n:]=c; Vt[n:,iw]=c
        w,U=eigh(Vt,Kt); u0=np.zeros(n+m); u0[:n][ins]=u[:,0]; p=(U.T@Kt@u0)**2
        t1,t2=60/G0*.5,60/G0
        f=lambda t: (lambda L: L.max()+np.log(np.exp(L-L.max()).sum()))(np.log(p[w<0]+1e-300)+np.sqrt(-w[w<0])*t)
        r=(f(t2)-f(t1))/(t2-t1); worst=min(worst,r/G0)
    print('A nu',nu,'Dirichlet Gamma0',G0,'(Bessel',x[nu],') min projected rate/Gamma0 over 12 walls',worst)
# B. transparent wall (delta-coupled) with nearby cut-off
for S in (0.5,1,2,3):
    s,K,V,iw=mats(1.3982,S,7.,.02); w=bottom(K,V,1); print('B transparent, cut-off',S,'Gamma L',np.sqrt(-w[0]),' x e^S',.18314*np.exp(S))
# C. slab depth and perturbation by tail: V_tail = c*J e^{2s} capped at depth where =1 -> Dirichlet there
for nu in x:
  for D in (np.pi/nu*1.05,np.pi/nu+1,np.pi/nu+2,10.):
    s,K,V,iw=mats(nu,0.02,D,.02); w=bottom(K,V,1); print('C slab',nu,'depth %.2f'%D,'Gamma/x', (np.sqrt(-w[0]) if w[0]<0 else 0)/x[nu])
J=1e-32
print('C tail: depth where J e^{2s}=1e-6,1e-2,1:',[.5*np.log(q/J) for q in(1e-6,1e-2,1)])
for nu in x:
    s,K,V,iw=mats(nu,0.02,12.,.02); w,U=eigh(V,K,subset_by_index=(0,0)); g=U[:,0]
    print('   first-order |dGamma2|/Gamma2 per O(1) cubic, nu',nu, J*np.sum(.02*np.exp(2*s)*g**2)/-w[0], 'mean depth weight e^2s-normalised s:',np.sum(K.diagonal()*g**2*s))
# D. ghosts: kappa=1 with ND large vs ND=1
def ghosttest(D,nu,N,kap):
    s,K,V,iw=mats(nu,.1,D,.1); n=len(s); ins=s>1e-9
    dw=eigh(V[np.ix_(ins,ins)],K[np.ix_(ins,ins)],eigvals_only=True); nd=(dw<0).sum(); st=0; viol=0
    for t in range(N):
        Kt=np.zeros((n+kap,n+kap)); Vt=Kt.copy(); Kt[:n,:n]=K; Vt[:n,:n]=V; Vt[iw,iw]+=10**rng.uniform(-1,4)
        for j in range(kap):
            Kt[n+j,n+j]=-1; Vt[n+j,n+j]=-10**rng.uniform(-2,3); c=10**rng.uniform(-1,3); Vt[iw,n+j]=Vt[n+j,iw]=c
        w=eig(Vt,Kt,right=False); sc=np.abs(w)
        real=np.abs(w.imag)<1e-7*(1+sc)
        neg=(real&(w.real<0)); 
        if real.all() and not neg.any(): st+=1
        if kap<nd and not (w.real[neg].min() if neg.any() else 1)<=dw[kap]*(1-1e-6): viol+=1
    return nd,st,viol
for D,k in((2.6,1),(7,1),(7,2),(7,3)): print('D ghosts: depth',D,'kappa',k,'(ND, #fully stable, #violations of mu2<=mu2_{D,k+1}) of 150:',ghosttest(D,1.3982,150,k))
