# independent: discretise (4) as spring chain, compare sign of min eigenvalue with t-T0
import numpy as np
from scipy.linalg import eigh_tridiagonal
from numpy import sqrt,pi,exp
rng=np.random.default_rng(5)
def build(k0):
    L=rng.integers(1,6);c=np.r_[0,np.sort(rng.uniform(0,1,L-1))]
    k=k0*(1+np.where(rng.random(L)<.5,0,10**rng.uniform(-1,1.3,L)))
    e=[10**rng.uniform(-1,1)*k0]
    for i in range(1,L): e.append(e[-1]+k[i-1]*(c[i]-c[i-1])+(10**rng.uniform(-1,1)*k0*.3 if rng.random()<.6 else 0))
    return c,np.array(e),k
def run(st,pc,N):
    c,e,k=st
    # independent variable H via p: integrate dr^2,dm by p : use x steps in p-layers. unknowns r,m,nu,t(angle) as function of p
    # start series
    l=len(c)-1; 
    while c[l]>=pc:l-=1
    ec=e[l]+k[l]*(pc-c[l]); r=1e-3/sqrt(ec); m=4*pi/3*ec*r**3; p=pc-2*pi/3*(ec+pc)*(ec+3*pc)*r*r; nu=0.;X_=None
    # regular mode: zeta, eta=b psi (raw BTM variables)
    lam3=1.; b=(ec+pc)/r**3; ze=r**3; eta=b*3*ze/k[l]
    rows=[];
    def eps(p,l):return e[l]+k[l]*(p-c[l])
    def rhs(u,p,l):
        r,m,nu,ze,eta=u; E=1/(1-2*m/r); w_=eps(p,l)+p; g=(m/r+4*pi*r*r*p)*E; dr=-r/(w_*g) # dr/dp
        b=w_*sqrt(E)*exp(3*nu)/r**3; Gam=g*g+(4*m/r+8*pi*r*r*p)*E
        dx=dr/r
        return np.array([dr,4*pi*r*r*eps(p,l)*dr,g*dx,k[l]*eta/b*dx,-b*Gam*ze*dx]),(dx,b,Gam,E,w_,g)
    u=np.array([r,m,nu,ze,eta]);unst=False
    kap=[];mass=[];pot=[]
    while l>=0:
        n=max(20,int(N*sqrt(p-c[l])+1)); # quadratic grid at layer top
        s=np.linspace(0,1,n+1); ps=(p-(p-c[l])*s**2) if l==len(c)-1 or True else 0
        for i in range(n):
            h=ps[i+1]-ps[i];P0=ps[i]
            k1,A0=rhs(u,P0,l);k2,_=rhs(u+h/2*k1,P0+h/2,l);k3,_=rhs(u+h/2*k2,P0+h/2,l);k4,_=rhs(u+h*k3,P0+h,l)
            um=u+h/2*k2; _,Am=rhs(um,P0+h/2,l)
            un=u+h/6*(k1+2*k2+2*k3+k4)
            dx=np.log(un[0]/u[0]); 
            kap.append(Am[1]/(k[l]*dx)); 
            pot.append(Am[1]*Am[2]*dx); mass.append(Am[4]*Am[3]**1.5*exp(um[2])/um[0]**2*(un[0]-u[0]))
            u=un
            if u[4]<=0 and not (l==0 and i==n-1): unst=True
        p=c[l]
        if l>0:
            _,Ai=rhs(u,p,l);_,Ao=rhs(u,p,l-1)
            db=1/Ao[1]-1/Ai[1]
            if db>1e-14/Ao[1]:
                u=u.copy();u[3]+=u[4]*db/Ai[5]; kap.append(Ai[5]/db);pot.append(0);mass.append(0)
        l-=1
    # nodes 0..M; zeta0 = regular (attach centre: zeta(0)=0 spring 3-ish) -> fix via eta/zeta ratio at start
    M=len(kap);d=np.zeros(M+1);K=np.zeros(M+1);kap=np.array(kap);pot=np.array(pot);mass=np.array(mass)
    d[:-1]+=kap;d[1:]+=kap;d[0]+=eta/ze; d[:-1]-=pot/2;d[1:]-=pot/2;K[:-1]+=mass/2;K[1:]+=mass/2
    K=np.maximum(K,1e-14*K.max()); q=1/sqrt(K)
    ev=eigh_tridiagonal(d*q*q,-kap*q[:-1]*q[1:],select='i',select_range=(0,0),eigvals_only=True)[0]
    # rescale to t0 variable: eta at surface sign
    return u[1]/u[0],unst or u[4]<=0,u[4]/abs(u[3]),ev*exp(-2*u[2])*u[0]**2
ag=0;dis=0;big={}
for s in [1.,.6,1/3,.1]:
    mx=0
    for i in range(60):
        st=build(1/s);pc=1.;C,un,et,ev=run(st,pc,900)
        if (ev<0)==un: ag+=1
        else: dis+=1;print('disagree',s,C,un,et,ev)
        if ev>0: mx=max(mx,C)
    print(s,'max C with positive lowest eigenvalue',mx,'agree',ag,'dis',dis,flush=True)
# critical linear stars
for s,th in [(1.,.669869),(1/3,.792214),(.1,.877534)]:
    for f in (.98,1,1.02):
        T=th*f*s; st=(np.array([0.]),np.array([1-T/s]),np.array([1/s])); print(s,f,run(st,T,2500))
