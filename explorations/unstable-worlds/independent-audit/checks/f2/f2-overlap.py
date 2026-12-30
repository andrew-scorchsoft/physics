"""F2 final referee. (A) checks the 'overlap grows' step of D4 on de Sitter time."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
rng=np.random.default_rng(7)
# (A) bulk ball in g=sinh^2 chi form, finite elements, weight sinh^2; wall fields + exterior shell attached at random
nu=np.sqrt(3.2); rw=4.0; rc=4.3
def fem(a,b,n):
    x=np.linspace(a,b,n+1);h=x[1]-x[0];K=np.zeros((n+1,)*2);M=K.copy()
    for i in range(n):
        m=x[i]+h/2;s=np.sinh(m);p=np.array([[1,-1],[-1,1]])/h;q=h*np.array([[2,1],[1,2]])/6
        K[i:i+2,i:i+2]+=s**4*(p-(4+nu*nu)*q);M[i:i+2,i:i+2]+=s**2*q
    return x,K,M
n1,n2=300,30
x1,K1,M1=fem(1e-4,rw,n1);x2,K2,M2=fem(rw,rc,n2)
w,v=eigh(K1[:-1,:-1],M1[:-1,:-1],subset_by_index=[0,0]);muD=w[0]
# trial profile: slab only, zero within 0.05 of the wall and deeper than 3.3
c=(x1>rw-3.3)&(x1<rw-.05);idx=np.where(c)[0]
ws,vs=eigh(K1[np.ix_(idx,idx)],M1[np.ix_(idx,idx)],subset_by_index=[0,0]);muS=ws[0]
print('rigid-wall mu2 ball %.3f ; slab trial <A> %.3f'%(muD,muS))
def growth(mu2,t): # H=1, c''+3tanh t c'+mu2 c=0
    s=solve_ivp(lambda t,y:[y[1],-3*np.tanh(t)*y[1]-mu2*y[0]],(0,t[-1]),[1,0],t_eval=t,rtol=1e-9,atol=1e-12);return s.y[0]
t=np.linspace(0,3,7);LG=-np.geomspace(1e-3,3e3,60);T=np.array([growth(l,t) for l in LG])
def G1(l): # lower bound: round lambda up to the next grid value; cap at -3e3; 0<=lambda<=9/4 counted as -1
    return -np.ones(len(t)) if l>=-1e-3 else T[np.where(LG>=max(l,-3e3))[0][-1]] if l>-3e3 else T[-1]
bad=0;minr=1e9;minw=1
for tr in range(12):
    nf=4;N=n1+1+n2+nf;K=np.zeros((N,N));M=K.copy()
    K[:n1+1,:n1+1]+=K1;M[:n1+1,:n1+1]+=M1;K[n1:n1+n2+1,n1:n1+n2+1]+=K2;M[n1:n1+n2+1,n1:n1+n2+1]+=M2
    s4=np.sinh(rw)**4;s2=np.sinh(rw)**2;W=np.r_[n1,np.arange(n1+n2+1,N)]
    B=rng.normal(size=(5,5))*10**rng.uniform(-1,2);B=(B+B.T) if tr%2 else B@B.T;G=rng.normal(size=(5,5));G=G@G.T*10**rng.uniform(-2,1)+1e-3*np.eye(5)
    K[np.ix_(W,W)]+=s4*B;M[np.ix_(W,W)]+=s2*G
    K=K[1:,1:];M=M[1:,1:]
    keep=np.ones(N-1,bool);keep[n1+n2-1]=False  # Dirichlet at rc
    K=K[np.ix_(keep,keep)];M=M[np.ix_(keep,keep)]
    lam,V=eigh(K,M)
    u=np.zeros(len(lam));u[idx-1]=vs[:,0]
    m=(V.T@M@u)**2;mean=(m*lam).sum()
    mu=0.95*muS;wt=m[lam<=mu].sum();minw=min(minw,wt)
    ov=np.zeros(len(t))
    for a in np.where(m>1e-14)[0]:
        if lam[a]<=2.25: ov+=m[a]*(growth(lam[a],t) if m[a]>1e-6 and -3e3<lam[a]<-1e-3 else G1(lam[a]))
        # lam>9/4 parts are bounded by m: subtract worst case
        else: ov-=m[a]
    lower=wt*growth(mu,t)-(1-wt)
    bad+=np.any(ov<lower-1e-6);minr=min(minr,(ov[1:]/growth(mu,t)[1:]).min())
    if tr<4: print('wall %d: lowest mu2 %.4g, norm %.6f, weight below 0.95 muS: %.3f, mean %.3f'%(tr,lam[0],m.sum(),wt,mean))
print('12 random positive-norm walls + exterior: bound violated in',bad,'; smallest weight %.3f'%minw,'; smallest overlap/c_mu %.3f'%minr)
