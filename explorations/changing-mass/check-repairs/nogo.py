"""Checks of the no-go's finite-mesh pieces in 2D (light-cone coordinates, d2z = du dv).
(a) explicit error bound E(G_mu - g)^2 <= (exp(A^2 v V/2)-1)/4 on random chequers of cell area v;
(b) one cell: a rule that reads the label at x has no noise, so the bound fails if that cell is counted;
(c) the frozen rule across one and two switches in time, against the short bound."""
import numpy as np, math
rng=np.random.default_rng(3)
def solve(mu,L):                                   # mu on fine grid M x M over [0,L]^2; returns G at the far corner
    M=mu.shape[0]; h=(L/M)**2; e=mu*h/8; prev=np.full(M+1,.5)
    for i in range(M):
        cur=np.empty(M+1); cur[0]=c=.5; ei=e[i]
        a=(prev[1:]*(1-ei)-prev[:-1]*(1+ei))/(1+ei); b=(1-ei)/(1+ei)
        for j in range(M): c=c*b[j]+a[j]; cur[j+1]=c
        prev=cur
    return prev[-1]
print("(a) mu0=1, A=1")
from scipy.special import j0
for L,k in ((3,4),(3,8),(3,16),(6,16)):
    V=L*L; v=V/k**2; g=j0(math.sqrt(2*V))/2; f=max(4,64//k)
    d=[solve(1+np.kron(rng.choice([-1,1],(k,k)),np.ones((f,f))),L)-g for _ in range(400)]
    print(f"  tau={math.sqrt(2*V):.1f} cells {k}x{k}: E(G-g)^2 = {np.mean(np.square(d)):.5f}   bound {(math.exp(v*V/2)-1)/4:.5g}")
print("(b) one cell, mu = 1 +- 1/2, tau=3, rho=.2")
t=3.; Gp,Gm=j0(math.sqrt(1.5)*t)/2,j0(math.sqrt(.5)*t)/2; q=1-math.exp(-.2*t*t/2)
print(f"  rule K=G read off the label at x: E K^2 = {(Gp**2+Gm**2)/2:.5f};  bound counting that cell as hidden: {((Gp+Gm)/2)**2+((Gp-Gm)/2)**2/q:.5f};  with q=1 for it: {((Gp+Gm)/2)**2+((Gp-Gm)/2)**2:.5f}")
print("(c) frozen rule, labels 1 and 2, rho=1")
def lag(N,s):
    a=np.ones(N+1)
    if N>=1: a[1]=1-s
    for n in range(1,N): a[n+1]=((2*n+1-s)*a[n]-n*a[n-1])/(n+1)
    return a
def frozen(tau,switches,labels):
    L=tau/math.sqrt(2); n=rng.poisson(L*L); p=rng.random((n,2))*L; p=p[np.argsort(p.sum(1))]
    p=np.vstack([[0,0],p,[L,L]]); T=p.sum(1)/math.sqrt(2)
    lb=np.array(labels)[np.searchsorted(switches,T)]
    lt=(p[:,None,0]<p[None,:,0])&(p[:,None,1]<p[None,:,1])
    N=(lt.astype(np.float32)@lt.astype(np.float32)).round().astype(int)
    tab={m:lag(n+1,m/2.)/2 for m in set(labels)}
    K=np.zeros(n+2)
    for x in range(1,n+2):
        k=tab[lb[x]]; z=np.nonzero(lt[:,x])[0]; z=z[z>0]
        K[x]=k[N[0,x]]-np.sum((lb[z]-lb[x])*k[N[z,x]]*K[z])
    return K[-1]
C=math.exp(2/4)/2
for tau,S in ((5,4000),(10,2000),(20,300)):
    V=tau*tau/2
    for J in (1,2):
        sw=[tau/2] if J==1 else [tau/3,2*tau/3]; la=[1.,2.] if J==1 else [1.,2.,1.]
        x=np.array([frozen(tau,sw,la) for _ in range(S)]); m=V                     # rho V
        n1=math.sqrt(m+m*m); n2=math.sqrt((m*m/4)**2+2*(m**3/4)+m*m/4)              # bounds on ||N_1||, ||N_2||
        b=C+C*C*n1+(C**3*n2 if J==2 else 0)
        print(f"  tau={tau:3d} switches={J}: rms {math.sqrt(np.mean(x*x)):.4f}  short bound {b:.4g}   mean {x.mean():.4f}+-{x.std()/math.sqrt(S):.4f}")
