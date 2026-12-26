# independent: S[w] matrix on Lagrangian grid, random layered EOS, lowest eigenvalue sign vs Pi sign
import numpy as np
from scipy.linalg import eigvalsh
rng=np.random.default_rng(3); ok=bad=0
for tr in range(300):
    U1=rng.uniform(1.2,2.6); N=3000; u=np.linspace(-4,U1,N+1); h=u[1]-u[0]
    nj=rng.integers(0,3); uj=rng.uniform(-1,U1,nj); lj=rng.uniform(0,.5,nj); ks=1+rng.uniform(0,.4)*(rng.random()<.5)
    x=np.exp(2*u[0])/3;y=3*x;L=9/ks; X=[x];Y=[y];Kc=[]
    f=lambda x,y,L:np.array([y-x,y*(2-ks*x),-ks*x*L*L/y+6*L-4*y-y*L/x])
    s=np.array([x,y,L]);st=True
    for i in range(N):
        a=f(*s);b=f(*(s+h/2*a));c=f(*(s+h/2*b));d=f(*(s+h*c));J=sum(lj[(uj>u[i])&(uj<=u[i+1])])
        xm=s[0]+h/2*b[0]; n=s+h/6*(a+2*b+2*c+d)
        if st and n[2]<=0: st=False
        if not st: n[2]=-1
        if J>0:
            yn=n[1]*np.exp(-J); jc=1/yn-1/n[1]
            if st: 
                iv=1/yn-1/n[1]+1/n[2]; st=iv>0 and np.isfinite(iv); n[2]=1/iv if st else -1
            n[1]=yn
        Kc.append((ks*xm*h)/(s[1]+h/2*b[1])+(jc if J>0 else 0)); s=n; X.append(s[0]);Y.append(s[1])
    X=np.array(X);Y=np.array(Y);Kc=np.array(Kc);r=np.exp(u)
    # S=int (y^2/(4pi r^4 kappa)) w_u^2/(y r) du - int x y w^2/(pi r^5) du ; kappa*x du = Kc -> 1/(kappa) = x du/Kc
    ym=(Y[1:]-Y[:-1])/np.log(Y[1:]/Y[:-1]);xm=(X[1:]+X[:-1])/2;rm=np.sqrt(r[1:]*r[:-1])
    a=xm/(rm**5)/Kc          # *4pi, coefficient (dw)^2
    b=4*X*Y/r**5*h; b[-1]/=2
    # w=r^2.5 v for conditioning
    from scipy.linalg import eigh_tridiagonal
    D=np.zeros(N+1);D[:-1]+=a;D[1:]+=a;D-=b; g=r**2.5
    d=(D*g*g)[1:];e=(-a*g[1:]*g[:-1])[1:]
    lam=eigh_tridiagonal(d,e,select='i',select_range=(0,0),eigvals_only=True)[0]
    if (lam>0)==st: ok+=1
    else: bad+=1;print('mismatch',lam,s,U1)
print(ok,bad)
