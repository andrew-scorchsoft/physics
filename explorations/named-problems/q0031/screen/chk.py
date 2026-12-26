# independent: different quadrature (tanh-sinh mpmath) & complex plane grid with K1
from mpmath import mp,mpf,quad,besselk,exp,sqrt,pi,factorial,inf,matrix,gamma,digamma,findroot,mpc
import numpy as np
from scipy.special import kv,kve
mp.dps=30
C=pi/24
def solve_b(L,free):  # free: dict n->value ; solve remaining 4
    idx=[n for n in range(L+1) if n not in free]
    A=matrix(4,4);r=matrix(4,1)
    co=lambda k,n: (gamma(n+mpf(k+1)/2)/factorial(n) if k<3 else gamma(n+mpf(3)/2)*digamma(n+mpf(3)/2)/factorial(n))
    R=[0,0,0,-64*C**mpf(1.5)/pi]
    for k in range(4):
        for j,n in enumerate(idx):A[k,j]=co(k,n)
        r[k]=R[k]-sum(co(k,n)*v for n,v in free.items())
    x=mp.lu_solve(A,r)
    b=[mpf(0)]*(L+1)
    for n,v in free.items(): b[n]=mpf(v)
    for j,n in enumerate(idx): b[n]=x[j]
    a=-(2*pi/(16*C))*sum(b[n]*digamma(n+1) for n in range(L+1))
    return a,b
def g(Z,a,b):
    q=sqrt(mpc(Z))
    f=lambda s: s**2*exp(-C*s**4)*sum(b[n]*(C*s**4)**n/factorial(n) for n in range(len(b)))*besselk(1,q*s)
    return a+4*pi/q*quad(f,[0,.5,1,2,3,4,5,6])
# minimal: find the known zero
a,b=solve_b(3,{}); print("min",[mp.nstr(x*sqrt(6)/4,8) for x in b],mp.nstr(a,8))
if __name__=="__main__":
    # numpy version for grid
    xg,wg=np.polynomial.legendre.leggauss(1500); s=(xg+1)*3; w=3*wg; V=float(C)*s**4
    def gg(Z,a,b):
        q=np.sqrt(np.asarray(Z,complex)); F=sum(float(bb)*V**n/float(factorial(n)) for n,bb in enumerate(b))*np.exp(-V)*s**2*w
        return float(a)+4*np.pi/q*np.array([ (F*kv(1,qq*s)).sum() for qq in q.ravel()]).reshape(q.shape)
    def count(a,b,R=400.,r=1e-2):
        th=np.linspace(-np.pi+1e-9,np.pi-1e-9,1200); x=np.geomspace(R,r,6000)
        path=np.concatenate([R*np.exp(1j*th), -x+1e-13j, r*np.exp(-1j*th), -x[::-1]-1e-13j])
        v=gg(path,a,b); ph=np.unwrap(np.angle(v)); return (ph[-1]-ph[0])/2/np.pi, abs(v).min()
    print("min count",count(a,b))
    re,im=np.meshgrid(np.linspace(-20,20,81),np.linspace(.05,20,40)); Z=re+1j*im; v=gg(Z,a,b); i=np.argmin(abs(v)/np.minimum(1,abs(Z))); z0=Z.ravel()[i]
    root=findroot(lambda z:g(z,a,b),mpc(z0),tol=1e-15); print("zero of minimal at Z=",mp.nstr(root,10))
    a5,b5=solve_b(5,{4:mpf(102),5:mpf(-35)}); print("L5",[mp.nstr(x,12) for x in b5],mp.nstr(a5,10))
    print("L5 count",count(a5,b5))
    for lo,hi in [(3,40),(200,400)]:
        re,im=np.meshgrid(np.linspace(-hi,hi,161),np.linspace(0.001,hi,80)); Z=re+1j*im; v=gg(Z,a5,b5); print("grid min |g|/min(1,|Z|)",(abs(v)/np.minimum(1,abs(Z))).min())
    print("mp vs np",mp.nstr(g(mpc(-3,.5),a5,b5),12),gg(np.array([-3+.5j]),a5,b5))
    # L=4 scan
    res={}
    for t in np.concatenate([-np.geomspace(1e-2,1e4,40)[::-1],np.geomspace(1e-2,1e4,40)]):
        a4,b4=solve_b(4,{4:mpf(float(t))}); c,m=count(a4,b4,R=2000.); res[round(float(t),3)]=(round(c,2),round(float(a4),2))
    print(res)
