# (*) and its dilation/truncation corollaries in the CHARGED case with a finite trial, n=4 family; and D-identity; STU check
import numpy as np
from dp4 import Fam
from numpy.polynomial.legendre import leggauss
F=Fam(4,3.,.4); n,d=4,5; bh=F.bh
x,w=leggauss(20)
def C0of(phi,phit):
    # composite GL in t=log b; q cumulated
    T=np.linspace(np.log(bh)-4,np.log(bh),500); p0=phi(T[0]+0.)*1.; tot=.1875*p0**2*np.exp(-5*T[0]);l=(n-1)*p0**2/(4*n); h=T[1]-T[0]
    # Lagrange cumulative matrix
    xs=(x+1)/2; V=np.vander(xs,20,increasing=True); I=np.array([[s**(k+1)/(k+1) for k in range(20)] for s in xs])@np.linalg.inv(V)
    for t0 in T[:-1]:
        t=t0+h*xs; p=phi(t); u=phit(t)**2/(2*n); lg=l+h*I@u; b=np.exp(t); X=F.U(p)+F.Q2*b**(2*n)*F.K(p)/2
        tot+=h*np.sum(w/2*(X/(n*np.exp(lg))+d)*b**-d); l+=h*np.sum(w/2*u)
    return d*(bh**-d+tot)
ph=lambda t:F.c*(np.sqrt(1+np.exp(3*t))-1); pt=lambda t:F.c*1.5*np.exp(3*t)/np.sqrt(1+np.exp(3*t))
print('C0 exact',F.C0,'functional',C0of(ph,pt))
def bg(b): B=b**3; return F.q(B),1-F.C0*F.I(np.array(b)),F.C0/(1+B)
for a in(.95,.8,.6):
    y=a*bh; q,f,C=bg(y); r=q*f/y**d
    pred=a**d*(F.C0+d*r+d*(a**(-2*n)-1)*(F.C0-C)/(2*n))
    print('a',a,'dilation functional %.7f formula %.7f'%(C0of(lambda t:ph(t+np.log(a)),lambda t:pt(t+np.log(a))),pred), 'excess',pred-F.C0)
    lt=np.log(y); p1=ph(lt)
    U1=F.U(np.array([p1]))[0];K1=F.K(p1); pr=F.C0+d*r+(1/(n*q))*(U1*(y**-d-bh**-d)+d*F.Q2*K1*(bh**(n-1)-y**(n-1))/(2*(n-1)))
    print('     freeze functional %.5f formula %.5f'%(C0of(lambda t:np.where(t<lt,ph(t),p1),lambda t:np.where(t<lt,pt(t),0)),pr))
# STU: vB^2=3/(3+H) for random charges, n=2; also 5D (n=3) three-charge and 7D (n=5) two-charge by finite differences
rng=np.random.default_rng(0)
def stu(n,Nc,al,q):
    # ds2=-prodH^{-(n-1)/n... } generic: D=n+2: metric -H^{-(D-3)/(D-2)}f dt2+H^{1/(D-2)}(dr2/f+r2dx2), f=r^2 H - m/r^{D-3}, H_i=1+q_i/r^{D-3}
    D=n+2; g=lambda r:np.prod(1+q/r**(D-3)); m=g(1.)
    f=lambda r:r*r*g(r)-m/r**(D-3); e=1e-5; fp=(f(1+e)-f(1-e))/(2*e)
    gp=(g(1+e)-g(1-e))/(2*e); G=g(1.)
    # tortoise-type: 4piT=fp/sqrt(G)... (gtt'grr')
    T4=fp/np.sqrt(G); s=G**(n/(2*(D-2)))        # area density
    # vB^2 = 4piT/(n dh/drho), rho: gtt*grho rho=-1 => drho=dr*sqrt(gtt grr)= G^{(1/(D-2)-(D-3)/(D-2))/2}
    hh=G**(1/(D-2)); hp=2*hh+gp/G/(D-2)*hh; jac=G**((1-(D-3))/(2*(D-2)))
    v=T4/(n*hp/jac)
    # H=(eps+P)/(Ts): eps=n*m, P=m, s*4piT -> eps+P=(n+1)m vs Ts4pi: neutral: 4piT=d, s=1,m=1 -> H=(n+1)m/(4piT s)
    H=(n+1)*m/(T4*s); return v,H
for n,Nc in((2,4),(3,3),(5,2)):
    for _ in range(3):
        v,H=stu(n,Nc,0,rng.uniform(0,.8,Nc)); print('STU n',n,'vB2 %.8f  d/(d+(n-1)H) %.8f H %.4f'%(v,(n+1)/(n+1+(n-1)*H),H))
