"""L-BLIND script 1: check the power formula. Units G=1. Exchange S = 1/2 * 8 pi G * F/k^2.
A mode with residue R/(c^2 k^2 - w^2) on a source s radiates 2 G R/c^3 <<(ds/dt)^2>> (mean over angle and time)."""
import numpy as np, sympy as sp
from scipy.special import jv
from numpy.polynomial.legendre import leggauss
def dT(e, N=4096):
    # Kepler, G m=a=mu=1. dT_ij/dt = (1/2) d^3 I_ij/dt^3, and time weights
    E=2*np.pi*(np.arange(N)+.5)/N; r=1-e*np.cos(E); b=np.sqrt(1-e*e)
    x=np.array([np.cos(E)-e,b*np.sin(E)]); v=np.array([-np.sin(E),b*np.cos(E)])/r
    rd=e*np.sin(E)/r; a=-x/r**3; j=-v/r**3+3*x*rd/r**4
    D=np.zeros((3,3,N))
    for i in range(2):
        for k in range(2): D[i,k]=.5*(j[i]*x[k]+3*a[i]*v[k]+3*v[i]*a[k]+x[i]*j[k])
    return D, r/N
def dirs(n=8,m=16):
    u,w=leggauss(n); ph=2*np.pi*np.arange(m)/m
    return [(np.array([np.sqrt(1-a*a)*np.cos(p),np.sqrt(1-a*a)*np.sin(p),a]),q/2/m) for a,q in zip(u,w) for p in ph]
def power(e, kern, c=1.):
    """kern(rho,g,T) -> quadratic form at the pole w = c k; brute-force angular mean"""
    D,wt=dT(e); P=0
    for n,q in dirs():
        g=np.einsum('ijt,j->it',D,n)/c; rho=np.einsum('it,i->t',g,n)/c
        P+=q*(kern(rho,g,D)*wt).sum()
    return 2*P/c**3
sq=lambda A:(A*A).sum(axis=tuple(range(A.ndim-1)))
tr=lambda T:T[0,0]+T[1,1]+T[2,2]
f=lambda e:(1+73/24*e**2+37/96*e**4)/(1-e*e)**3.5
def xi(e):
    D,w=dT(e); t=tr(D); q=sq(D)-t*t/3
    return (t*t*w).sum()/(q*w).sum()
if __name__=='__main__':
    GR=lambda r,g,T:.5*r*r+r*tr(T)-2*sq(g)+sq(T)-.5*tr(T)**2
    print('GR kernel, conserved sources / Peters-Mathews');
    for e in (0,.088,.617,.9): print(e, power(e,GR)/(32/5*f(e)))
    print('scalar on rho, c: brute / formula  (1/3+5xi/18)/c^7;  vector g.g: brute / formula')
    for e,c in ((0,1),(.617,1),(.617,.6)):
        s=power(e,lambda r,g,T:r*r,c)/(32/5*f(e)); v=power(e,lambda r,g,T:sq(g),c)/(32/5*f(e))
        # vector = helicity 1 (w=1): 1/(2c^5); helicity 0: g_L=c rho, so c^2*(scalar)
        fs=(1/3+5*xi(e)/18)/c**7
        print(e,c,s/fs, v/(.5/c**5+c*c*fs))
    print('point masses, no multipole expansion: equal masses, circular, scalar on rho / formula')
    for vv in (.1,.03,.01):
        # m1=m2=1/2 at radius 1/2, orbital speed vv=Omega/2; rho_p=2*(1/2) J_p(p vv sin)
        u,w=leggauss(40); Om=2*vv; P=0
        for p in range(2,9,2): P+=2*2*(p*Om)**2*(w/2*jv(p,p*vv*np.sqrt(1-u*u))**2).sum()
        # Peters: 32/5 mu^2 a^4 Om^6, mu=1/4
        print(vv, P/(32/5/16*Om**6)/(1/3))
    e=sp.symbols('e'); F=sp.symbols('F')
    # closed form of xi: <(d^3 r^2/dt^3)^2>=4<rdot^2/r^4>, over traceless part 32 f(e)
    I=sp.integrate(sp.expand(e**2*sp.sin(F)**2*(1+e*sp.cos(F))**2),(F,0,2*sp.pi))/(2*sp.pi)
    I=sp.factor(sp.simplify(4*I)); print('numerator*(1-e^2)^{7/2} =',I)
    # traceless I'''^2 = 32 f  ->  xi = numerator/(32*(1+73/24e^2+37/96e^4))
    X=sp.lambdify(e,I/(32*(1+sp.Rational(73,24)*e**2+sp.Rational(37,96)*e**4)))
    for k in (.088,.3,.617,.9,.99): print(k,'xi',xi(k),X(k),' B excess 5xi/4 =',1.25*X(k))
    print('max xi',max(X(np.linspace(0,1,1001))))
