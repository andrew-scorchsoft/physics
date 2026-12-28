"""Second, independent checks for PROOF.md. (a) Energy of the explicit counterexample from Horowitz-Lu's own formula
(their eqs. for I1, I2; no use of our Y equation). (b) Theorem 2: energy change of an r-dent of width d scales as d^2."""
import numpy as np
from scipy.integrate import solve_ivp
def E_HL(r0,R2,k,e):
    N=1+k*e; ex=lambda x:np.exp(-(x-r0)/e)
    a=lambda x:(1-(r0/x)**2+k*e*(-np.expm1(-(x-r0)/e)))/N; a1=lambda x:(2*r0**2/x**3+k*ex(x))/N; a2=lambda x:(-6*r0**2/x**4-k/e*ex(x))/N
    h1=lambda x:a(x)+2*x*a1(x)+x*x*a2(x)/2; h2=lambda x:x*(a(x)+x*a1(x)/4)
    # J=int(h1/h2-1/x), P=int exp(int h1/h2)/h2 ; in s=ln((x-r0)/e+1) ; tail beyond X handled by expansion 1/X
    def f(s,y): x=r0+e*np.expm1(s);d=e*np.exp(s);J=y[0];return [d*(h1(x)/h2(x)-1/x),d*np.exp(J)*(x/r0)/h2(x)]
    X=2e4;S=np.log1p((X-r0)/e);so=solve_ivp(f,[0,S],[0,0],method='DOP853',rtol=1e-12,atol=1e-14)
    J,P=so.y[:,-1];al2=-r0**2/N                    # alpha=1+al2/x^2 far out
    I1=J-al2/(4*X*X); I2=r0*P/np.exp(I1)-(X-r0)-al2/(4*X)  # their expansions (A5),(A7)
    return r0/2-2*r0/(R2*np.exp(I1)*a1(r0)**2)-I2/2
print('E, HL formula, undented  :',E_HL(1.,.125,0,1.),' exact',-7/(2*2**.5))
print('E, HL formula, dented    :',E_HL(1.,.125,98.,1/49),' Y equation gave -1.145418741')
bump=lambda z:np.exp(1-1/(1-z*z)) if abs(z)<1 else 0.
xs=np.linspace(-1,1,20001);I=np.trapezoid([bump(z) for z in xs],xs)
z=np.linspace(0,1,2001)[:-1]
import sympy as sp
Z=sp.Symbol('z');ph=Z**2/2*sp.exp(1-1/(1-Z**2));P0,P1,P2=[sp.lambdify(Z,sp.diff(ph,Z,n)) for n in(0,1,2)]
def E(th,d):
    A,a,C=5.,.6,5.
    q=lambda l:A*bump(l/a)-(A*a*I/2-1)/(I*a)*bump((l-a*C)/a)
    y=[1.,0.,0.,1.];l0=0.
    for l1 in [d,a,a*(C-1),a*(C+1),30.]:
        def F(l,y):
            r,p,f,g=y;k=q(l)
            if l<d*(1-1e-9): u=l/d;r=r-th*d*d*P0(u);p=p-th*d*P1(u);k=k-th*P2(u)
            return [y[1],q(l),g,-(2*p/r*g+(2*k/r-(1-p*p)/r**2)*f)]
        s=solve_ivp(F,[l0,l1],y,method='DOP853',rtol=1e-12,atol=1e-14,max_step=(l1-l0)/40);y=list(s.y[:,-1]);l0=l1
    r,p,f,g=y;fr=g/p;return (r*(1-p*p)-fr*r*r/(f+fr*r))/2
E0=E(0.,.1);print('Theorem 2: base E=%.5f'%E0)
for d in(.2,.1,.05,.025): e=E(4.8,d);print("  r''(0)=0.2 (<1/2: shrinks), dent %.3f: E=%.5f, (E-E0)/d^2=%.3f"%(d,e,(e-E0)/d**2))
