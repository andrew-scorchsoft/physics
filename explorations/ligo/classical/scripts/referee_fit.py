"""Referee's own expansion fit. Does not import the authors' code.
DESI DR2 BAO + theta_* prior, omega_b fixed, omega_bc marginalised with its CMB error.
Waves: d(g a^4)/dt = Q a^4.  Phantom dust: d(p a^3)/dt = -s Q a^3.
A: waves only (s=0).  B: s=1, dust left by the two tensor parts alone.
B': s=2.25, dust left by all five shape parts and the trace at beta = 0 (claim 5's own count);
the scalar mode's wave energy is left out, so B' is indicative only."""
import numpy as np
from scipy.optimize import minimize, brentq
b=[(.295,7.942,.075)]
B=[(.510,13.588,.167,21.863,.425,-.459),(.706,17.351,.177,19.455,.330,-.404),(.934,21.576,.152,17.641,.193,-.416),
(1.321,27.601,.318,14.176,.221,-.434),(1.484,30.512,.760,12.817,.516,-.500),(2.330,38.988,.531,8.632,.101,-.431)]
N=np.linspace(np.log(1e-8),0,8001); a=np.exp(N); dN=N[1]-N[0]
def ct(y):
    o=np.zeros_like(y); o[1:]=np.cumsum((y[1:]+y[:-1])/2)*dN; return o
wr=2.473e-5*(1+3.046*.2271)
def bg(h,wm,q,s):
    m=wm/h**2; r=wr/h**2; X=0*a
    for _ in range(60):
        E2=m/a**3+r/a**4+(1-m-r-X[-1])+X
        if E2.min()<=0: return None
        E=np.sqrt(E2); g=q*ct(a**4/E)/a**4
        Xn=g-s*q*ct(a**3/E)/a**3
        if abs(Xn-X).max()<1e-9: break
        X=.5*X+.5*Xn
    return E,g[-1],Xn[-1]
def th(h,wm,E):
    wb=.02223; g1=.0783*wb**-.238/(1+39.5*wb**.763); g2=.56/(1+21.1*wb**1.81)
    zs=1048*(1+.00124*wb**-.738)*(1+g1*wm**g2)
    dc=ct(1/(a*E)); dc=(dc[-1]-dc)*2997.92458/h
    cs=ct(1/np.sqrt(3*(1+.75*wb/2.473e-5*a))/(a*E))*2997.92458/h+2997.92458/np.sqrt(3)*a[0]/np.sqrt(wr)
    L=-np.log(1+zs); return np.interp(L,N,cs)/np.interp(L,N,dc),dc
CAL=.01041/th(.6735,.14208+.0006*0,bg(.6735,.14208,0,0)[0])[0]
def chi(p,q,s):
    h,wm=p
    if not(.4<h<1.1 and .1<wm<.2): return 1e6
    r=bg(h,wm,q,s)
    if r is None: return 1e6
    t,dc=th(h,wm,r[0]); c=((t*CAL-.01041)/2.6e-6)**2+((wm-.14208)/.00122)**2
    rd=147.05*(.02223/.02236)**-.13*(wm/.1432)**-.23
    H=lambda z:2997.92458/h/np.interp(-np.log(1+z),N,r[0])/rd
    M=lambda z:np.interp(-np.log(1+z),N,dc)/rd
    z,v,e=b[0]; c+=(((z*M(z)**2*H(z))**(1/3)-v)/e)**2
    for z,m,sm,d,sd,rho in B:
        x=(M(z)-m)/sm; y=(H(z)-d)/sd; c+=(x*x-2*rho*x*y+y*y)/(1-rho**2)
    return c
def prof(q,s):
    # theta_* fixes h for each wm: solve, then scan wm
    def f(wm):
        g=lambda h:(lambda r: 1. if r is None else th(h,wm,r[0])[0]*CAL-.01041)(bg(h,wm,q,s))
        try: h=brentq(g,.45,1.05,xtol=1e-6)
        except ValueError: return 1e6
        return chi((h,wm),q,s)
    w=np.linspace(.136,.148,13); c=[f(x) for x in w]; i=int(np.argmin(c)); i=min(max(i,1),11)
    P=np.polyfit(w[i-1:i+2]-w[i],c[i-1:i+2],2); x=w[i]-P[1]/2/P[0]; return f(x)
rows={}
for name,s in (('A',0),("B",1),("B'",2.25)):
    qs=np.arange(0,5.01,.5); c=np.array([prof(q,s) for q in qs]); m=c.min(); i=int(c.argmin())
    k=next((j for j in range(i,len(qs)) if c[j]>m+3.84),None)
    lim=np.interp(m+3.84,c[k-1:k+1],qs[k-1:k+1]) if k else np.inf
    RH=2.998e8/(67.4e3/3.0857e22); l=lambda D:RH*(D/(18*np.pi**2*lim))**(1/3)
    print(name,'chi2',np.round(c,1),'\n  q95 %.2f  l at 6.7e-72: %.1f m, at 2.3e-67: %.0f m'%(lim,l(6.67e-72),l(2.27e-67)),flush=True)
