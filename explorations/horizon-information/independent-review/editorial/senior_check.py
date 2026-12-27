"""Checks behind SENIOR.md.  About 40 s.  Part 3 uses ../numerics/g27_nonlinear.py.
1. For g=h+R^2 dOmega^2: 8 pi p_perp (Lambda included)=Box_h R/R-K_h and M(l,l)=-4 pi T(l,l) for radial null l.
   On dS2 with R=b+phi, phi the general JT dilaton: 8 pi p_perp=H^2(2b/R-3), rho+p_r=0.
2. R=N(x)exp(-kt), N(x)exp(+kt): same h and M, h not of constant curvature, one trapped, one expanding, DEC holds.
3. A pulse for which self-gravity LOWERS the absorbed fraction when M is read as the pulse ends, not when read later."""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','numerics'))
import sympy as sp, numpy as np
t,x,th,ph=X=sp.symbols('t x theta phi'); H,b,k=sp.symbols('H b k',positive=True)
def einstein(g):
    q=range(4); gi=g.inv()
    G=[[[sum(gi[a,d]*(g[d,p].diff(X[c])+g[d,c].diff(X[p])-g[p,c].diff(X[d])) for d in q)/2 for c in q] for p in q] for a in q]
    Rc=sp.Matrix(4,4,lambda p,c:sp.simplify(sum(G[a][p][c].diff(X[a])-G[a][p][a].diff(X[c])+sum(G[a][a][d]*G[d][p][c]-G[a][c][d]*G[d][p][a] for d in q) for a in q)))
    return (Rc-g*sp.simplify(sum(gi[i,i]*Rc[i,i] for i in q))/2).applyfunc(sp.simplify)
met=lambda A,B,R:sp.diag(-A**2,B**2,R**2,R**2*sp.sin(th)**2)
A=sp.Function('A')(t,x); R=sp.Function('R')(t,x)          # geodesic normal gauge: any 2-metric locally
E=einstein(met(A,1,R)); box=((A*R.diff(x)).diff(x)-(R.diff(t)/A).diff(t))/A
print('1a p_perp identity residual',sp.simplify(E[2,2]/R**2-box/R-(A.diff(x,2)/A)))
Mtt=(R.diff(t,2)-A.diff(t)/A*R.diff(t)-A*A.diff(x)*R.diff(x))/R/A**2; Mxx=R.diff(x,2)/R; Mtx=(R.diff(t,x)-A.diff(x)/A*R.diff(t))/R/A
for s in (1,-1): print('1b null-null residual',sp.simplify(E[0,0]/A**2+2*s*E[0,1]/A+E[1,1]+2*(Mtt+2*s*Mtx+Mxx)))
c1,c2,c3=sp.symbols('c1:4'); a=sp.exp(H*t); r=b+a*(c1+c2*x+c3*(x**2-1/(H*a)**2)); E=einstein(met(1,a,r))
print('1c dS2 residuals',sp.simplify(E[2,2]/r**2-H**2*(2*b/r-3)),sp.simplify(E[0,0]+E[1,1]/a**2),sp.simplify(E[0,1]))
N=2*(1-x**2/2-x**4); 
for s in (-1,1):
    r=N*sp.exp(s*t)/10; E=einstein(met(N,1,r)); f=sp.lambdify((t,x),[E[0,0]/N**2,E[1,1],E[2,2]/r**2,E[0,1],r.diff(t)/N/r-sp.Abs(r.diff(x))/r,r.diff(t)/N/r+sp.Abs(r.diff(x))/r])
    v=np.array([[float(z) for z in f(T,Y)] for T in np.linspace(-1,1,21) for Y in np.linspace(-.2,.2,21)])
    print('2 sign',s,'DEC margin %.3g'%min((v[:,0]-abs(v[:,1])).min(),(v[:,0]-abs(v[:,2])).min()),'flux',abs(v[:,3]).max(),'expansions/2 in [%.3f,%.3f]'%(v[:,4].min(),v[:,5].max()))
from g27_nonlinear import bondi,dn_auto
c=np.array([-.0835,.0656,.5245,-.3519,-.6211,.3083,.3103,.1126]); d=3.; c/=np.sqrt(.25*d*(c**2).sum()); j=np.arange(1,9)
for e in (1e-6,4e-3,.1):
    f=lambda v:np.sqrt(e)*np.array([c@np.sin(np.pi*j*v/d) if v<d else 0.])
    I,M=bondi(f,d,N=110,nt=1500,xmax=1.02); I2,M2=dn_auto(f,d,N=120); I3,M3=bondi(f,d+10,N=110,nt=3000,xmax=1.02)
    print('3 I=%.3g reflected 1-M/I at d: bondi %.6e double-null %.6e | at d+10: %.6e'%(I[0],1-(M/I)[0],1-(M2/I2)[0],1-(M3/I3)[0]),flush=True)
