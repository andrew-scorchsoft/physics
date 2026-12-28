"""Checks on known cases: gauge invariance, pure gauge, normalisation from the
exterior mass, Schwarzschild-de Sitter."""
import importlib.util,numpy as np,math,sympy as sp,os
q=importlib.util.spec_from_file_location('b',os.path.join(os.path.dirname(os.path.abspath(__file__)),'blind-curved-second-order.py'))
b=importlib.util.module_from_spec(q);q.loader.exec_module(b); T,p=b.T,b.p
import sys
what=sys.argv[1] if len(sys.argv)>1 else 'ABC'
print('A. gauge: E2 for wave, wave+L_xi g0, and L_xi g0 alone (should be x, x, 0)')
for Lam in(1.5,-1.5) if 'A' in what else():
  D=b.Diamond(Lam)
  for par,l in(('even',2),('even',3),('odd',2),('odd',3)):
    Psi=b.mode(l,0)+b.mode(l,1)
    g=dict(al=p**l*(sp.Rational(1,3)+T/2),be=p**(l-1)*(sp.Rational(1,4)-T/3+p**2/5),ch=p**(l-2)*(sp.Rational(1,4)-T/3+p**2/7)) if par=='even' else dict(et=p**(l-1)*(sp.Rational(1,3)+T/2+p**2/4))
    if par=='even': g={k:p**2*v if k!='al' else v for k,v in g.items()}
    r=[b.E2_wave(D,w) for w in(b.Wave(l,par,Psi,Lam),b.GaugeWave(l,par,Psi,Lam,**g),b.GaugeWave(l,par,sp.Integer(0),Lam,**g))]
    w=b.GaugeWave(l,par,sp.Integer(0),Lam,**g); z=D.quad(w)
    print(Lam,par,l,'E2 %.12f %.12f %.1e'%tuple(x[0] for x in r),' shift q %.6f %.6f %.6f'%tuple(x[1] for x in r),
          ' tau source %.0e'%max(abs(x[2]) for x in r),' separate pieces of pure gauge: %.5f %.5f'%(z[1]-D.c*z[2],-D.c*D.dV4_h2(w)))
print('B. normalisation: exterior mass of a wave packet / canonical energy (G=1), t=0')
for Lam in(0,1.5,-1.5) if 'B' in what else():
  D=b.Diamond(Lam,N=80)
  for par in('even','odd'):
    for l in((2,3) if Lam==0 else (2,)):          # l=3 algebra is slow in curved cases
      G=lambda x:sp.exp(-((x-sp.Rational(1,2))/sp.Rational(3,50))**2/2)   # packet in a shell
      F=(G(T+p)-G(T-p))/p
      for _ in range(l): F=sp.diff(F,p)/p
      Psi=p**(l+1)*F*sp.Rational(1,1000)
      # static time derivative at T=0: conformal vector; energy = int dr* 1/2(Phi_t^2+Phi_r*^2+f l(l+1)/r^2 Phi^2)
      w=b.GaugeWave(l,par,Psi,Lam) if par=='odd' else b.GaugeWave(l,par,Psi,Lam,0,0,0)
      R=D.R; r=R*(D.g+1)/2; W=R*D.gw/2; keep=r>.08*R   # tiny r: the packet vanishes there
      tt,rr,_=D.source(w,0*r[keep],r[keep]); m=np.sum(W[keep]*.5*r[keep]**2*tt/D.fr(r[keep]))
      rs=D.rstar(r); V,dV=D.conf(rs); rho=V; jac=dV
      f=lambda e:sp.lambdify((T,p),e,'numpy')(0*rho,rho)
      N=math.factorial(l+2)/math.factorial(l-2)/(64*math.pi); fr=D.fr(r)
      en=(W/fr*.5*N*(jac**2*(f(sp.diff(Psi,T))**2+f(sp.diff(Psi,p))**2)+fr*l*(l+1)/r**2*f(Psi)**2))[keep].sum()
      print(Lam,par,l,m,en,m/en,flush=True)
print('C. Schwarzschild-(A)dS: exact V4 outside r_c against first order used here')
from scipy.integrate import quad
for Lam in(0,1.5,-1.5):
  D=b.Diamond(Lam); R=D.R; F=lambda r,m:1-2*m/r-Lam*r*r/3
  V=lambda m:2*quad(lambda r:4*math.pi/3*(r**3-.2**3)/F(r,m),.2,R,epsabs=1e-13)[0]
  print(Lam,(V(1e-5)-V(-1e-5))/2e-5, 2*quad(lambda r:4*math.pi/3*(r**3-.2**3)*2/(r*D.fr(r)**2),.2,R)[0])
print('D. master scalar as a Weyl component: r^3 C^{T rho}_{..}/(Psi Y), should be a constant depending on l only')
def riem1(g0,g1):
    """first-order part of R^{ab}_{cd} - (Lam/3)(dd-dd), by central difference in eps (exact Gamma at each eps)"""
    def full(e):
        g,dg,dd=[x+e*y for x,y in zip(g0,g1)]; I=np.moveaxis(np.linalg.inv(np.moveaxis(g,-1,0)),0,-1); E=np.einsum
        G=.5*(E('bdcn->dbcn',dg)+E('cdbn->dbcn',dg)-dg); dG=.5*(E('ebdcn->edbcn',dd)+E('ecdbn->edbcn',dd)-dd)
        Ga=E('adn,dbcn->abcn',I,G); dI=-E('acn,ecdn,dbn->eabn',I,dg,I)
        dGa=E('eadn,dbcn->eabcn',dI,G)+E('adn,edbcn->eabcn',I,dG)
        R=E('cadbn->abcdn',dGa)-E('dacbn->abcdn',dGa)+E('acen,edbn->abcdn',Ga,Ga)-E('aden,ecbn->abcdn',Ga,Ga)
        return E('abcdn,bfn->afcdn',R,I)
    return (full(1e-3)-full(-1e-3))/2e-3
t=np.array([.1,-.2,.05]);rh=np.array([.4,.3,.6]);x=np.array([.3,-.5,.8])
for Lam in(0,1.5,-1.5) if 'D' in what else():
  for l in(2,3):
    Psi=b.mode(l,0)+b.mode(l,1); Y=b.Ylm(l,x)[0]; ps=sp.lambdify((T,p),Psi)(t,rh); r=rh/(1+Lam/12*(rh**2-t**2))
    g=b.background(Lam,t,rh,x); o=[]
    for par in('even','odd'):
      C=riem1(g,b.metric_h(b.Wave(l,par,Psi,Lam),t,rh,x))
      o.append((C[0,1,0,1] if par=='even' else C[2,3,0,1]*np.sqrt(-1/(g[0][0,0]*g[0][1,1]))*np.sqrt(1-x*x)*r*r)*r**3/(ps*Y))
    print(Lam,l,'even',o[0],'odd',o[1])
