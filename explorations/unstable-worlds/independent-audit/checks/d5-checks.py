import mpmath as mp, sympy as sp
from pert import *
from model import *
mp.mp.dps=30
print('--- BPS control: D3 / AdS5xS5 breathing mode (sympy)')
b,n,s0=sp.symbols('b n s0',positive=True); G=sp.Rational(40,3)
VV=-10*sp.exp(-16*b/3)+s0**2*n**2*sp.exp(-40*b/3); SS=s0*sp.exp(-20*b/3); sub={b:0,n:2/s0}
val=lambda e: sp.simplify(sp.diff(e,b,0).subs(sub))
m2=val(sp.diff(VV,b,2)/G); nu_=sp.sqrt(4+m2); D=2+nu_
t=val(sp.diff(VV,b,n)/sp.sqrt(G))/D; s_=val(sp.diff(SS,b)/sp.sqrt(G)); S=val(SS)
print('V,V_b=',val(VV),val(sp.diff(VV,b)),'Delta=',D,'rho=',val(sp.diff(VV,n))/(4*S),' s-t=',sp.simplify(s_-t),' N2=',sp.simplify((s_-t)**2/nu_+t**2/2-val(sp.diff(VV,n,2))/2-2*S**2/3))
print('--- other coefficients')
import wall, numpy as np
for nm in ('p1','p2'):
    x,nu,sg=wall.P0[nm]; x=[mp.mpf(q) for q in x]; a=(*x,mp.mpf(nu)*sg,mp.mpf(sg))
    k=mp.sqrt(-fV(*a)/6); S=fs(*a); H=fH(*a); v=fv(*a); d=fds(*a); Kn=fK(*a)
    naive=((v.T*H**-1*v)[0]/2-fnn(*a)/2-2*S**2/3)/(4*S*k)
    # three-scalar truncation: z integrated out algebraically (paper's V)
    Vz2=H[3,3]; H3=mp.matrix(3,3); v3=mp.matrix(3,1); d3=mp.matrix(3,1); K3=mp.matrix(3,3)
    for i in range(3):
        v3[i]=v[i]-H[i,3]*v[3]/Vz2; d3[i]=d[i]
        for j in range(3): H3[i,j]=H[i,j]-H[i,3]*H[3,j]/Vz2; K3[i,j]=Kn[i,j]
    nn=fnn(*a)-v[3]**2/Vz2
    Li=mp.cholesky(K3)**-1; E,Q=mp.eigsy(Li*H3*Li.T); vv=Q.T*Li*v3; ss=Q.T*Li*d3
    N2=-nn/2-2*S**2/3
    for i in range(3):
        nq=mp.sqrt(4+E[i]/k**2); tt=vv[i]/((2+nq)*k); N2+=(ss[i]-tt)**2/nq+tt**2/2
    print(nm,'C_naive5D (1-sigma(phi+)/(3 dk)) =',mp.nstr(naive,10),'; C with z slaved (paper 3 scalars)=',mp.nstr(N2/(4*S*k),10),' m2L2 (3 scalars)=',[mp.nstr(e/k**2,7) for e in E])
print('--- does inner vacuum exist? n12 along the branch through p1')
x,nu,sg=wall.P0['p1']; xx=np.array(x)
lo=nu
for st in (1e-3,1e-4,1e-5):
    while True:
        try:
            y=wall.vac(lo-st,1.,xx); ok=np.max(abs(wall.dV and np.array(wall.dV(*y,lo-st,1.))))<1e-10 and np.max(abs(y-xx))<.3
        except Exception: ok=False
        if not ok: break
        xx=y; lo-=st
print('fold (min n1/n2) ~',lo,' => p1 inner vacuum on this branch needs n2 >',1/(nu-lo))
print('--- benchmark near p2')
k5=(2*mp.pi)**8/mp.pi**3; lred=mp.mpf('8.103e-35')
x,nu,sg=wall.P0['p2']; a=(*map(mp.mpf,x),mp.mpf(nu)*sg,mp.mpf(sg)); k=mp.sqrt(-fV(*a)/6); S=fs(*a)
A=36*k5*k**4/S; Bl=1/(k*mp.sqrt(6*k5*k**2/S)); RL=mp.mpf('3.3294429')/mp.mpf('1.812319969')
print('l4^4 rho = A eps/N^2, A=',mp.nstr(A,8),'  L/l4 = B N, B=',mp.nstr(Bl,8),' R/L=',mp.nstr(RL,6))
N=37e-6/(Bl*lred); eps=mp.mpf('8.7e-121')*N**2/A; C=mp.mpf('0.170936828146586')
print('N from L=37um:',mp.nstr(N,5),' probe eps=',mp.nstr(eps,5),' eps N^2=',mp.nstr(eps*N**2,5))
print('eps_true (smeared)~C/N=',mp.nstr(C/N,5),' l4^4 rho=',mp.nstr(A*C/N**3,5),' ratio to probe value=',mp.nstr(C/N/eps,4))
N3=(A*C/mp.mpf('8.7e-121'))**(mp.mpf(1)/3); print('N for observed rho if untuned eps=C/N:',mp.nstr(N3,5),' L=',mp.nstr(N3*Bl*lred,5),'m R=',mp.nstr(N3*Bl*lred*RL,5),'m')
for K in (0.1,1,10): print('retuned eps N^2=',K,' -> L,R (um)=',[mp.nstr(q*1e6,4) for q in ((lambda NN:(NN*Bl*lred,NN*Bl*lred*RL))((A*K/mp.mpf('8.7e-121'))**.25))])
