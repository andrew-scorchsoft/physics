"""Static / SO(4,1) amplitude of the unstable octet singlet at the wall. x=rho/L, chi: S=(1/k5^2) int(-1/2)(dchi^2+m^2chi^2)."""
import mpmath as mp, numpy as np
from source import *
import importlib.util,sys
mp.mp.dps=25
KS={'p1':2.88994589,'p2':2.352158536}     # kappa5^2 sigma L * |n2| (d5-pert); recomputed below
for nm,pt in PTS.items():
    S=Src(pt,'adj'); F=S.F; x=S.X[:,0]; t,w=S.tw(x); g=np.sign(t); st=g*t*4; wt=g*w*S.L   # s/sigma, w/(4k)
    # kappa5^2 sigma L recomputed: G=R^3-units. n2 from the paper's (fq), l_P=1; kappa5^2 sigma = 8 pi a1 (a1a2a3)^{-4/3} in the frame of d5-model, k likewise
    a=F.a2; f1,f2=F.f1,F.f2; n2=abs(a[0]*a[2]/a[1]*f2+a[0]*a[1]/a[2]*(f1+f2))/(16*pi)  # R=l_P=1
    kE=1/S.L*a.prod()**(-1/3); K=8*pi*a[0]*a.prod()**(-4/3)/kE*n2
    print(nm,'kappa^2 sigma L |n2| =',K,'(d5-pert:',KS[nm],')')
    m=S.m2[0]; nu=np.sqrt(-4-m); s=st*K; j=4*wt*K/m
    C=np.hypot(j,(s+2*j)/nu); beta=np.arctan2(j,(s+2*j)/nu)
    print(f'  nu={nu:.6f}  N[chi_n]=s={s:.6f}  N[chi]=j={j:.6f}  envelope N*C={C:.6f} (=|s-t|/nu {abs(s-m*j/(2+1j*nu))/nu:.6f})  lower bound on larger one-sided envelope N*C/2={C/2:.6f}')
    p,h,c=S.fields(x*g); print('  dln alpha_a^2 per chi on S_1 (Lambda=Qhat):',[round(4*h[i,i,7],5) for i in (0,2,4)],' dln g_AdS per chi',round(8*p[7],5))
    a_=lambda P:-2+nu/np.tan(P)
    # complex continuation (one-sided e^{-Delta x})
    b=-(2+1j*nu); ai=-2+1j*nu; cm=(s-b*j)/(b-ai); print('  Delta=2+i nu continuation: |chi_-|N, |chi_+|N =',abs(cm),abs(cm+j))
    # regular centre + outer Dirichlet cutoff at distance d
    f0=lambda X: 3/(nu**2*(1+nu**2))*(nu*(mp.sin(nu*X)*mp.cosh(X)/mp.sinh(X)**3-nu*mp.cos(nu*X)/mp.sinh(X)**2))
    r=mp.odefun(lambda X,y:[y[1],-4*mp.coth(X)*y[1]+m*y[0]],mp.mpf('0.01'),[f0(mp.mpf('0.01')),mp.diff(f0,mp.mpf('0.01'))]); print('  phi0 check: phi0(0.001)=',mp.nstr(f0(mp.mpf('0.001')),8),' ODE vs closed form at x=5:',mp.nstr(r(5)[0],12),mp.nstr(f0(5),12))
    rows=[]
    for Psi in np.linspace(.1,np.pi-.1,7):
        rows.append([C*np.sin(Th-beta)/np.sin(Psi-Th) for Th in np.linspace(.23,np.pi+.05,6)])
    R=np.abs(np.array(rows)); print('  N*interior envelope over a 7x6 grid of (inner phase,outer phase): min %.3f median %.3f max %.3f'%(R.min(),np.median(R),R.max()))
    # verify matching formula once by direct solve
    Psi,Th=.7,1.9; A=np.array([[np.sin(Th),-np.sin(Psi)],[-2*np.sin(Th)+nu*np.cos(Th),2*np.sin(Psi)-nu*np.cos(Psi)]]); sol=np.linalg.solve(A,[j,s]); print('  direct solve A_-:',sol[1],' formula',C*np.sin(Th-beta)/np.sin(Psi-Th))
    cen=lambda A,H2: A*nu*np.sqrt(1+nu**2)/(3*H2)
    N=1.08e31; Am=C/2
    print('  centre value for envelope C/2N: quoted model (HL=2.5e-31,N=1.08e31):%.2e ; eps_true=0.17/N: %.2f'%(cen(Am/N,2.5e-31**2),cen(Am,0.34)),'; e-folds from wall to chi~1: %.1f AdS lengths'%(0.5*np.log(N/Am)))
    kk_=lambda z: mp.re(mp.besselk(1j*nu,z)); 
    zs=np.linspace(3,.02,400); v=[kk_(z) for z in zs]; i=[i for i in range(399) if v[i]*v[i+1]<0][0]; z0=mp.findroot(kk_,(zs[i],zs[i+1]),solver='anderson')
    print('  Dirichlet-wall interior growth rate gamma L =',mp.nstr(z0,8),'; time for 1/N -> 1: ln N/gamma = %.0f L/c'%(np.log(N)/z0))
