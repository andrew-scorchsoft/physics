"""(1) mean law is exactly GR for conserved sources; (2) positivity scan of (C1); (3) lower bounds; (4) SI numbers."""
import numpy as np, method_a_projectors as A
from math import pi
rng=np.random.default_rng(3); eta=np.diag([-1.,1,1,1])
# (1) argmin over h of (G(h)-kT)D(G(h)-kT): G=kT exactly, any nondegenerate kernel
w,k=1.3,.8
worst=0
for al,be,c1 in [(1,.2,1),(3,-5,20),(.1,.02,.1)]:
    b,s=A.basis(w,k); m,_=A.M(w,k,al,be,c1); E=np.diag([s/-2]*5+[s]); t=rng.normal(size=6)
    h=np.linalg.solve(E@m@E,E@m@t); worst=max(worst,np.abs(E@h-t).max())
print('(1) max |<G>-kappa T| =',worst)
# (2) 10x10 positivity of (C1)
iu=[(i,j) for i in range(4) for j in range(i,4)]
def lam(al,be,c1):
    D=A.D2inv(al,be,c1); B=[]
    for i,j in iu: x=np.zeros((4,4)); x[i,j]=x[j,i]=1 if i==j else 2**-.5; B.append(x)
    return np.linalg.eigvalsh([[np.einsum('mn,mnrs,rs',x,D,y) for y in B] for x in B])[0]
bad=0
for _ in range(4000):
    a,b,c=rng.uniform(-1,1,3); pred=a>0 and c>0 and a>4*b
    bad+= (lam(a,b,c)>1e-12)!=pred
print('(2) mismatches with alpha>0,c1>0,alpha>4beta:',bad,'of 4000')
# transverse-only positivity on timelike p (what pair creation sees)
def lt(a,b,c): return min(np.linalg.eigvalsh(A.M(1.,x,a,b,c)[0])[0] for x in np.linspace(.01,.995,60))
bad=0
for _ in range(1500):
    a,b,c=rng.uniform(-1,1)*1.,rng.uniform(-1,1),rng.uniform(-3,1); 
    if a<0: continue
    pred=c>-1 and a>3*b; got=lt(a,b,c)>0; bad+= pred and not got
print('    alpha>3beta, c1>=-1 sufficient on transverse timelike sector; violations:',bad)
# (3) bounds: Gamma >= A kappa L^6/(36 pi^3) for every sampled coupling, and TT-only bound
r=[]
for _ in range(60):
    a=10**rng.uniform(-3,3); b=a*(.249-10**rng.uniform(-3,3)); c=10**rng.uniform(-3,3); g=A.analytic(a,b,c,1.,1.); r.append(((g[0]+g[1])/(1/(40*pi)/(36*pi**3)),(g[2]+g[3])/(1/(40*pi)/(42*pi**3))))
print('(3) min ratio to kernel-independent floor (rate, power):',np.min(r,axis=0),' must be >=1')
# (4) numbers
GeV=1.602176634e-10; hbar=1.054571817e-34; c=2.99792458e8; hbarc=hbar*c
tr=(GeV/hbarc)**3*(GeV/hbar); tp=tr*GeV                      # GeV^4 -> m^-3 s^-1 ; GeV^5 -> W m^-3
GN=6.70883e-39; kap=8*pi*GN; amin=1/3.3e-67; H0=67.9e3/3.0857e22; rho=3*H0**2/(8*pi*6.6743e-11)*c*c
crit=rho*H0; print('kappa GeV^-2',kap,' critical rho c^2 H0 W/m^3 =',crit)
print('alpha=1/3.3e-67 (paper bound), beta=0, c1->0+ (least decoherence allowed): L, Gam_h, Gam_dec /m3/s, P_h, P_dec W/m3, floor any kernel')
for n,L in [('0.1 eV',1e-10),('1 eV',1e-9),('10 eV',1e-8),('1 keV',1e-6),('1 MeV',1e-3),('1 GeV',1.),('1 TeV',1e3)]:
    g=A.analytic(amin,0,0,kap,L); print(n.rjust(7),*['%.2e'%x for x in (g[0]*tr,g[1]*tr,g[2]*tp,g[3]*tp,kap*L**7/(40*pi*42*pi**3)*tp)])
print('cutoff where P_dec = rho_c H0: %.2f eV'%(1e9*(crit/(A.analytic(amin,0,0,kap,1.)[3]*tp))**(1/9)))
print('cutoff where kernel-independent floor = rho_c H0: %.1f eV'%(1e9*(crit/(kap/(40*pi*42*pi**3)*tp))**(1/7)))
