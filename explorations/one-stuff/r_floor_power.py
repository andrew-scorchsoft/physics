"""D263 R-FLOOR. Least helicity-0 power, relative to Einstein's quadrupole power,
for unit mean speed ubar=1 (divide by ubar/c). Units GM=a=mu=1, so B=GM/r=1/r.
P_0/P_E >= K(e)/ubar,  K = 2<(d/dt c.X)^2>/<(d/dt sigma_TT)^2>.
c.X = v^2/2 + g2 (v.k)^2 + g3 B + g4 B (n.k)^2,  B=1/r.
Static spherical bodies: 1/2+g2/3+g3+g4/3=0 (active mass = energy)."""
import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.optimize import brentq, minimize_scalar

def orbit(e,N=20000):
    E=(np.arange(N)+.5)*2*np.pi/N; r=1-e*np.cos(E); w=r/N      # dt weight
    s=np.sqrt(1-e*e)
    x=np.array([np.cos(E)-e,s*np.sin(E),0*E]); v=np.array([-np.sin(E),s*np.cos(E),0*E])/r
    acc=-x/r**3; rd=e*np.sin(E)/r
    dvv=np.einsum('it,jt->ijt',acc,v); dvv=dvv+dvv.transpose(1,0,2)
    xv=np.einsum('it,jt->ijt',x,v); xx=np.einsum('it,jt->ijt',x,x)
    dnn=(xv+xv.transpose(1,0,2))/r**3-3*rd*xx/r**4             # d/dt (n n / r)
    dB=-rd/r**2
    return w,dvv,dnn,dB

def tt(M): # split into trace and traceless
    t=np.einsum('iit->t',M); return t,M-np.eye(3)[:,:,None]*t/3
def K(e):
    w,dvv,dnn,dB=orbit(e)
    dt,dS=tt(dvv-dnn)                     # d/dt of total stress = half the third derivative of I
    PE=.4*np.sum(w*np.einsum('ijt,ijt->t',dS,dS))
    a=np.sum(w*dt**2)
    trace=2*a/4/PE                        # c.X = T_ii/2
    # basis on (iso part, traceless part): angular mean of (p+S_kk)^2 = p^2+(2/15)S:S
    tv,Sv=tt(dvv); tn,Sn=tt(dnn)
    def vec(p,S): return np.concatenate([np.sqrt(w)*p]+[np.sqrt(2/15*w)*S[i,j] for i in range(3) for j in range(3)])
    z=np.zeros_like(dS)
    iso=vec(tv/2,z)
    V=vec(tv/3,Sv); Bn=vec(tn/3,Sn); Bd=vec(dB,z)
    # conserved source: g2=-1/2+lam, g3=-1/2, g4=-g2
    y0=iso-.5*Bd-.5*(V-Bn); d=V-Bn
    lam=-(y0@d)/(d@d) if d@d>0 else 0; cons=2*np.sum((y0+lam*d)**2)/PE
    # free nonlinear couplings with the static-body condition
    y0=iso-.5*Bd; D=np.array([V-Bd/3,Bn-Bd/3]).T
    s,*_=np.linalg.lstsq(D,-y0,rcond=None); gen=2*np.sum((y0+D@s)**2)/PE
    return trace,cons,gen,lam,s
if __name__=="__main__":
    f=lambda e:(1+73/24*e*e+37/96*e**4)
    print(" e     K_trace   closed form  K_conserved  K_free    lam   g2,g4")
    for e in [1e-4,.0877775,.274,.3,.6171340,.606,.8]:
        t,c,g,l,s=K(e); print("%.4f %.4e %.4e  %.4e  %.4e %.3f"%(e,t,(5/64)*(e*e+e**4/4)/f(e),c,g,l),s)
    D=K(.0877775);H=K(.617134)
    # one-sided 95% room for extra power, Einstein's tensor part fixed. Flat prior, extra>=0
    from scipy.stats import norm
    def ul(m,s): z=norm.cdf(-m/s); return m+s*norm.ppf(z+.95*(1-z))
    lims={'DP':ul(-3.7e-5,6.3e-5),'HT WH16':ul(-.0017,.0016),'HT zero-centred 0.0025':ul(0,.0025)}
    print(lims)
    for n,q in [('DP',D),('HT WH16',H),('HT zero-centred 0.0025',H)]:
        print(n,"ubar/c > trace %.2f conserved %.2f free %.2f"%tuple(x/lims[n] for x in q[:3]))
    # tensor strength a2 free (same for both), joint chi2 in x=c/ubar
    for i,nm in enumerate(['trace','conserved','free']):
        def chi(x):
            fn=lambda a:((a+D[i]*x-.999963)/6.3e-5)**2+((a+H[i]*x-.9983)/.0016)**2
            return minimize_scalar(fn,bracket=(.9,1)).fun
        xs=np.linspace(0,2,20001); L=np.exp(-.5*np.array([chi(x) for x in xs])); C=np.cumsum(L)/L.sum()
        print("tensor strength free,",nm,": ubar/c > %.2f"%(1/xs[np.searchsorted(C,.95)]))
