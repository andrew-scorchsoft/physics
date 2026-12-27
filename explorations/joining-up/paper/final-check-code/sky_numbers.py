"""Final check of section 6's numbers. Written from the paper's formulas; shares no code with the other folders.
The two published sky fits are retyped (Gruber et al. 1999 above 3 keV; Fermi LAT 2015 model A above 100 MeV).
hbar=c=1, eV. Light pairs per d4P/(2pi)^4: G s f, f=|g|+Im g. Photons: j(E)=G/(4 pi^3) int dw int_0^{4E(w-E)} ds s f.
Least delay and Proposition 4 are solved through the dual, so every printed delay is a true lower bound on its grid."""
import numpy as np
from scipy.optimize import minimize, brentq
hbc=1.973269804e-7; hb=6.582119569e-16; G=1/1.220890e28**2; Mpc=3.0856776e22/hbc
H0=67.4e3/299792458/Mpc; H=lambda z:H0*np.sqrt(.315*(1+z)**3+.685)
CONV=2.99792458e10/(4*np.pi)/(hbc*100)**3
zz=np.linspace(0,1,21); zw=np.full(21,.05); zw[1:-1:2]*=4/3; zw[2:-1:2]*=2/3; zw[[0,-1]]/=3      # Simpson
ZW=zw*(1+zz)**-3/H(zz)*CONV
def sky(E):
    k=E/1e3
    if E<6e4: return 7.877*k**-.29*np.exp(-k/41.13)/k/1e3
    if E<1e8: x=k/60; return (.0259*x**-5.5+.504*x**-1.58+.0288*x**-1.05)/k/1e3
    return .95e-13*(E/1e8)**-2.32*np.exp(-E/279e9)
# ---- 0.7 MeV
def sharp(E0,W,L,path):
    t=0
    for z,q in zip(zz,ZW):
        E=E0*(1+z)
        if E>=W: continue
        w=E+(W-E)*np.linspace(0,1,801)[1:]; hi=np.minimum(4*E*(w-E),(hbc/L)**2); lo=np.minimum(w/path,hi)
        t+=q*G/(4*np.pi**3)*np.trapezoid((hi**2-lo**2)/2,w)
    return t
def top(L,path=100*Mpc):
    r=lambda lW:np.log(max(sharp(e,np.exp(lW),L,path)/sky(e) for e in np.exp(lW)*np.geomspace(.004,.95,60)))
    return np.exp(brentq(r,np.log(1e5),np.log(1e7)))
# ---- the dual:  max c.x, 0<=x<=1, sum_j A_ij x_j^2/2 <=1
def dual(c,A):
    keep=A.max(1)>0; A=A[keep]
    def D(l):
        lam=np.exp(l); a=lam@A; x=np.where(a>c,c/np.maximum(a,1e-300),1.); return lam.sum()+np.sum(c*x-a*x*x/2), lam*(1-(A@(x*x))/2)
    best=None
    for s in (-8,-4,0):
        m=minimize(D,np.full(len(A),float(s))+np.log(c.sum()/len(A)),jac=True,method='L-BFGS-B',options=dict(maxiter=20000,maxfun=40000,ftol=1e-13,gtol=1e-10))
        if best is None or m.fun<best.fun: best=m
    return best.fun
def prop3(L,K,nw=400,ne=60):
    ed=np.geomspace(K*2e-3,K*2e3,nw+1); E0=np.geomspace(max(3e3,K*2e-3),K*30,ne); A=np.zeros((ne,nw))
    for i,e in enumerate(E0):
        for z,q in zip(zz,ZW):
            E=e*(1+z)
            for a in (1/6,.5,5/6):
                w=ed[:-1]+a*np.diff(ed); h=np.clip(4*E*(w-E),0,(hbc/L)**2); A[i]+=np.diff(ed)/3*q*G/(4*np.pi**3)*h*h/2/sky(e)
    c=(1/ed[:-1]-1/ed[1:])*K; return 2/np.pi*(c.sum()-dual(c,A))/K*hb
# ---- Proposition 4: most that g(iM gam,iM gam v) can be at every boost in a window. Along a ray s=(w/gam)^2.
def prop4(g1,g2,L=40e-6,ell=1e-3,nu=60,ng=None,ne=40):
    """max over laws of min over boosts, solved both ways round (cvxpy): the solver's primal and dual agree at the optimum"""
    import cvxpy as cp
    M=hbc/ell; mm=hbc/L; ng=ng or max(16,int(5*np.log(g2/g1)))
    ue=np.linspace(np.log(2e-3*M),np.log(mm),nu+1); ge=np.linspace(np.log(g1),np.log(g2),ng+1); u=np.exp((ue[1:]+ue[:-1])/2); g=np.exp((ge[1:]+ge[:-1])/2)
    s=(u*u)[:,None]*np.ones((1,ng)); w=u[:,None]*g[None]; dV=2*s*w*np.diff(ue)[:,None]*np.diff(ge)[None]
    E0=np.geomspace(max(3e3,3e-2*M*g1),min(8.2e11,3*mm*g2),ne); A=np.zeros((len(E0),nu,ng))
    for i,e in enumerate(E0):
        for z,q in zip(zz,ZW): E=e*(1+z); A[i]+=q*G/(4*np.pi**3)*dV*s*(s<4*E*(w-E))/sky(e)
    p=2/np.pi*np.diff(np.arctan(np.exp(ue)/M)); free=1-p.sum(); x=cp.Variable((nu,ng)); t=cp.Variable()
    con=[x>=0,x<=1,t<=p@x]+[cp.sum_squares(cp.multiply(np.sqrt(A[i]/2),x))<=1 for i in range(len(E0)) if A[i].max()>0]
    pr=cp.Problem(cp.Maximize(t),con); pr.solve(solver='CLARABEL'); return free,free+pr.value
# ---- laws written by hand: f(w,s) -> flux, ionisation
def flux(f,E0,wmax,ns=500,nw=500,smin=1e-12):
    t=np.zeros(len(E0))
    for i,e in enumerate(E0):
        for z,q in zip(zz,ZW):
            E=e*(1+z); w=E+np.geomspace(E*1e-6,wmax,nw); x=np.linspace(np.log(smin),0,ns); s=np.minimum(4*E*(w-E),w*w)[:,None]*np.exp(x)[None]
            t[i]+=q*G/(4*np.pi**3)*np.trapezoid(np.trapezoid(s*s*f(w[:,None],s),x,axis=1),w)
    return t
def sound(a,cs,n=8):
    a=a/hbc
    def f(w,s): g=((1-1j*a*np.sqrt(w*w*(1/cs**2-1)+s))*(1-1j*a*np.sqrt(s)))**-n; return abs(g)+g.imag
    return f
def tuned(top_eV,L=10e-6):
    kap=hbc/L; from math import comb
    def f(w,s):
        h=kap/(kap-1j*np.sqrt(s)); g1=h**6*sum(comb(5+j,j)*(1-h)**j for j in range(3)); x=1j*w/top_eV
        g=g1*(1-5*x)/(1-x)**5; return abs(g)+g.imag
    return f
def sigH(E):                                   # exact hydrogen ground state
    e=np.sqrt(np.maximum(E/13.6057-1,1e-12)); return 6.304e-18*(13.6057/E)**4*np.exp(4-4*np.arctan(e)/e)/(1-np.exp(-2*np.pi/e))
def ion(a,cs):
    E=np.geomspace(13.6058,2000,45); I=flux(sound(a,cs),E,max(3e3,300*hbc/a*cs*10)); return 4*np.pi*np.trapezoid(I*sigH(E)*E,np.log(E))
def worst(f,wmax,E): I=flux(f,E,wmax); r=I/np.array([sky(e) for e in E]); return r.max(),E[r.argmax()]
if __name__=="__main__":
    for L in (52e-6,40e-6): W=top(L); print(f"unfiltered light, 1/s^.5 > {L*1e6:.0f} um: total pair energy {W:.3g} eV, boost {W/(hbc/L):.2g}",flush=True)
    for L,K in ((40e-6,6e5),(52e-6,8e5),(10e-6,1.3e5)): print(f"Prop 3 least delay, {L*1e6:.0f} um: {prop3(L,K):.3g} s; finer {prop3(L,K,800,90):.3g} s",flush=True)
    d=1e-28; print(f"tuning: 1e-28 s x 3e4 eV/hbar = {d*3e4/hb:.2e};  at 2e-4 eV {d*2e-4/hb:.1e}")
    for t in (2e4,2.5e4,3e4,4e4): print(f"tuned filter hbar/tau={t:.2g}: worst glow/sky above 3 keV = %.2f at %.2g eV"%worst(tuned(t),200*t,np.geomspace(3e3,2e6,30)),flush=True)
    for a,cs in ((.65e-9,.1),(1e-9,.1),(1.5e-9,.1),(34e-9,.99998),(40e-9,.99998),(44e-9,.99998)):
        print(f"sound a={a*1e9:.2f} nm cs={cs}: ionises H at {ion(a,cs):.2e}/s; Newton short by {32*a/np.pi/1e-3:.2e} at 1 mm; worst glow/sky above 3 keV %.1e at %.2g eV"%worst(sound(a,cs),1e6,np.geomspace(3e3,1e5,12)),flush=True)
    for c in (1e9,1e10,1e12,1e13,1e14,1e15): f,v=prop4(c/3.5,c*3.5); print(f"Prop 4, window {c:.0e} x/ 3.5: the most it can be at every boost there: {v:.3f}",flush=True)
    for a,b in ((1e12,1e16),(7e11,1e16)): f,v=prop4(a,b); print(f"Prop 4, all boosts {a:.0e}..{b:.0e}: some boost is at or below {v:.4f} (floor from beyond 40 um {f:.4f})",flush=True)
