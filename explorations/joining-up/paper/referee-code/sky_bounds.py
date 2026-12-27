"""Referee's own code (unrefereed). Shares nothing with the authors' scripts except the published sky fits, retyped.
hbar=c=1, eV. Convex programmes in cvxpy.
(a) glow rate G s f d4P/(2pi)^4 -> photons j(E)=G/(4pi^3) int dw int_0^{4E(w-E)} ds s f
1. Highest total pair energy for f=1 up to pair mass 1/52um, pairs forming within 100 Mpc.
2. Prop 3: least delay, filter of frequency.     3. Wavelength-dependent filters: least T(v)-independent delay, worst ray.
4. Prop 4: the most g(iM gam, iM gam v) can be, for every gam in a window, 1/M=1mm, pull on light trusted only to 40 um.
"""
import numpy as np, cvxpy as cp, sys
hbc=1.973269804e-7; hb=6.582119569e-16; G=1/1.220890e28**2; cc=2.99792458e10
Mpc=3.0856776e22/hbc; H0=67.4e3/299792458/Mpc
Hz=lambda z:H0*np.sqrt(.315*(1+z)**3+.685)
def sky(E):                       # photons/(cm2 s sr eV); X/gamma rays only, nothing below 3 keV
    k=E/1e3
    if E<3e3: return np.inf
    if E<6e4: return 7.877*k**-.29*np.exp(-k/41.13)/k/1e3
    if E<1e8: x=k/60; return (.0259*x**-5.5+.504*x**-1.58+.0288*x**-1.05)/k/1e3
    return .95e-13*(E/1e8)**-2.32*np.exp(-E/279e9)
def uv(E):                        # the notes' rounded levels, for the comparison only
    x=np.log10([1e-3,1e-2,.1,1,3,13,100,1000,3000]);y=np.log10([100.,20,10,20,10,10,1,.5,.3])
    return 10**np.interp(np.log10(E),x,y)*1e-13/1.602177e-19/E**2
bud=lambda E:sky(E) if E>=3e3 else uv(E)
zn,zw=np.polynomial.legendre.leggauss(10);zn=(zn+1)/2;zw=zw/2
conv=cc/(4*np.pi)/(hbc*100)**3
def flux_sharp(E0,W,L,path=None):
    """f=1 for sqrt(s)<1/L, w<W, pair formation length 2w/s? we use gamma/sqrt(s)=w/s < path"""
    tot=0
    for z,q in zip(zn,zw):
        E=E0*(1+z); 
        if E>=W: continue
        w=np.linspace(E,W,1500)[1:]; hi=np.minimum(4*E*(w-E),(hbc/L)**2)
        lo=np.minimum(w/path,hi) if path else 0
        tot+=q*(1+z)**-3/Hz(z)*G/(4*np.pi**3)*np.trapezoid((hi**2-lo**2)/2,w)
    return tot*conv
def part1():
    for L in (52e-6,):
        lo,hi=1e4,1e8
        for _ in range(40):
            m=np.sqrt(lo*hi); r=max(flux_sharp(e,m,L,100*Mpc)/bud(e) for e in m*np.geomspace(.003,.98,40))
            lo,hi=(m,hi) if r<1 else (lo,m)
        print(f"1. f=1 up to 1/{L*1e6:.0f}um: sky passed at pair energy {lo:.2e} eV, boost {lo/(hbc/L):.1e}")
def amat(E0,wed,s2max,gam=None,ged=None):
    """per-cell coefficient of f in flux/budget. No gam: cells in w with s integrated. With ged: cells (w,ln gam)."""
    nw=len(wed)-1
    if gam is None:
        A=np.zeros((len(E0),nw))
        for i,e in enumerate(E0):
            for z,q in zip(zn,zw):
                E=e*(1+z)
                for a in (.1127,.5,.8873):
                    w=wed[:-1]+a*np.diff(wed); h=np.clip(4*E*(w-E),0,s2max); wt={.1127:5/18,.5:8/18,.8873:5/18}[a]
                    A[i]+=wt*np.diff(wed)*q*(1+z)**-3/Hz(z)*G/(4*np.pi**3)*h**2/2*conv/bud(e)
        return A
    ng=len(ged)-1; w=np.sqrt(wed[1:]*wed[:-1])[:,None]; g=np.exp((ged[1:]+ged[:-1])/2)[None,:]
    s=(w/g)**2; ds=2*s*np.diff(ged)[None,:]; A=np.zeros((len(E0),nw,ng))
    for i,e in enumerate(E0):
        for z,q in zip(zn,zw):
            E=e*(1+z); A[i]+=np.diff(wed)[:,None]*ds*q*(1+z)**-3/Hz(z)*G/(4*np.pi**3)*s*((s<4*E*(w-E))&(s<s2max))*conv/bud(e)
    return A
def solve(p):
    for s in ("CLARABEL","ECOS","SCS"):
        try:
            v=p.solve(solver=s)
            if p.status in("optimal","optimal_inaccurate"): return v
        except Exception as ex: pass
    return np.nan
def part2(L=40e-6,K=6e5):
    for nw,ne in ((250,40),(500,60)):
        wed=np.geomspace(K*3e-3,K*3e3,nw+1); E0=np.geomspace(K*2e-3,K*30,ne); A=amat(E0,wed,(hbc/L)**2)
        c=(1/wed[:-1]-1/wed[1:])*K; x=cp.Variable(nw)      # x=sqrt(2f) in [0,1]; f=x^2/2
        cons=[x>=0,x<=1]+[cp.sum_squares(cp.multiply(np.sqrt(A[i]/2),x))<=1 for i in range(ne) if A[i].max()>0]
        v=solve(cp.Problem(cp.Maximize(c@x),cons)); T=2/np.pi*(c.sum()-v)/K*hb
        print(f"2. Prop 3, {L*1e6:.0f}um, grid {nw}x{ne}: least T = {T:.3e} s (tail beyond grid adds <= {2/np.pi/wed[-1]*hb:.1e})",flush=True)
def part3(L=40e-6,K=6e5):
    for nw,ng,ne in ((60,45,22),(90,70,30)):
        wed=np.geomspace(K*3e-2,K*1e3,nw+1); ged=np.linspace(np.log(K/(hbc/L))-1.5,np.log(K/(hbc/L))+7,ng+1)
        E0=np.geomspace(K*1e-2,K*20,ne); A=amat(E0,wed,(hbc/L)**2,1,ged).reshape(ne,-1)
        w=np.sqrt(wed[1:]*wed[:-1]);g=np.exp((ged[1:]+ged[:-1])/2); inside=(w[:,None]/g[None,:]<hbc/L).astype(float)
        c=(1/wed[:-1]-1/wed[1:])*K; x=cp.Variable((nw,ng)); t=cp.Variable()
        cons=[x>=0,x<=1]+[cp.sum_squares(cp.multiply(np.sqrt(A[i]/2),cp.vec(x,order='C')))<=1 for i in range(ne) if A[i].max()>0]
        cons+=[t>=c@cp.multiply(inside[:,j],1-x[:,j]) for j in range(ng)]
        v=solve(cp.Problem(cp.Minimize(t),cons)); print(f"3. g(w,k), {L*1e6:.0f}um, grid {nw}x{ng}x{ne}: least T = {2/np.pi*v/K*hb:.3e} s",flush=True)
def part4(L=40e-6,Mlen=1e-3):
    M=hbc/Mlen; mm=hbc/L; tail=2/np.pi*np.arctan(M/mm)
    print(f"4. 1/M=1mm: share of the average beyond pair mass 1/{L*1e6:.0f}um (untouched by the sky) = {tail:.4f}")
    for gc in (1e6,1e8,1e9,1e10,1e11,1e12,1e13,1e14,1e15):
        nu,ng=70,24; ued=np.linspace(np.log(1e-3*M),np.log(mm),nu+1); ged=np.linspace(np.log(gc)-1.25,np.log(gc)+1.25,ng+1)
        mu=np.exp((ued[1:]+ued[:-1])/2); g=np.exp((ged[1:]+ged[:-1])/2)
        w=mu[:,None]*g[None,:]; s=(mu**2)[:,None]*np.ones((1,ng))
        E0=np.geomspace(max(3e3,1e-2*M*gc),max(1e4,mm*gc*3),26); A=np.zeros((len(E0),nu,ng))
        for i,e in enumerate(E0):
            if not e<5e11: continue
            for z,q in zip(zn,zw):
                E=e*(1+z)       # dw ds = |J| dlnmu dlng: w=mu g,s=mu^2 -> 2 mu^2 * w
                A[i]+=2*s*w*np.diff(ued)[:,None]*np.diff(ged)[None,:]*q*(1+z)**-3/Hz(z)*G/(4*np.pi**3)*s*(s<4*E*(w-E))*conv/bud(e)
        p=2/np.pi*(np.arctan(np.exp(ued[1:])/M)-np.arctan(np.exp(ued[:-1])/M)); low=2/np.pi*np.arctan(1e-3)
        x=cp.Variable((nu,ng)); t=cp.Variable()
        cons=[x>=0,x<=1]+[cp.sum_squares(cp.multiply(np.sqrt(A[i].ravel()/2),cp.vec(x,order='C')))<=1 for i in range(len(E0)) if A[i].max()>0]
        cons+=[t<=tail+low+p@x[:,j] for j in range(ng)]
        v=solve(cp.Problem(cp.Maximize(t),cons)); print(f"   window gam ~ {gc:.0e} (factor 3.5 each way): g(iM gam, iM gam v) can be {v:.4f} for all gam there, at most",flush=True)
if __name__=="__main__":
    part1(); part2(); part2(10e-6,1.3e5); part4(); part3()
