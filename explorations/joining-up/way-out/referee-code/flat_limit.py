"""Referee's check of the section 3 table and of the k^4 drag law.  Uses only headline.py's sky and constants."""
import numpy as np, io, contextlib
with contextlib.redirect_stdout(io.StringIO()): import headline as h
from scipy.optimize import brentq
def st(q): return q**6*(1+6*(1-q)+21*(1-q)**2)
u,wu=np.polynomial.legendre.leggauss(240)
def rate(facw,E,scale):                         # photons: (G/4pi^3) int_E dw int_0^{4E(w-E)} s ds fac(s,w)
    lw=np.linspace(np.log(1e-5*(E+scale)),np.log(300*(E+scale)),160); d=np.exp(lw); w=E+d; out=[]
    for W,D in zip(w,d):
        top=4*E*D; a,b=np.log(max(top*1e-30,1e-12)),np.log(min(top,1e8)); s=np.exp((b-a)/2*u+(a+b)/2); out.append(((b-a)/2*wu*s*s*facw(s,W)).sum())
    return h.G/(4*np.pi**3)*np.trapezoid(np.array(out)*d,lw)
def worst(facw,scale,pts=14):
    r=[]
    for e in np.geomspace(scale*3e-3,scale*10,pts):
        r.append(h.unit*sum(a*rate(facw,e*(1+x),scale)*(1+x)**-3/h.H(x) for x,a in zip(h.z[::3],h.wz[::3]/h.wz[::3].sum()))/h.sky(e))
    return max(r)
if __name__=="__main__":
    for L in (40e-6,10e-6,1e-6):
        kap=h.hc/L
        def flat(it):
            def f(s,w):
                y=1j*w/it; gg=st(kap/(kap-1j*np.sqrt(s)))*(1-5*y)/(1-y)**5; return abs(gg)+gg.imag
            return f
        l=brentq(lambda l:np.log(worst(flat(10**l),10**l)),1,7,xtol=.02); print("flat law, 1/kap=%.0e m: 1/tau <= %.1e eV"%(L,10**l),flush=True)
        if L<5e-6: continue
        def drag(Es):
            def f(s,w):
                gg=st(kap/(kap-1j*np.sqrt(s))); x=s/kap**2; D=(np.sqrt(np.maximum(w*w-s,0))/Es)**4*np.sqrt(x)/(1+x)-gg.imag
                D=np.maximum(D,-gg.imag); return np.maximum(np.sqrt(D*D+abs(gg)**2)-D,2*abs(gg.imag)-2*D)
            return f
        l=brentq(lambda l:np.log(worst(drag(10**l),10**l)),1,7,xtol=.02); print("k^4 drag law, 1/kap=%.0e m: E <= %.1e eV"%(L,10**l),flush=True)
