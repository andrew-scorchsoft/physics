"""Referee 3. Continuum side, conformally coupled massless field, D=4 (a mode is |eta| or cos t times a sine or cosine).
A pure state built SJ-style from a quadratic form M on the two real solutions (cos, sin) of one mode has
symmetric part (1/2k) sqrt(det M) M^-1; M proportional to 1 is Bunch-Davies.
(1) Expanding patch, form M=<u,(1+b^2 G G^T)^-1 u>, b=rho/2a: the 'mended' state. M from a Riccati equation. Squeeze = sqrt(ratio of eigenvalues).
(2) SJ state of the global slab |t|<T: M=diag(Q_c,Q_s), and what it gives at mid-slab."""
import numpy as np
from math import pi,sqrt,sin,cos,tan
from scipy.integrate import solve_ivp,quad
def squeeze(b,eps=1e-3,x0=4000.):
    # backward Riccati in x=k|eta| from x=eps (P=0) out to x0, in the solution basis, so the free rotation drops out
    def f(l,y):
        x=np.exp(l); c,s=cos(x),sin(x); M=np.array([[y[0],y[1]],[y[1],y[2]]])
        # solutions chi=(cos x, sin x); dM/dx = [chi chi^T - b^2 M g g^T M]/x^2, g = response of (A,B) to a unit kick = (-sin, cos)
        h=np.array([c,s]); g=np.array([-s,c]); d=(np.outer(h,h)-b*b*np.outer(M@g,M@g))/x**2*x
        return [d[0,0],d[0,1],d[1,1]]
    r=solve_ivp(f,(np.log(eps),np.log(x0)),[0,0,0],method="LSODA",rtol=1e-9,atol=1e-12)
    M=np.array([[r.y[0,-1],r.y[1,-1]],[r.y[1,-1],r.y[2,-1]]]); w=np.linalg.eigvalsh(M); return sqrt(w[1]/w[0]),M
def Q(K,T):
    # int cos^2(Kt)/cos^2 t, int sin^2(Kt)/cos^2 t over |t|<T
    n=max(4000,40*K); t=(np.arange(n)+.5)*T/n; h=2*T/n; c=1/np.cos(t)**2; qc=(np.cos(K*t)**2*c).sum()*h; return qc,2*tan(T)-qc
def slabW(T,t1,t2,th,damp):
    """Re W_SJ of the slab, K=1.., factor exp(-K damp) to sum the series"""
    Kmax=int(12/damp); K=np.arange(1,Kmax+1); q=np.array([Q(k,T) for k in K]); r=np.sqrt(q[:,1]/q[:,0])
    t1,t2,th=(np.atleast_1d(v)[:,None] for v in (t1,t2,th))
    return np.cos(t1[:,0])*np.cos(t2[:,0])/(4*pi**2*np.sin(th[:,0]))*((r*np.cos(K*t1)*np.cos(K*t2)+np.sin(K*t1)*np.sin(K*t2)/r)*np.sin(K*th)*np.exp(-K*damp)).sum(1)
if __name__=="__main__":
    print("(1) patch, mended state: b=rho/2a, squeeze e^(2 alpha) (1 = Bunch-Davies)")
    for b in (.1,.3,1,3,10,30,100,300): print(f"  b={b}: {squeeze(b)[0]:.4f}   with cut-offs moved: {squeeze(b,3e-4,12000.)[0]:.4f}",flush=True)
    print("(2) slab, SJ: amplitude factor sqrt(Q_s/Q_c) of mode K at t=0; Bunch-Davies is 1; odd K limit sqrt(2 tan T/(pi K))")
    for T in (1.2,1.42,1.5,1.56,1.57):
        print(f"  T={T} tanT={tan(T):.1f}:"," ".join(f"K={K}: {sqrt(Q(K,T)[1]/Q(K,T)[0]):.3f}" for K in (1,2,3,4,5)),f"| limit K=1 {sqrt(2*tan(T)/pi):.3f}")
    print("    Re W between two points at t=0, distance 0.75 (Bunch-Davies %.4f):"%(1/(8*pi**2*(1-cos(.75)))))
    for T in (1,1.1,1.2,1.3,1.42,1.5,1.55,1.565): print(f"  T={T} tanT={tan(T):.2f}: {slabW(T,0,0,.75,.02)[0]:.4f}",flush=True)
    print("(3) slab SJ, continuum: variance of the field averaged over all of space at t=0 (mode K=1 only), in units of its Bunch-Davies value:"," ".join(f"tanT={tan(T):.0f}: {sqrt(Q(1,T)[1]/Q(1,T)[0]):.1f}" for T in (1.5,1.56,1.57)))
    rng=np.random.default_rng(4)
    print("(4) slab SJ, continuum, pairs with |t|<0.8 and spacelike distance 0.5-1, mean over the volume measure:",end="")
    for T in (1.3,1.315,1.4,1.42,1.45,1.475,1.5,1.55):
        t=rng.uniform(-.8,.8,(2,400000)); w=(np.cos(t[0])*np.cos(t[1]))**-4.; th=np.arccos(1-2*rng.random(400000)); w*=np.sin(th)        # uniform cos(th) times sin = S^3 measure
        Z=(np.cos(th)-np.sin(t[0])*np.sin(t[1]))/(np.cos(t[0])*np.cos(t[1])); k=np.flatnonzero((Z>cos(1))&(Z<cos(.5)))[:6000]; v=np.concatenate([slabW(T,t[0][q],t[1][q],th[q],.03) for q in np.array_split(k,4)])
        print(f" T={T}: {(v*w[k]).sum()/w[k].sum():.4f}",end="",flush=True)
    print()
