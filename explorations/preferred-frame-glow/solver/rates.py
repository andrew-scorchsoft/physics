"""Total vacuum rate and power with total pair energy w < Lam in the frame n. Closed form / quadrature (formulas.py)
against Monte Carlo over the two photon momenta with the explicit matrices of direct.py. Units: Lam=1, R=int d^3k1 d^3k2."""
import numpy as np, formulas as F, direct as Q, sys, json
from scipy.integrate import dblquad,quad
pi=np.pi
def coeffs(c1):
    """model C, photons. Rate = Lam^4/alpha*a4 + (kap^2 alpha/4) Lam^8*b8 ; power uses 4/5 and 8/9"""
    pre=1/(2*pi)**4/(40*pi)
    J=4*pi*quad(lambda x:x*x*(1-x*x)/(1+c1*x*x),0,1)[0]/4
    a4=pre*(3*(pi/3)+2*J); b8=pre*(3*4*pi/105+2*4*pi/8*(2/15+2*c1/35))
    return a4,b8
def grid(model,al,be,c1,kap,kind='photon',m=0,Lam=1.,power=False,smin=0):
    """Gauss-Legendre in w and k/w"""
    x,wx=np.polynomial.legendre.leggauss(400); x=(x+1)/2; wx=wx/2
    lo=max(2*m,np.sqrt(smin)); w=lo+(Lam-lo)*x; tot=0
    for wi,ww in zip(w,wx*(Lam-lo)):
        km=np.sqrt(max(wi*wi-max(4*m*m,smin),0)); k=km*x
        f=F.dens_photon(wi,k,al,be,c1,kap,model) if kind=='photon' else F.dens_dirac(wi,k,m,al,be,c1,kap,model)
        tot+=ww*np.sum(wx*km*4*pi*k*k*f)*(wi if power else 1)
    return tot/(2*pi)**4
def mc(model,n,al,be,c1,kap,seed=1,power=False):
    """sample k1,k2; w<1. returns rate, error, and energy histograms for the metric-noise and decoherence parts"""
    r=np.random.default_rng(seed); vals=[]; H=np.zeros((3,20)); 
    for _ in range(n):
        while True:
            e1,e2=r.random(2)
            if e1+e2<1: break
        d=r.normal(size=(2,3)); d/=np.linalg.norm(d,axis=1)[:,None]
        k1=np.r_[e1,e1*d[0]]; k2=np.r_[e2,e2*d[1]]; P=k1+k2
        wt=.5*(4*pi)**2*e1**2*e2**2*.5/((2*pi)**6*4*e1*e2)      # area .5, identical photons .5
        A=Q.amps_photon(k1,k2); out=[]
        N1=Q.noise(P,al,be,c1,0,model)[0]; N2=Q.noise(P,al,be,c1,kap,model)[0]-N1
        s=P[0]**2-P[1:]@P[1:]
        a=[sum(z@N@z for z in A)*wt for N in (N1,N2)]
        Qm=Q.noise(P,1,0,0,1,'cov')[0]-Q.noise(P,1,0,0,0,'cov')[0]    # alpha=1 decoherence=1/4 per channel
        a.append(sum(z@Qm@z for z in A)*wt*4/s)                    # least noise kap/s, kap=1
        vals.append(a)
        for j in range(3):
            H[j,int(e1*20)]+=a[j]/n; H[j,int(e2*20)]+=a[j]/n
    v=np.array(vals); return v.mean(0),v.std(0)/np.sqrt(n),H
if __name__=="__main__":
    print("photons, w<Lam=1, alpha=1, kap=2: [metric noise, decoherence, least-noise floor]")
    for model,c1 in (('C',.01),('C',1.),('A',1.)):
        v,e,H=mc(model,6000,1,.1,c1,2.)
        g1=grid(model,1,.1,c1,1e-9); g2=grid(model,1,.1,c1,2.)-g1
        a,b=coeffs(c1); fl=8*pi*0+ (1/(8*pi))*4*pi*(2/15)/6/(2*pi)**4
        print(f"  {model} c1={c1}: MC",np.array2string(v,precision=3),"+-",np.array2string(e,precision=1)," quadrature",f"{g1:.3e} {g2:.3e}  floor {fl:.3e}", "" if model=='A' else f" closed {a:.3e} {b:.3e}")
        if model=='C': np.save(sys.path[0]+f"/spec_c1_{c1}.npy",H)
    print("divergence: photon pairs with 1<s<2 only, decoherence off/on, w<Om (alpha=1,kap=2,c1=1)")
    # helicity-2 only: exact integral 4pi*int ds/2 int k^2dk/w
    for Om in (10,100,1000):
        S=np.linspace(1,2,401); L=lambda s:(Om*np.sqrt(Om*Om-s)-s*np.log((Om+np.sqrt(Om*Om-s))/np.sqrt(s)))/2
        f=4*pi*.5*L(S)*2*F.W_photon(S)*(1/S**2+1)/(2*pi)**4
        fv=0
        for s,ws in zip(S,np.gradient(S)):
            k=np.sqrt(Om*Om-s)*np.linspace(0,1,2001); w=np.sqrt(k*k+s)
            NT,NV,N0,_=F.kernels(w,k,1,.1,1.,2.,'A'); g=k*k/(2*w)*4*pi*F.W_photon(s)
            fv+=ws*np.array([np.trapezoid(g*2*NV,k),np.trapezoid(g*N0,k)])/(2*pi)**4
        print(f"  Om={Om}: helicity 2 {np.trapezoid(f,S):.3e}, helicity 1 {fv[0]:.3e}, helicity 0 (model A) {fv[1]:.3e}")
