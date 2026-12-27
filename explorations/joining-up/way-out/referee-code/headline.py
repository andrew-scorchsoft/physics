"""Referee's own numbers for section 5.  Shares no code with way-out/scripts.  hbar = c = 1, eV, unless said.
Rate of pairs per d^4P/(2 pi)^4 in light: G s fac(w).  A pair of energy w gives 2 photons flat in 0..w (k ~ w)."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
hb=6.582119569e-16; hc=1.973269804e-7; G=1/1.220890e28**2; Mpc=3.0856776e22/hc; H0=67.4e3/299792458/Mpc
H=lambda z:H0*np.sqrt(.315*(1+z)**3+.685)
def sky(E):                                    # photons/(cm2 s sr eV)
    k=E/1e3
    if E>=1e8: return .95e-7*(E/1e8)**-2.32*np.exp(-E/279e9)/1e6                      # Fermi 1410.3696 model A
    if E>=3e3: return (7.877*k**-.29*np.exp(-k/41.13) if k<60 else .0259*(k/60)**-5.5+.504*(k/60)**-1.58+.0288*(k/60)**-1.05)/k/1e3   # astro-ph/9903492
    nI=10**np.interp(np.log10(E),np.log10([.001,.003,.01,.1,.4,1,2,6,13,100,300,3e3]),np.log10([1000,30,20,10,10,25,15,3,1,1,.3,.35]))      # nW/m2/sr, generous levels
    return nI*1e-9*1e-4/1.602177e-19/E**2
unit=2.99792458e10/(4*np.pi)/(hc*100)**3
z=(np.polynomial.legendre.leggauss(12)[0]+1)/2; wz=np.polynomial.legendre.leggauss(12)[1]/2
def flux(E0,kap,j):                            # j(E)= int dw fac(w) from E up, times G kap^4/(8 pi^3)
    return unit*G*kap**4/(8*np.pi**3)*sum(a*j(E0*(1+x))*(1+x)**-3/H(x) for x,a in zip(z,wz))
Es=np.geomspace(1e-2,5e11,500)
def Kmax(kap,wt):
    f=lambda l:max(flux(e,kap,lambda E:wt*max(10**l-E,0))/sky(e) for e in Es if e<10**l)-1
    return 10**brentq(f,1.5,12,xtol=1e-4)
print("1. SKY.  Pair energies up to K, invariant mass below hbar c/L")
rho=5e17; g4=4*np.pi/3*6.6743e-11*rho
Gam=1.3e-4*1.2478e-12/8834.535/3; Tp=Gam/g4
print(f"   double pulsar: Gamma < {Gam:.2e}/s, T < {Tp:.2e} s")
for L in (52e-6,40e-6,10e-6,1e-6,1.):
    K1,K=Kmax(hc/L,1.),Kmax(hc/L,.5); e=max((e for e in Es if e<K),key=lambda e:flux(e,hc/L,lambda E:.5*max(K-E,0))/sky(e))
    print(f"   L={L:.0e} m: K(full)={K1:.2e} eV, K(half)={K:.2e} eV binds at photon {e:.1e} eV; T >= {hb/4/K:.2e} s; over pulsar limit {hb/4/K/Tp:.1e}")
print("2. HOW GOOD IS wT<=1/4 ?  Real delay kernels, 40 um: least T the sky allows")
kap=hc/40e-6
for n in (2,4,12):
    g=lambda w,T:(1-1j*w*T/n)**-n
    def ex(l):
        T=10**l; top=1e4/T
        def j(E): w=E+np.geomspace(1e-7,1,1500)*top; h=g(w,T); y=abs(h)+h.imag; return np.trapezoid(y,w)+y[0]*(w[0]-E)
        return max(flux(e,kap,j)/sky(e) for e in Es[::12] if e<30/T)-1
    try: l=brentq(ex,-9,-1,xtol=1e-2); print(f"   gamma-{n}: T(1/eV)={10**l:.1e}, {10**l*hb:.1e} s")
    except Exception as x: print("   gamma-%d: %s"%(n,x))
print("3. No positivity: any causal filter with |g2|<=1.  T=(2/pi)int(1-Re g)dw/w^2, 1-Re g>=1-sqrt(2 fac); least T for int fac dw = J")
# minimise int (1-sqrt(2f))/w^2 with int f dw=J, f<=1/2 -> f=1/2 (w/W)^-4 beyond W: J=W/2+W/6=2W/3; T=(2/pi)(int_W (1-(W/w)^2)/w^2)=(2/pi)(2/3)/W
print("   optimum f=(1/2)(W/w)^4 above W: J=2W/3, T=(2/pi)(2/3)/W = %.3f/J  (positive-kernel bound: J=K/2, T=1/(4K)=%.3f/J)"%((2/np.pi)*(2/3)*(2/3),1/8))
for L in (40e-6,10e-6):
    K=Kmax(hc/L,.5); print(f"   L={L:.0e}: J ~ K(half)/2={K/2:.1e} eV: T >~ {hb*(8/9/np.pi)/(K/2):.1e} s (photon-energy dependence of J ignored)")
print("4. LIGHT AVOIDED: order G^2, trace pull, pions, kicks 52 um to 1 m, pair spin 0 left out, filter weight (3/4)^2")
m=1.3498e8; t0=13.8e9*3.156e7/hb; L2=(2*np.log(1/52e-6))**2
def dens(K):
    s=np.zeros(1); M=2*m+(K-2*m)*np.linspace(0,1,400)[1:]**2; c,wc=np.polynomial.legendre.leggauss(40); out=[]
    for y in M:
        w=y/2; q2=w*w-m*m; X=4*m**4/(w*w-q2*c*c)-2*m*m; X=X-(wc/2*X).sum(); ps=.5*(wc/2*X*X).sum()*np.sqrt(q2)/w/(8*np.pi)
        out.append(.5*np.pi/2*(4*np.pi*G)**2*L2/(2*np.pi)**4*ps*4*np.pi*max(K*K-y*y,0)**1.5/3*y)      # int P0 dP0 d3k = y dy d3k
    return np.trapezoid(out,M)/(2*np.pi)**4*t0/(hc*100)**3
print(f"   made below 0.3 GeV: {dens(3e8):.0f} eV/cm3 (glow page: about 40)")
for B in (6e-5,6e-7):
    K=brentq(lambda K:np.log(dens(K)*9/16/B),2.7001e8,3e8); print(f"   budget {B:.0e}: passed at K={K:.4e} eV, so T >= {hb/4/K:.1e} s, {hb/4/K/Tp:.1e} times the pulsar limit")
print("5. GLOW THAT NOBODY SEES: only the critical density (4.8e3 eV/cm3) limits it.  energy = (1/2) G kap^4 K^3/(48 pi^3) t0")
kap=hc/40e-6; K=(4.8e3*(hc*100)**3/(.5*G*kap**4/(48*np.pi**3)*t0))**(1/3)
print(f"   40 um: K <= {K:.1e} eV, T >= {hb/4/K:.1e} s, {hb/4/K/Tp:.0e} times the pulsar limit")
print("6. Item 3 done properly, with the redshift sum: least T over all fac, for each photon energy (best bound kept)")
for L in (40e-6,10e-6,1.):
    kap=hc/L; best=(0,0); K=Kmax(kap,.5)
    for E0 in K*np.geomspace(.05,1.5,40):
        w=np.geomspace(E0,1e4*E0,60001); c=np.zeros_like(w)
        for x,a in zip(z,wz): c+=(w>E0*(1+x))*a*(1+x)**-3/H(x)
        c*=unit*G*kap**4/(8*np.pi**3); B=sky(E0); r=lambda lm:np.minimum(1,10**lm/np.maximum(c*w*w,1e-60))     # r=sqrt(2 fac)
        F=lambda lm:np.trapezoid(c*r(lm)**2/2,w)/B-1
        try: lm=brentq(F,-200,60)
        except Exception: continue
        T=2/np.pi*np.trapezoid((1-r(lm))/w**2,w)
        if T>best[0]: best=(T,E0)
    print(f"   L={L:.0e} m: T >= {best[0]*hb:.1e} s (photons of {best[1]:.1e} eV); {best[0]*hb/Tp:.0e} times the pulsar limit")
