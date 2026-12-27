"""The generalised free field example, in a slab of duration T.  Species 1: ordinary free field, mass m=1, pushed by a
classical record: (box + m^2) phi_1 = -c [T_2 + T_2'],  T_2' the mirror copy, so the record commutes with itself.
<T_2 T_2> has spectral density rho(s) = s e^{-s}.  Exact occupation from the joint vacuum, switched on/off sharply:
   n(k) = c^2/(4E) int ds rho(s)/E_s { |chi(E-E_s)|^2 + |chi(E+E_s)|^2 },  chi(w) = 2 sin(wT/2)/w."""
import numpy as np
from math import pi
rho=lambda s: s*np.exp(-s)
c=0.3
u=(np.arange(200000)+.5)/200000; s=-np.log(1-u)*1.0   # crude importance variable, refined below
def n(k,T,parts=False):
    E=np.sqrt(k*k+1); 
    # integrate over x = E_s-E with fine grid near 0
    xmax=np.sqrt(k*k+40)-E; xmin=k-E
    w=2*pi/T; xs=np.unique(np.concatenate([np.linspace(xmin,xmax,40001),np.linspace(max(xmin,-40*w),min(xmax,40*w),40001)]))
    x=(xs[1:]+xs[:-1])/2; dx=np.diff(xs); Es=E+x; S=Es**2-k*k; g=rho(np.maximum(S,0))*2*dx       # ds/E_s = 2 dE_s
    chi=lambda w: T*np.sinc(w*T/2/pi)
    a=c*c/(4*E)*np.sum(g*chi(x)**2); b=c*c/(4*E)*np.sum(g*chi(E+Es)**2); return (a,b) if parts else a+b
print("1. n(k) E/T should settle at pi c^2 rho(m^2) =",round(pi*c*c*rho(1.),6))
for T in (20,100,500):
    print("  T=%4d "%T,"  ".join(f"k={k:g}: {n(k,T)*np.sqrt(k*k+1)/T:.5f}" for k in (0,1,5,T/10,T/2,3*T)))
print("   (modes with E well above T don't fit in the slab and see only the edges)\n")
# 2. one cell: a one-quantum state psi and a packet h, both boosted. 1 space dimension across; response through the slab
def cell(gam,T,t0=0.,p0=.5):
    v=np.sqrt(1-1/gam**2) if gam>1 else 0.
    q=np.linspace(-.5,1.5,401); dq=q[1]-q[0]; Eq=np.sqrt(q*q+1)      # species-1 momenta in the cell's own frame
    h=np.exp(-(q-p0)**2/(2*.2**2)); h/=np.sqrt(np.sum(h**2*dq/(4*pi*Eq)))
    k=gam*(q+v*Eq); E=gam*(Eq+v*q)
    r=0
    ds=.01; ss=np.arange(.005,8,ds)
    # psi(p) own frame: Gaussian in (s, p_own). Norm int ds rho dmu_s |psi|^2 = 1, computed in the own frame
    P=np.linspace(-1.5,2.5,801); SS,PP=np.meshgrid(ss,P,indexing='ij'); f=lambda s,p: np.exp(-(s-1)**2/(2*.3**2)-(p-p0)**2/(2*.2**2))
    nor=np.sum(rho(SS)*f(SS,PP)**2/(4*pi*np.sqrt(PP**2+SS)))*ds*(P[1]-P[0])
    for i in range(len(q)):
        Es=np.sqrt(k[i]**2+ss); p=gam*(k[i]-v*Es)                    # same lab momentum k, energy Es; own-frame momentum p
        w=Es-E[i]; chi=T*np.sinc(w*T/2/pi)
        r+=dq/(4*pi*Eq[i])*h[i]*np.sum(rho(ss)*f(ss,p)/(2*Es)*chi)*ds
    return c*r/np.sqrt(nor)
print("2. Response r of one cell, boosted by gamma, in a slab of duration T (cell in the middle). Rows: T/gamma")
print("  T/gamma ","  ".join(f"gamma={g:<4g}" for g in (1,3,10,30,100)))
for x in (1,2,4,8,16,32): print(f"  {x:6g}   ","  ".join(f"{cell(g,x*g):10.6f}" for g in (1,3,10,30,100)))
print("   At high boost the table depends only on T/gamma: this is what 'covariant for cells that fit' means.")
print("   (At gamma = 1 the slab cuts the cell at a different angle in space-time, so the first column differs while it doesn't fit.)\n")
r=.80; t0=16; p=np.linspace(-.5,1.5,4001);h2=np.exp(-(p-.5)**2/.04)/np.sqrt(p*p+1); m1=np.sum(h2/np.sqrt(p*p+1))/np.sum(h2)
print("3a. One space dimension, density from this law against the floor r^2 sqrt(G^2-1)/(2 pi <1/E>), one direction, G=T/16, r=0.80")
for T in (32,64,128,256,512):
    ks=np.linspace(0,2*T,4000); ks=(ks[1:]+ks[:-1])/2; N=np.sum([n(x,T) for x in ks[::4]])*4*(ks[1]-ks[0])/(2*pi); G=T/t0
    print(f"   T={T:4d}  density of right-movers (k<2T) {N:.4f}   floor {r*r*np.sqrt(G*G-1)/(2*pi*m1):.4f}")
print("3b. Three space dimensions: density of particles with |k|<T grows as T^3")
for T in (32,64,128,256,512):
    ks=np.linspace(0,T,400); ks=(ks[1:]+ks[:-1])/2; N=np.sum([n(x,T)*x*x for x in ks])*(ks[1]-ks[0])/(2*pi**2)
    print(f"  T={T:5d}   {N:.4e}   /T^3 = {N/T**3:.4e}")
print("\n4. At fixed T=32 the sharp slab has no top boost at all, so the total has no limit as the momentum cut K rises:")
print("  ","  ".join(f"K={K}: {np.sum([n(x,32)*x*x for x in (np.arange(300)+.5)*K/300])*K/300/(2*pi**2):.3e}" for K in (32,320,3200)))
print("\n5. One space dimension, one-point response: density/T against log T (Proposition 5)")
for T in (20,200,2000):
    ks=np.geomspace(1e-2,T,500); km=np.sqrt(ks[1:]*ks[:-1]); N=np.sum([n(x,T)*d for x,d in zip(km,np.diff(ks))])/pi; print(f"   T={T:5d}: {N/T:.5f}")
print("   slope per decade should be about c^2 rho(m^2) ln10 =",round(c*c*rho(1.)*np.log(10),5))
