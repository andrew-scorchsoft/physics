"""Referee's own checks (unrefereed) of the printed statements in gravity-23. SI or hbar=c=1,eV as marked."""
import numpy as np, cvxpy as cp
from scipy.integrate import quad
from scipy.linalg import expm
import sky_bounds as sb
rng=np.random.default_rng(3); hbc=sb.hbc; hb=sb.hb
print("A. eq (hyper) on three laws; left side, right side")
def Z(w,k,c): 
    z=np.sqrt(complex(k*k-(w/c)**2)); return z if z.real>0 or (z.real==0 and z.imag<=0) else -z
def Zr(w,k,c):                                     # real edge, retarded
    d=k*k-(w/c)**2; return np.sqrt(d)+0j if d>=0 else -1j*np.sign(w)*np.sqrt(-d)
laws={"sound a=.3,cs=.4":lambda w,k,Q:((1+.3*Q(w,k,.4))*(1+.3*Q(w,k,1)))**-2,
      "damped filter 1/(1-iw)^2":lambda w,k,Q:1/(1-1j*w)**2,
      "overshooting (1-5x)/(1-x)^5":lambda w,k,Q:(1-5j*.2*w)/(1-1j*.2*w)**5}
for n,g in laws.items():
    for M,al in ((1.,.7),(2.5,1.5)):
        L=(g(0,M,Zr)-g(1j*M*np.cosh(al),1j*M*np.sinh(al),Z)).real
        f=lambda t:g(M*np.sinh(t),M*np.cosh(t),Zr).imag*(2/np.tanh(t)-np.tanh(t-al)-np.tanh(t+al))
        R=quad(f,1e-9,30,limit=2000,points=[np.arctanh(.4)])[0]/np.pi
        print(f"   {n:30s} M={M} alpha={al}: {L:.6f} {R:.6f}")
print("   a bounded, causal law with no static limit: cos(3 log(1-iw..)-like) -> 0.5+0.02 Re-type (-iw)^{3i}+(-iw)^{-3i}")
h=lambda w:.5+.004*((-1j*w)**3j+(-1j*w)**-3j)
print("     values at w=1e-3,1e-4,1e-5,1e-6: ",[f"{h(x).real:.4f}" for x in(1e-3,1e-4,1e-5,1e-6)],"max |g| <= ",round(max(abs(h(x)) for x in np.geomspace(1e-9,1e9,9999)),3))
print("B. Pulsar"); G=6.6743e-11; rho=1.249*1.98841e30/(4/3*np.pi*14e3**3); r2=1.338*1.98841e30/(4/3*np.pi*14e3**3)
Gam=1.3e-4*1.247752e-12/8834.535/3
for r,n in((rho,"lighter star"),(r2,"heavier"),((rho+r2)/2,"mean")): print(f"   {n}: rho={r:.2e}, T_d < {Gam/(4*np.pi*G/3*r):.2e} s")
print(f"   tuning at hbar/tau = 3e4 eV with T=1e-28 s: {1e-28*3e4/hb:.1e};  with 9.5e-29 and 2.76e4: {9.5e-29*2.76e4/hb:.1e};  at 1e-4 eV {1e-28*1e-4/hb:.1e}")
print("C. Lemma 1 on random PPT-with-qubit maps (measure and prepare, plus random mixtures)")
def ladder(n): return np.diag(np.sqrt(np.arange(1,n)),1).astype(complex)
N=7; a=ladder(N); I=np.eye(N); ag=np.kron(a,I); ah=np.kron(I,a); worst=0
for _ in range(400):
    e=rng.normal(size=(2,3,2))@[1,1j]; S=np.linalg.inv(np.linalg.cholesky(sum(np.outer(v.conj(),v) for v in e.T))); 
    P=np.zeros((N*N,N*N),complex);Q=P.copy();R=P.copy()
    e=e.T@S.conj().T
    for j in range(3):
        v=np.zeros(N*N,complex); amp=(rng.normal(size=(3,3,2))@[1,1j])*np.array([[1,.3,.1],[.3,1,.1],[.1,.1,.5]]); v=np.zeros((N,N),complex); v[:3,:3]=amp; v=v.ravel()/np.linalg.norm(v); r=np.outer(v,v.conj())
        P+=abs(e[j,0])**2*r;Q+=abs(e[j,1])**2*r;R+=e[j,1]*e[j,0].conj()*r
    l=abs(np.trace(ag@ah@R))**2; rr=np.trace(P@ah.conj().T@ah).real*(1+np.trace(Q@ag.conj().T@ag).real); worst=max(worst,l/rr)
print(f"   largest left/right of (ineq): {worst:.3f} (must be <= 1)")
print("   'change in <a_h>' read as <a_h>_psi - <a_h>_0: test for psi, then displace. n_h = 0 in the vacuum, change = alpha. So (rate) fails for that reading.")
print("D. Appendix C algebra with truncated matrices")
n=5; X=rng.normal(size=(n,n));X=X+X.T;Y=rng.normal(size=(n,n));Y=Y+Y.T; B=(X+1j*Y)/2; d=.3; K=[(d*np.eye(n)+B)/2,(d*np.eye(n)+B)/2,(d*np.eye(n)-B)/2**.5]
wt=K[0].conj().T@K[0]+K[1].conj().T@K[1]; lam=.7; print("   weight*kappa^2 - lam(X+d+B+B/d):",np.abs(wt*2*lam/d-lam*(X+d*np.eye(n)+B.conj().T@B/d)).max())
O=rng.normal(size=(n,n));O=O+O.T; H=(X@Y+Y@X)/8; c=lambda p,q:p@q-q@p
tot=sum(k.conj().T@O@k for k in K); S=sum(k.conj().T@k for k in K); L=tot-(S@O+O@S)/2+1j*c(H,O); F=-c(Y,c(Y,O))/8-c(X,c(X,O))/8+.25j*(Y@c(X,O)+c(X,O)@Y); print("   species 2: residual",np.abs(L-F).max())
print("E. Lemma 3, eq (sharp): brute minimum over rates / bound"); m=9
for _ in range(20000):
    D=rng.normal();Fa=abs(rng.normal());u1=rng.exponential()+max(0,-2*D);d1=u1+2*D;u2=(Fa/(d1**.5+u1**.5))**2; m=min(m,(u1+u2)/(np.hypot(D,Fa)-D))
print(f"   {m:.4f} (must be >= 1)")
print("F. Light: pair amplitudes of T_ij at rest, sum of squares over polarisations")
tot=0;x,y,z=np.eye(3)
for e1 in(x,y):
    for e2 in(x,y):
        w=.5; E1,E2=w*e1,w*e2; B1,B2=w*np.cross(z,e1),w*np.cross(-z,e2); T=-(np.outer(E1,E2)+np.outer(E2,E1)+np.outer(B1,B2)+np.outer(B2,B1))+np.eye(3)*(E1@E2+B1@B2); tot+=(T**2).sum()
print(f"   {tot} s^2 -> x 1/8pi x 1/2 = {tot/2:.3f} s^2/8pi")
print("G. Slow-sound filter: sky"); 
gU=np.geomspace(1.0001,1e8,400); lg=np.diff(np.log(gU)); gm=np.sqrt(gU[1:]*gU[:-1])
def flux(E,a,cs,n1=8,n2=8,zs=None):
    zs=(sb.zn,sb.zw) if zs is None else zs; o=0
    for z0,q in zip(*zs):
        e=E*(1+z0); wed=e*np.geomspace(1,300,160); w=np.sqrt(wed[1:]*wed[:-1])[:,None]; s=(w/gm)**2; k2=w*w-s
        gg=(1-1j*a/hbc*np.sqrt(w*w/cs**2-k2))**-float(n1)*(1-1j*a/hbc*np.sqrt(s))**-float(n2); f=abs(gg)+gg.imag
        o+=q*(1+z0)**-3/sb.Hz(z0)*sb.G/(4*np.pi**3)*(np.diff(wed)[:,None]*2*s*lg*s*f*(s<4*e*(w-e))).sum()
    return o*sb.conv
def worst(a,cs,lo,hi,**k): return max((flux(E,a,cs,**k)/sb.bud(E),E) for E in np.geomspace(lo,hi,40))
def Gion(a,cs,**k):                                # photoionisation rate of H at z=0, no absorption, 4 pi J sigma
    E=np.geomspace(13.6,300,50); return 4*np.pi*np.trapezoid([flux(e,a,cs,**k)*6.3e-18*(13.6/e)**3 for e in E],E)
for a in(.4e-9,.65e-9,.9e-9,1.1e-9,1.5e-9,2e-9):
    v=worst(a,.1,1,2.9e3);x_=worst(a,.1,3e3,1e6); print(f"   c_s=.1 a={a*1e9:.2f} nm: rounded UV sky {v[0]:.2e} at {v[1]:.0f} eV; X-ray sky {x_[0]:.1e}; H ionisation {Gion(a,.1):.1e}/s (measured 6-8e-14; Hu et al 2e-14); Newton at 1 mm {32*a/np.pi/1e-3:.1e}",flush=True)
print("   c_s = 0.99998, n=(12,.5), l0=(12.5) a:"); 
for l0 in(5.5e-7,7e-7): print(f"     l0={l0:.1e} m, Newton share at 1 mm {2/np.pi*l0/1e-3:.1e} (limit 4.5e-4): UV sky {worst(l0/12.5,.99998,1,2.9e3,n1=12,n2=.5)[0]:.2e}, X {worst(l0/12.5,.99998,3e3,1e6,n1=12,n2=.5)[0]:.1e}, H ionisation {Gion(l0/12.5,.99998,n1=12,n2=.5):.1e}/s",flush=True)
print("H. Drag of a star faster than the sound: (1/v)dv/dt = 4piG rho/3 * 8a/(c c_s) * (M^2-1)^1.5/M^3 at the least a for c_s=.003 (.019 nm)")
for Mch in(1.1,1.3,2,3): print(f"   M={Mch}: slows with e-time {1/(4*np.pi*G/3*2.5e17*8*.019e-9/3e8/.003*(Mch**2-1)**1.5/Mch**3)/3.156e7:.1f} yr (to c_s, not to rest)")
print("   merger at v=.2-.3 with c_s=.1, a=.65 nm: M=2.5, rate %.1e /s: real but small"%(4*np.pi*G/3*5e17*8*.65e-9/3e8/.1*(2.5**2-1)**1.5/2.5**3))
print("I. Smoothness: L with cT L^-3 (R/pi)^2: next term equal / a tenth, R=10,14 km:",[f"{(1.8e-22*3e8*(R/np.pi)**2*x)**(1/3)*100:.2f} cm" for R in(1e4,1.4e4) for x in(1,.1)])
