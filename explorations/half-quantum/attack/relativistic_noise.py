"""Can noise that obeys relativity hide the links without being infinite?
Random classical field phi coupled to matter, spectrum n(k^2) non-zero only for spacelike k (Bochner:
a genuine Gaussian field, same statistics for every observer). For a slow mass it acts like static-k noise
with spatial correlation C(x) = FT of n(-k^2). Take n = 4 pi G hbar c * exp(-ell k)/k^2, i.e. C ~ c hbar G/r
smoothed at ell (hbar=G=1 below)."""
import numpy as np
from scipy import integrate
def C(r,ell):   # smoothed 1/r : FT of 4 pi exp(-ell k)/k^2
    r=np.asarray(r,float); s=np.maximum(r,1e-12)
    return np.where(r<1e-9,2/(np.pi*ell),2/(np.pi*s)*np.arctan(s/ell))
# 1. Smallest c for two balls (radius R, centres d apart), masses anywhere inside, any joint state.
def ball(R,n):
    g=np.linspace(-R,R,n); X=np.array(np.meshgrid(g,g,g)).reshape(3,-1).T
    return X[np.linalg.norm(X,axis=1)<=R*1.0001]
def nu(R,d,ell,n):
    X=ball(R,n); Y=X+[d,0,0]; dd=lambda a,b:np.linalg.norm(a[:,None]-b[None],axis=2)
    L=np.linalg.cholesky(C(dd(X,X),ell)+1e-10*np.eye(len(X))); W=C(dd(X,Y),ell)
    M=np.linalg.solve(L,np.linalg.solve(L,W).T); V=1/dd(X,Y); Mv=np.linalg.solve(L,np.linalg.solve(L,V).T)
    # partial-transpose test: c*Cnoise + i V >= 0  <=> || cM + iMv || <= c
    f=lambda c:np.linalg.norm(c*M+1j*Mv,2)-c
    lo,hi=1e-3,50
    for _ in range(50):
        m=(lo+hi)/2; lo,hi=(m,hi) if f(m)>0 else (lo,m)
    # explicit measure-and-feed-back model: shared classical noise takes the A-B correlation, local
    # measurements with least-noise feedback carry V (REPORT section 2a). Enough if this norm <= c.
    U,s,Wt=np.linalg.svd(M); A=(U/np.sqrt(1-s))@U.T; B=(Wt.T/np.sqrt(1-s))@Wt
    return s[0],hi,np.linalg.norm(A@Mv@B,2),len(X)
print("R/d  ell/d  grid  nu   least c (partial transpose)   enough c (explicit feedback model)")
for R,ell in((.1,.05),(.25,.1),(.35,.1)):
    for n in(5,7,9):
        s,c,c2,N=nu(R,1.,ell,n); print(f"{R:.2f} {ell:.2f} {N:5d}  {s:.3f}  {c:.3f}   {c2:.3f}")
# 2. Heating of matter at rest: P/M = -C''-trace/2 = (1/2) int d3k/(2pi)^3 k^2 n
val=integrate.quad(lambda k:.5*k**2/(2*np.pi**2)*k**2*4*np.pi*np.exp(-k)/k**2,0,60)[0]
hbar,G=1.054572e-34,6.6743e-11
print(f"P/M = {val:.4f} c hbar G/ell^3 (2/pi = {2/np.pi:.4f})")
for d in(1e-4,1e-3): print(f"d={d:g} m, ell=d/10, c=1: {val*hbar*G/(d/10)**3:.1e} W/kg")
# 3. Same for a moving mass? Average n over k with k.u=0 for u boosted: integrate 4-d with a delta.
def D(v,ell=1.):   # int d3k n(k^2-w^2) k_perp^2 with w=k_x v, times gamma (proper-time rate)... k_y^2 is transverse
    g=1/np.sqrt(1-v*v)
    f=lambda th,k:(lambda s:k*k*np.sin(th)*(k*np.sin(th))**2/2*np.exp(-ell*s)/(s*s+1e-6))(k*np.sqrt(1-(v*np.cos(th))**2))
    return integrate.dblquad(f,0,60*g,0,np.pi,epsabs=1e-8)[0]/g
print("transverse kick rate per unit own time, v=0,.6,.9 :",[round(float(D(v)),5) for v in(0,.6,.9)])
# 4. Vacuum. One kick with spacelike k can't make a pair (needs k^2 >= 4m^2). Two kicks can:
m=1.; E,p=1.5,np.sqrt(1.5**2-1)
print("second-order pair amplitude, k1=(E,K z), k2=(E,-K z), pair along x or z, energies E:")
for K in(2.,3.,5.):
    k2=E*E-K*K
    for name,pz in(("x",0.),("z",p)):
        a=1/(k2-2*(E*E-pz*K))+1/(k2-2*(E*E+pz*K)); print(f"  K={K} {name}: k^2={k2:.2f} (spacelike)  A={a:+.4f}")
print("Non-zero, so the glow rate R(P^2) > 0, and summing over all boosted totals P gives int sinh^2(y) dy = infinity.")
