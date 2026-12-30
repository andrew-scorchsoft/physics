"""D263 role I (outsider). Quick kill checks for I-OUTSIDER.md, part 1.  Run: python3 i_kills.py"""
import numpy as np, sympy as sp

print("A. Sign of the long-range force per channel, L_eff = s * |source|^2/(2k^2); s>0: like sources attract")
# settled field  L = -1/2 k^2 psi^2 + J psi   ;  Gauss multiplier L = +1/2 k^2 N^2 + J N
k,J=sp.symbols('k J',positive=True); x=sp.symbols('x',real=True)
for name,sg in (("settled",-1),("Gauss",+1)):
    L=sg*k**2*x**2/2+J*x
    print("  ",name, sp.simplify(L.subs(x,sp.solve(sp.diff(L,x),x)[0])))
# random passive many-field media: response to any static source is never negative
rng=np.random.default_rng(1); worst=1e9
for _ in range(2000):
    n=rng.integers(2,9); A=rng.normal(size=(n,n)); K=A@A.T+1e-3*np.eye(n); B=rng.normal(size=(5,n))
    worst=min(worst,np.linalg.eigvalsh(B@np.linalg.solve(K,B.T)).min()/np.abs(B@np.linalg.solve(K,B.T)).max())
print("   passive media, 2000 random: most negative eigenvalue / largest entry = %.1e (never below round-off)"%worst)

print("B. Einstein exchange form T.T - T^2/2 split into channels (rho, isotropic pressure p, one J, one shear)")
r,p,j,s=sp.symbols('rho p j s',real=True); eta=sp.diag(-1,1,1,1)
T=sp.Matrix([[r,0,0,j],[0,p,s,0],[0,s,p,0],[j,0,0,p]])   # T_{mu nu}
Tup=eta*T*eta; ex=sp.expand(sum(T[a,b]*Tup[a,b] for a in range(4) for b in range(4))-sp.Rational(1,2)*(eta*T).trace()**2)
print("   ",ex); H=sp.hessian(ex,(r,p,j,s))/2; print("    eigenvalues",[sp.N(e,4) for e in H.eigenvals()])

print("C. Momentum as flux: minimise sum pi_ij^2 - (lam/(3lam-1)) pi^2 at fixed i k_i pi_ij = J_j  (k along z)")
lam=sp.symbols('lam'); c=lam/(3*lam-1); Jx,Jz=sp.symbols('J_x J_z',real=True)
a,b,d,e,f=sp.symbols('a b d e f',real=True) # pi_xz,pi_zz fixed by the constraint
pxz=Jx/k; pzz=Jz/k
E=2*pxz**2+2*d**2+2*e**2+a**2+b**2+pzz**2-c*(a+b+pzz)**2
sol=sp.solve([sp.diff(E,q) for q in (a,b,d,e)],[a,b,d,e],dict=True)[0]
print("    energy =",sp.factor(sp.simplify(E.subs(sol)).expand().coeff(Jx**2)),"J_perp^2 +",sp.factor(sp.simplify(E.subs(sol)).expand().coeff(Jz**2)),"J_par^2")

print("D. Sink flow v=-Q/(4 pi r^2): light time to first order in v along a straight line at impact b")
z,bb=sp.symbols('z b',positive=True); Z=sp.symbols('Z',real=True)
print("    integral v.dl =",sp.integrate(-Z/(bb**2+Z**2)**sp.Rational(3,2),(Z,-sp.oo,sp.oo)),"-> no bending at order M")

print("E. Coupled clocks d theta/dt = w(r)+K lap theta, slow lump in the middle: do the rates stay different?")
N=200; R=np.linspace(0,1,N+1); dr=R[1]; rc=(R[1:]+R[:-1])/2; V=(R[1:]**3-R[:-1]**3)/3
w=np.where(rc<0.2,-1.0,0.0); M=np.zeros((N,N))
for i in range(N-1):
    F=R[i+1]**2/dr; M[i,i]-=F/V[i]; M[i,i+1]+=F/V[i]; M[i+1,i+1]-=F/V[i+1]; M[i+1,i]+=F/V[i+1]
from scipy.linalg import expm
for t in (0.0,0.05,1.0,5.0):
    rate=expm(M*t)@w; print("    t=%.2f  rate centre %.4f  edge %.4f"%(t,rate[0],rate[-1]))

print("F. Diffusing ticks: lag of the field of a moving source, fraction v r/(2D)")
vE,rE,yr=2.98e4,1.496e11,3.156e7
lim=1e-13/(2*2*np.pi)  # |adot/a| < 1e-13 per yr as a round illustrative figure -> tangential fraction
D=vE*rE/(2*lim); print("    need D > %.1e m^2/s; at speed c the free path 3D/c = %.1e m = %.0f kpc"%(D,3*D/3e8,3*D/3e8/3.086e19))
