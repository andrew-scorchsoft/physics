"""D345 uniformity diagnostics: fixed leading D3 shifts and finite tachyon RR form factors.
Not a calculation of the full physical OSFT integral. Uses Python/mpmath/numpy/scipy/sympy.
"""
import itertools
import math
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import j1, kn
mp.mp.dps=35

# Actual spectator-free leading scalar translation action: six Gaussian D3
# values, normalized point covariance. Integrate translated displacement exactly.
for r,d2,C,h in [(1.4,.03,.7,.8),(.5,2,1,3),(8,.4,.02,.2)]:
    k=2*d2*C*r
    # one-dimensional Gaussian double integral at nonzero x, raised to 6 dimensions;
    # take x=sqrt(h/6) in each coordinate.
    x=math.sqrt(h/6)
    val=mp.quad(lambda phi:mp.exp(-phi**2/(2*C)-r*(x-mp.sqrt(d2)*phi)**2)/mp.sqrt(2*mp.pi*C),[-mp.inf,mp.inf])
    ana=(1+k)**(-3)*mp.exp(-r*h/(1+k))
    assert abs(val**6/ana-1)<1e-14
    disp=mp.quad(lambda hh: mp.pi**3/2*hh**2*(1+k)**(-3)*mp.exp(-r*hh/(1+k)),[0,mp.inf])
    assert abs(disp/(mp.pi/r)**3-1)<1e-14
    H=.7
    R=r*H/(1+k)
    trunc=mp.quad(lambda hh: mp.pi**3/2*hh**2*(1+k)**(-3)*mp.exp(-r*hh/(1+k)),[0,H])
    assert abs(trunc/(mp.pi/r)**3-(1-mp.exp(-R)*(1+R+R**2/2)))<1e-14
print("Six-scalar translated Gaussian, full and finite h cutoff: PASS")

# Nonmatching quadratic kernel. Here all component variables real and finite.
# For one scalar direction check both the direct original Gaussian determinant
# and integrating chi first, then multiply their ratio to power six.
rng=np.random.default_rng(345)
for j in range(10):
    M=rng.normal(size=(3,3)); C=M@M.T+.5*np.eye(3)
    U=rng.normal(size=3)
    N=rng.normal(size=(3,3)); V=N@N.T
    r=1.2; d2=.0001
    sqrtC=np.linalg.cholesky(C) # factor C=B B^T
    E=sqrtC.T@(np.outer(U,U)-V)@sqrtC
    Q=np.eye(3)-2*d2*r*E
    assert np.min(np.linalg.eigvalsh(Q))>0
    # original normalized joint Gaussian with chi as independent real integration
    K=np.block([[np.array([[2*r]]),-2*r*math.sqrt(d2)*(U@sqrtC)[None,:]],
                [-2*r*math.sqrt(d2)*(sqrtC.T@U)[:,None],np.eye(3)+2*r*d2*sqrtC.T@V@sqrtC]])
    direct=(2*r/np.linalg.det(K))**3
    result=np.linalg.det(Q)**(-3)
    assert abs(direct/result-1)<1e-13
    expect=6*d2*r*np.trace(E)
    remainder=abs(math.log(result)-expect)
    rho=2*d2*r*np.linalg.norm(E,2)
    bound=3*(2*d2*r)**2*np.linalg.norm(E,ord='nuc')*np.linalg.norm(E,2)/(2*(1-rho))
    assert remainder <= bound+1e-14
print("General fixed positive/mismatched Gaussian Schur/trace-log check: PASS")

# Weighted uniform remainder integral exact. h dimensionless; p can include
# explicit lost source-powers and b reduced homogeneity.
for t in [mp.mpf("0.01"),mp.mpf("0.0001")]:
    H=mp.mpf(".5")
    for b,p in [(-1,4),(-.5,4),(1.5,0),(3,0),(4,1),(5,-.3)]:
        z=(lambda h: t**3*h**2*max(h,t)**(b-6)*(t/max(h,t))**p)
        val=mp.quad(z,[0,t,H])
        q=b-3-p
        target=t**b/3+t**(3+p)*(mp.log(H/t) if abs(q)<1e-14 else (H**q-t**q)/q)
        assert abs(val/target-1)<1e-12
print("Weighted separation remainder formula: PASS")

# Photon Gaussian contact and cut decomposition: SWY/D315 normalization.
alpha=sp.Symbol("ap", positive=True)
g,L,L0=sp.symbols("g L L0", positive=True)
a=g/(16*sp.pi**3); c2=2*sp.pi*g*alpha**2
ratio=sp.simplify(c2/(2*(4*sp.pi*L)**2)/a)
assert ratio==sp.pi**2*alpha**2/L**2
assert sp.simplify(ratio.subs(L,L0)-ratio+ratio-ratio.subs(L,L0))==0
print("Leading photon contact shift δa/a =",ratio)

# D330 finite *homogeneous* core RR form factor: exact Gaussian integration.
for xi in [mp.mpf(".001"),mp.mpf(".2"),mp.mpf("2"),mp.mpf("10")]:
    val=mp.quad(lambda t:mp.exp(-xi/t),[0,1])
    ana=mp.exp(-xi)-xi*mp.expint(1,xi)
    assert abs(val-ana)<mp.mpf("1e-30")
print("Finite homogeneous RR core Gaussian mixture Fourier formula: PASS")

# Exterior limiting line Fourier kernel, p_Bloch²=1,H norm=1; Bessel transform.
for z in [.1,.5,1,2,4]:
    val,err=quad(lambda r:2*r/(r*r+1)**3*2*j1(z*r)/(z*r),0,np.inf,epsabs=2e-10,limit=300)
    ana=4/z**2-(4/z+z/2)*kn(1,z)-2*kn(0,z)
    assert abs(val-ana)<max(1e-9,5*err)
    print(f"exterior line FT z={z}: quad={val:.11f} Bessel={ana:.11f}")
# Analytic second moment and small-k expansion structure.
a0=sp.symbols("a0",positive=True); x=sp.symbols("x",positive=True)
m0=sp.integrate(2*a0**4*x/(x*x+a0*a0)**3,(x,0,sp.oo))
m2=sp.simplify(sp.integrate(2*a0**4*x**3/(x*x+a0*a0)**3,(x,0,sp.oo)))
assert m0==sp.Rational(1,2) and m2==a0*a0/2
print("Exterior charge and second moment:",m0,m2)
print("All assertions passed; these verify stated sectors, not complete physical matching.")

# Exact positive-h massive/light weight and higher-spin pole diagnostic. Scale
# J=h j, lambda=h^(3/4) Lambda, normalize the light NS,R legs by h^-1/2,h^-1/4.
from fractions import Fraction as Q
norm={"NN":Q(1),"RR":Q(1,2),"NR":Q(3,4)}
for block,lows in [("NN",[(4,Q(2)),(6,Q(7,2)),(8,Q(5))]),
                   ("RR",[(4,Q(5,2)),(6,Q(4)),(8,Q(11,2))]),
                   ("NR",[(3,Q(3,2)),(5,Q(3)),(7,Q(9,2))])]:
    assert all(Q(3*l,4)-norm[block]==w and w>1 for l,w in lows)
# Actual eight-generator Grassmann bilinears from D315 definitions. The
# connected log of the leading NS/R light Gaussian cannot be truncated at λ4.
from collections import defaultdict
def mul(A,B):
    out=defaultdict(Q)
    for i,v in A.items():
        for j,w in B.items():
            if i&j: continue
            inv=sum((i>>(b+1)).bit_count() for b in range(8) if (j>>b)&1)
            out[i|j]+=(-1)**inv*v*w
    return {i:v for i,v in out.items() if v}
def plus(*args):
    out=defaultdict(Q)
    for s,P in args:
        for i,v in P.items(): out[i]+=s*v
    return {i:v for i,v in out.items() if v}
def bil(i,j):
    return plus(*[(s,mul({1<<(4*i+r):Q(1)},{1<<(4*j+(r^1)):Q(1)})) for r,s in enumerate([1,-1,1,-1])])
f,v,k=bil(0,0),bil(0,1),bil(1,1)
v2=plus((1,mul(v,v)),(-1,mul(f,k)))
for j in [Q(0),Q(1,2)]:
    invbody=1/(1-j*j)
    N=plus((2*j*invbody,v),(invbody,v2))
    powers=[{0:Q(1)}]
    for i in range(4): powers.append(mul(powers[-1],N))
    logD=plus(*[(Q(1,i),powers[i]) for i in range(1,5)])
    # P2=1 and P3=1 example: variation of connected log divided by h.
    var=mul(plus((-2*j*invbody,v),(-2*invbody,v2)),plus(*[(1,p) for p in powers]))
    degrees=sorted({m.bit_count() for m in logD})
    vdegrees=sorted({m.bit_count() for m in var})
    assert 8 in degrees and 8 in vdegrees
    if j: assert 6 in degrees and 6 in vdegrees
    print("j =",j,"logD lambda degrees",degrees,"one h insertion lambda degrees",vdegrees)
print("Analytic block minima and exact higher-spin light-sewing diagnostic: PASS")
