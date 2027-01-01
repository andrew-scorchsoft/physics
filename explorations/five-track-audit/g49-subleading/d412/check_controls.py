import math, cmath
import numpy as np
from scipy.integrate import quad
# Independent physical wrapped M5 integer Fourier weights in proper-time kernel.
def sigma_minus1(n):return sum(1/d for d in range(1,n+1) if n%d==0)
for y in [.4,1.,4.]:
    for V in [.3,1.3,3.]:
        for (w,l) in [(1,1),(2,1),(1,3)]:
            a=math.pi*y*V*w*w;b=math.pi*y*l*l/V
            # normalise exponential at saddle to avoid loss of precision
            v=quad(lambda z:math.exp(-z/2-a*math.exp(-z)-b*math.exp(z)+2*math.sqrt(a*b)), -20,20,epsabs=1e-12)[0]*math.exp(-2*math.sqrt(a*b))
            ex=math.sqrt(math.pi/a)*math.exp(-2*math.sqrt(a*b))
            assert math.isclose(v,ex,rel_tol=1e-9,abs_tol=1e-20)
            assert math.isclose(math.sqrt(y*V)*v*abs(w)*math.exp(2*math.pi*y*abs(w*l)),1.,rel_tol=1e-9)
print('M5 proper-time integral verified; sigma_-1:',[sigma_minus1(n) for n in range(1,7)])
# Poincare-series counterexample to modularity + perturbative cusp data without Ward equation.
def seed(x,y):return math.exp(-2*math.pi*y-1/y**2)/math.sqrt(y)*math.cos(2*math.pi*x)
def pseries(x,y,N=8):
    r=seed(x,y)
    for c in range(1,N+1):
        for d in range(-N*3,N*3+1):
            if math.gcd(c,d)!=1:continue
            a=pow(d,-1,c) if c>1 else 0
            den=(c*x+d)**2+(c*y)**2
            xx=a/c-(c*x+d)/(c*den); yy=y/den
            r+=seed(xx,yy)
    return r
for z in [.13+.9j,-.3+1.3j,.2+2.5j]:
    p=pseries(z.real,z.imag); t=pseries(z.real+1,z.imag); s=pseries((-1/z).real,(-1/z).imag)
    assert abs(p-t)<1e-12 and abs(p-s)<1e-12
    print('modular check',z,p,t,s)
for y in [10,12,16,20]:
    ratio=pseries(0,y)*math.sqrt(y)*math.exp(2*math.pi*y)
    print('cusp ratio (expected e^-1/y²)',y,ratio,math.exp(-1/y**2))
    assert abs(ratio-math.exp(-1/y**2))<.01
print('PASS')
# Neutral one-loop polynomial Schwinger numerators: half-integer orders give integer powers.
from scipy.special import kv, gamma, digamma
for a in range(-5,5):
    for j in range(4):
        nu=a-j+.5; m=int(abs(nu)-.5)
        for y in [.5,1.,4.]:
            z=2*math.pi*y
            pol=sum(math.factorial(m+ell)/(math.factorial(ell)*math.factorial(m-ell))/(2*z)**ell for ell in range(m+1))
            assert math.isclose(math.sqrt(y)*kv(nu,z)*math.exp(z),pol/2,rel_tol=1e-13)
# Fourier recoil expansion in projected SWY radial distribution.
from scipy.special import factorial
Euler=np.euler_gamma
for n in range(3):
    m=2*n+3; den=gamma(m/2); H=sum(1/k for k in range(1,m+1))
    for z in [.125,.0625,.03125]:
        actual=quad(lambda r:2/den*r**(m-1)*math.exp(-r*r-z/r),0,np.inf,epsabs=1e-13)[0]
        series=sum((-z)**j/math.factorial(j)*gamma((m-j)/2)/den for j in range(m)) + z**m*(2*math.log(z)-2*H+3*Euler)/(math.factorial(m)*den)
        expected=(-1)**(m+1)/math.factorial(m+1)*gamma(-.5)/den
        print('recoil n,z,next ratio',n,z,(actual-series)/z**(m+1),'expected',expected)
        # Expansion remainder tends to next regular term. Avoid overly tight comparisons at high orders.
        assert abs(actual-series)<2*z**(m+1)*max(1,abs(expected))
print('PASS half-integer Bessel and recoil controls')
# Exact double-open-pole kinematics and gauge/transverse/helicity checks.
import itertools
metric=np.diag([-1]+[1]*9); E=np.eye(10,dtype=complex)
dot=lambda a,b:a@metric@b
wedge=lambda a,b:np.outer(metric@a,metric@b)-np.outer(metric@b,metric@a)
p1,p2=E[0]+E[1],E[0]-E[1]
k1,k2,k3=p1+E[4]+1j*E[5],p2+2*(E[4]-1j*E[5]),-p1-p2+2*E[6]
assert all(abs(dot(k,k))<1e-12 for k in (k1,k2,k3))
assert all(abs(dot(a+b,a+b)-4)<1e-12 for a,b in itertools.combinations([k1,k2,k3],2))
u1,u2=E[2]+1j*E[3],E[2]-1j*E[3]; a1,a2=E[0]+E[4],E[0]+E[4]/2
for p,k,u,a in [(p1,k1,u1,a1),(p2,k2,u2,a2)]:
    B=wedge(a,u);J=p@B
    assert np.max(np.abs(k@B))<1e-12 and np.max(np.abs(J+metric@u))<1e-12
    F=wedge(p,u)[:4,:4]; Fup=metric[:4,:4]@F@metric[:4,:4]; star=np.zeros((4,4),complex)
    for perm in itertools.permutations(range(4)):
        i,j,k,l=perm; parity=(-1)**sum(perm[a]>perm[b] for a in range(4) for b in range(a+1,4));star[i,j]+=parity*Fup[k,l]/2
    assert np.max(np.abs(star-1j*F))<1e-12
F1=wedge(p1,u1); F2=wedge(p2,u2)
assert abs(np.sum(F1*(metric@F2@metric))+8)<1e-12
print('PASS double-cut nullness, non-exceptional closed invariants, currents, chirality and contraction')
# High-precision recoil readback avoids catastrophic cancellation in the n=2 remainder.
import mpmath as mp
mp.mp.dps=60
for n in range(3):
    m=2*n+3; den=mp.gamma(mp.mpf(m)/2); H=mp.harmonic(m)
    for z in [mp.mpf('0.0625'),mp.mpf('0.03125')]:
        actual=mp.quad(lambda r:2/den*r**(m-1)*mp.exp(-r*r-z/r),[0,z,1,4,mp.inf])
        series=sum((-z)**j/mp.factorial(j)*mp.gamma(mp.mpf(m-j)/2)/den for j in range(m))+z**m*(2*mp.log(z)-2*H+3*mp.euler)/(mp.factorial(m)*den)
        expected=(-1)**(m+1)*mp.gamma(-mp.mpf('0.5'))/(mp.factorial(m+1)*den)
        ratio=(actual-series)/z**(m+1)
        assert abs((ratio-expected)/expected)<mp.mpf('.05')
        print('high precision recoil',n,str(z),mp.nstr(ratio,12),mp.nstr(expected,12))
print('PASS high precision Mellin residues')
