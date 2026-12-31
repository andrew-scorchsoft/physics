"""Independent diagnostics for the incomplete-Eisenstein obstruction.

The analytic convergence/asymptotic and uniqueness proofs are in DUAL-ORDINARY.md.
Numerical comparisons below do not replace the proofs.
"""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma
import sympy as sy

# Exact local operator identity, independent direct symbolic differentiation.
t=sy.symbols('t',positive=True)
U=sy.exp(-t*t)/(t*t)
f=t**(-sy.Rational(1,2))*sy.exp(-U)
g=f*(t*sy.diff(U,t)+t*t*(sy.diff(U,t)**2-sy.diff(U,t,2)))
assert sy.simplify(t*t*sy.diff(f,t,2)-sy.Rational(3,4)*f-g)==0
print("seed source identity: exact")

def seed(t):
    r=1/t
    return math.sqrt(r)*math.exp(-r*r*math.exp(-t*t))

def defect(t):
    u=math.exp(-t*t)/(t*t)
    up=-2*u*(t+1/t)
    upp=4*u*(t+1/t)**2-2*u*(1-1/(t*t))
    return seed(t)*(t*up+t*t*(up*up-upp))

# Direct orbit summation, limiting far-out terms far below double precision.
# Derivatives are checked separately in invariant form.
def tail(x,y,C=7,D=18,fun=seed):
    terms=[]
    for c in range(1,C+1):
        d0=round(-c*x)
        for d in range(d0-D,d0+D+1):
            if math.gcd(c,d)==1:
                terms.append(fun(y/((c*x+d)**2+(c*y)**2)))
    return math.fsum(terms)

def H(x,y,fun=seed):
    return fun(y)+tail(x,y,fun=fun)

for x,y in [(.37,.91),(-.23,1.7),(.19,2.1),(.47,.89),(0.,1.)]:
    den=x*x+y*y
    assert abs(H(x,y)-H(x+1,y))<2e-14
    assert abs(H(x,y)-H(-x,y))<2e-14
    assert abs(H(x,y)-H(-x/den,y/den))<2e-14
    assert abs(H(x,y,defect)-H(-x/den,y/den,defect))<3e-13
print("direct modular T/S/CP and defect: 5 fixtures")

# Ramanujan sum by independent finite complex phases, compare direct x quadrature.
def rc(c,k):
    vals=[np.exp(2j*np.pi*k*r/c) for r in range(c) if math.gcd(c,r)==1]
    val=sum(vals)
    assert abs(val.imag)<1e-12 and abs(val.real-round(val.real))<1e-12
    return round(val.real)

def fourier_unfolded(k,y,C=7):
    total=0.
    for c in range(1,C+1):
        R=rc(c,k)
        if R==0: continue
        integr=lambda u: seed(y/(c*c*(u*u+y*y)))*math.cos(2*np.pi*k*u)
        val,err=quad(integr,0,18*math.sqrt(y)+2,epsabs=2e-15,epsrel=2e-12,limit=300)
        total+=2*R*val
    return total

for y in [0.91,1.35,2.05,3.0]:
    X=np.arange(512)/512
    V=np.array([tail(x,y) for x in X])
    for k in range(4):
        # Integrate nonidentity part alone: avoids subtractive cancellation
        # of the much larger neutral identity term for high y.
        direct=np.mean(V*np.cos(2*np.pi*k*X))
        coarse=np.mean(V[::2]*np.cos(2*np.pi*k*X[::2]))
        assert abs(direct-coarse)<2e-14
        unfolded=fourier_unfolded(k,y)
        assert abs(direct-unfolded)<2e-14, (k,y,direct,unfolded)
        if abs(unfolded)>1e-12:
            assert abs(direct/unfolded-1)<1e-7,(k,y,direct,unfolded)
    print(f"unfolded vs direct Fourier k=0..3 y={y:g}: pass")

# Explicit numerical envelope from the proof, not an empirical fitted exponent.
# For R>=1, sqrt(R) exp[-R²/(2e)] <= C by exact maximizer R=sqrt(e/2)
a=1/(2*math.e)
rmax=math.sqrt(math.e/2)
C=math.sqrt(rmax)*math.exp(-a*rmax*rmax)
# shifted d quartic sum <=2+Gamma(1/4)*sqrt(y)/(2*a**(1/4))
# c^4>=1+(c-1), so sum c <=exp(-a*y²)/(1-exp(-a*y²))
def envelope(y):
    return C*(2+gamma(.25)*math.sqrt(y)/(2*a**.25))*math.exp(-a*y*y)/(-math.expm1(-a*y*y))
for y in [1.,1.5,2.,3.,5.,8.,12.]:
    vals=[tail(x,y) for x in np.linspace(0,1,21)]
    assert max(vals)<=envelope(y)
    print(f"y={y:g}, max sampled nonidentity={max(vals):.7e}, envelope={envelope(y):.7e}")

# Nonzero exact global source defect is certified analytically by integral.
# Independent differential test of the orbit-summed function uses a symmetric
# five-point stencil and compares to the termwise seed operator.
def second5(fun,z,h):
    return (-fun(z+2*h)+16*fun(z+h)-30*fun(z)+16*fun(z-h)-fun(z-2*h))/(12*h*h)
for x,y in [(0.,1.),(.22,1.1),(.13,1.8)]:
    h=2e-4
    L=y*y*(second5(lambda X:H(X,y),x,h)+second5(lambda Y:H(x,Y),y,h))
    actual=H(x,y,defect)
    assert abs(L-.75*H(x,y)-actual)<3e-7
    print(f"global operator defect at x={x}, y={y}: {actual:.9g}")
assert abs(H(0.,1.,defect))>.1

# The unfolding identity gives an exact weighted integral of the defect.
# Independently integrate just the seed on a strip in logarithmic t.
# t^-2 dt=e^-z dz.
mass=quad(lambda z:seed(math.exp(z))*math.exp(-z),-6,28,epsabs=1e-12,epsrel=1e-12)[0]
src=quad(lambda z:defect(math.exp(z))*math.exp(-z),-6,28,epsabs=1e-12,epsrel=1e-12)[0]
assert mass>0 and abs(src+.75*mass)<2e-12
print("unfolded integrals:",mass,src,"ratio",src/mass)
print("All diagnostics pass.")
