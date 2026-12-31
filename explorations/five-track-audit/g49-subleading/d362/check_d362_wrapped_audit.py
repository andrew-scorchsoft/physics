"""Independent wrapped scalar Fourier and uniform-error check; not a physical coupling."""
import math
from scipy.integrate import quad
from scipy.special import erfcx

def ratio(y,b,k):
    if b==0: return 1.
    l=2*math.pi*k
    # z=s² resolves the endpoint layer at b→0; split around its scale.
    fun=lambda s:2*s*math.exp(-s*s)*math.atan(s*math.sqrt(2/l+s*s/(l*l*y))/b)
    cut=min(1., b*math.sqrt(l/2))
    return (2/math.pi)*(quad(fun,0,cut,epsabs=1e-13,epsrel=2e-10)[0]+quad(fun,cut,math.inf,epsabs=1e-13,epsrel=2e-10)[0])

# Independent real-axis oscillatory derivative (no branch-cut integral).
for y in (.25,.6,1.,1.3):
    for b in (0.,.5,3.):
        k=1
        lam=2*math.pi*k
        c=b*math.sqrt(y)
        def derivative(u):
            z=math.hypot(u,y)
            return 2*u/(z*(z+c))
        got=-2/lam * quad(derivative,0,math.inf,weight="sin",wvar=lam,epsabs=5e-13,limlst=300)[0]
        expected=-math.exp(-lam*y)/k*ratio(y,b,k)
        assert abs(got-expected)<1e-11+1e-8*abs(expected),(y,b,got,expected)
print("independent real-axis oscillatory Fourier integral: PASS")

n=0
for y in (.2,.8,1.,3.,20.,100.):
    for k in (1,2,5):
        for b in (1e-4,.01,.2,1.,3.,30.,1e4):
            r=ratio(y,b,k); base=erfcx(b*math.sqrt(math.pi*k))
            bound=3/(16*math.pi*k*y)
            assert -1e-8<=r/base-1<=bound+1e-8,(y,k,b,r/base-1,bound)
            n+=1
print(f"uniform bound at {n} wide parameter points: PASS")

for y in (.2,1.,10.):
    for k in (1,3):
        lam=2*math.pi*k
        C=(2/math.pi)*quad(lambda z:math.exp(-z)*math.sqrt(2*z/lam+(z/lam)**2/y),0,math.inf,epsabs=1e-12)[0]
        b=1e4
        assert abs(b*ratio(y,b,k)/C-1)<1e-6
print("large wrapping coefficient and harmonic tail: PASS")
