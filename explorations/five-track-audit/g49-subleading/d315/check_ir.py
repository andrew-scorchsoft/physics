"""D315. Position-space P79, pole tensors, finite split and translation sector.

Independent control calculations. No input from the other test scripts.
"""
from itertools import product
import mpmath as mp
import sympy as s

T, S, a, b, h = s.symbols('T S a b h', positive=True)
pi = s.pi
# u=(e1+i e2)/sqrt(2), v=conj(u). w=(x1²+x2²)/r² ~ Beta(1,2).
w = s.symbols('w')
angular = s.integrate(2*(1-w)*w**2/4, (w,0,1))
assert angular == s.Rational(1,24)
# Direct Gaussian integral over R^6 of two differentiated heat kernels.
radial = (pi**3/2)*angular/pi**6*s.factorial(4)/(a+b)**5
prim = (a*b/(a+b))**3/(24*pi**3)
assert s.simplify(s.diff(prim,a,b)-radial*a**3*b**3) == 0
assert prim.subs(a,0)==prim.subs(b,0)==0
position = s.factor(prim.subs({a:1/(4*T), b:1/(4*S)}))
assert s.simplify(position - 1/(24*(4*pi)**3*(T+S)**3)) == 0
print("P79 position",position, "at 3,5",position.subs({T:3,S:5}))
t = s.symbols("t",positive=True)
held = position.subs({T:2/t**2,S:5/t})
leading = s.limit(held/t**6,t,0)
correction = s.limit((held/(leading*t**6)-1)/t,t,0)
assert leading==1/(12288*pi**3) and correction==-s.Rational(15,2)
print("moving cuts",leading,"times t^6 times 1",correction,"t +O(t^2)")
mp.mp.dps=42

def p4(z):
    return mp.gammainc(4,0,z,regularized=True)

def quadpos(T,S,cutT=None,cutS=None):
    def window(h,T,U):
        return p4(h/(4*T)) - (p4(h/(4*U)) if U else 0)
    stops=sorted({0,T,S,cutT or T,cutS or S,mp.inf})
    return 3/(4*mp.pi**3)*mp.quad(lambda h: window(h,T,cutT)*window(h,S,cutS)/h**4,stops)

def exact(T,S):
    return 1/(24*(4*mp.pi)**3*(T+S)**3)

def check(x,y):
    assert abs(x/y-1)<mp.mpf("1e-27"),(x,y)

for tau in (mp.mpf(1)/8, mp.mpf(1)/16):
    for a0,b0 in ((2/tau**2,5/tau),(tau**(-mp.mpf(5)/3),tau**-2)):
        ll=quadpos(a0,b0)
        check(ll,exact(a0,b0))
        ss=quadpos(3,5,a0,b0)
        sl=quadpos(3,b0,a0,None)
        ls=quadpos(a0,5,None,b0)
        check(ss+sl+ls+ll,exact(3,5))
        assert ss+ll < exact(3,5)
        print("t",tau,"long-long",mp.nstr(ll,13),"sum",mp.nstr(ss+sl+ls+ll,13))
# In the projected chiral block the massless momentum bispinor has rank
# four on any nonzero null DD momentum. Use an explicit decomposable two-form.
v, z = s.Matrix([1,1,s.I,2]), s.Matrix([2,-1,3,5])
Q=v*z.T-z*v.T
assert Q.rank()==2 and s.kronecker_product(s.Matrix([[0,1],[-1,0]]),Q).rank()==4

# Eight odd variables ordered by spin then flavour. Tensor moments in the
# direction where the unit inverse R matrix is symplectic (up to phase).
# Compute exterior products by inversion parity of sorted index tuples.
def multiply(left,right):
    out={}
    for I,x in left.items():
        for J,y in right.items():
            if set(I).intersection(J):
                continue
            key=tuple(sorted(I+J))
            sign=(-1)**sum(i>j for i in I for j in J)
            out[key]=out.get(key,0)+sign*x*y
    return {k:s.expand(v) for k,v in out.items() if s.expand(v)!=0}

def plus(*terms):
    out={}
    for obj,c in terms:
        for k,v in obj.items():
            out[k]=out.get(k,0)+v*c
    return out

def power(x,m):
    y={():s.Integer(1)}
    for j in range(m):
        y=multiply(y,x)
    return y

J=s.diag(*[s.Matrix([[0,1],[-1,0]])]*2)
def bilinear(i,j):
    return plus(*[(multiply({(4*i+a,):1},{(4*j+b,):1}),J[a,b])
                  for a,b in product(range(4),repeat=2) if J[a,b]])
a0,b0,c0=bilinear(0,0),bilinear(0,1),bilinear(1,1)
assert b0==bilinear(1,0)
R=s.Rational
triplet=[plus((a0,R(1,4)),(c0,-R(1,4))),plus((a0,s.I/4),(c0,s.I/4)),plus((b0,-R(1,2)))]
V2=plus(*[(power(vi,2),1) for vi in triplet])
top=tuple(range(8))
# h=1. Absolute top sign and size checked against the Gaussian r^4 integral.
assert power(V2,2)[top]==s.factorial(5)/16
u=s.symbols("u")
# Compute projected exponential term by term, keeping the source axis arbitrary.
for axis in ((0,0,1),(R(2,7),R(-3,7),R(6,7))):
    vdot=plus(*zip(triplet,axis))
    C=plus((V2,1),(vdot,2*u),({():1},u**2))
    Z=plus(*[(power(C,i),1/s.factorial(i)) for i in range(5)])
    values=[s.expand(Z[top]).coeff(u,2*n) for n in range(3)]
    assert values==[R(15,4),R(35,4),R(63,8)], values
print("SWY-normalised massless products through u^4",values)
# Continuation of (x²)^(-6+eps). Compare the nonanalytic term with
# the marginal radial moment from angularly averaged plane waves.
eps=s.symbols("eps")
residue=s.limit(eps*pi**3*2**(2*eps-6)*s.gamma(eps-3)/s.gamma(6-eps),eps,0)
logcoef=R(15,4)*(-residue)
assert s.simplify(logcoef - R(15,4)*pi**3/(2*4**3*s.factorial(3)*s.rf(3,3)))==0
assert logcoef==pi**3/12288
print("pair threshold",logcoef,"times (p²)^3 log(p²)")

# Direct tensor contraction of the D3 photon sources. Euclidean metric.
k=s.Matrix(s.symbols("k1:5"))
eta=[s.Matrix(4,4,lambda i,j:s.LeviCivita(d,i,j,3)
              -int(i==d and j==3)+int(j==d and i==3)) for d in range(3)]
L=s.Matrix.hstack(*(e*k for e in eta))
assert (L.T*k)==s.zeros(3,1)
assert (L.T*L-s.eye(3)*k.dot(k)).applyfunc(s.expand)==s.zeros(3)
# Derive translational exchange and seagull separately by a Gaussian
# expectation, and check with direct radial integration.
r,d=s.symbols("r d",positive=True)
x=s.symbols("x:6")
f=s.exp(-r*sum((y-d)**2 if j==0 else y**2 for j,y in enumerate(x)))
one=s.simplify(s.diff(f,d,2).subs(d,0)/(2*f.subs(d,0)))
assert s.expand(one-2*r**2*x[0]**2+r)==0
assert s.integrate(h**2*(2*r**2*h-6*r)*s.exp(-r*h),(h,0,s.oo))==0
print("D3 photon tensor transverse, scalar exchange and seagull cancel")
# Local majorant, including the borderline log.
H=s.symbols("H",positive=True)
for power_s in (s.Rational(3,2),2,3):
    val=t**3*(t**(power_s-6)*t**3/3+s.integrate(h**(power_s-4),(h,t,H)))
    if power_s==3:
        want=t**3*(R(1,3)+s.log(H/t))
    else:
        want=t**power_s/3+(t**power_s-t**3*H**(power_s-3))/(3-power_s)
    assert s.simplify(val-want)==0
print("uniform local remainder powers 3/2, 2 and 3 checked")
# Boundary after restricting h=|chi|² to H, and deliberate mismatch.
edge=(pi**3/2)*s.integrate(h**2*(2*r**2*h-6*r)*s.exp(-r*h),(h,0,H))
assert s.simplify(edge+pi**3*r*H**3*s.exp(-r*H))==0
alpha,L=s.symbols('alpha L',positive=True)
a=t**2/(16*pi**3)
d2=2*pi*t**2*alpha
mismatch=s.simplify(6*d2*(1/L-1/(2*L))/(16*pi**2*s.sqrt(a)))
assert mismatch==3*s.sqrt(pi)*alpha*t/(2*L)
print("scalar mismatch per m_n",mismatch)
# Heat form factors. Set U=exp(-alpha k²), V=1. Their transforms differ
# at finite cut, but the normalised residual is constant across moments.
q=s.symbols('q',positive=True)
R0=s.integrate(s.exp(-L*q)*(s.exp(-2*alpha*q)-1),(q,0,s.oo))
assert s.simplify(R0+2*alpha/L/(L+2*alpha))==0
for n in range(3):
    weight=r**(2*n+2)*s.exp(-a*r*r)
    mean=s.integrate(r*weight,(r,0,s.oo))/s.integrate(weight,(r,0,s.oo))
    m=s.gamma(n+2)/s.gamma(n+s.Rational(3,2))
    assert s.simplify(mean/m-1/s.sqrt(a))==0
# Fixed heat kernel with pole cancelled, testing a derivative contact.
heat=s.exp(-h/(4*T))/(4*pi*T)**3
minus_delta=-(4*h*s.diff(heat,h,2)+12*s.diff(heat,h))
weighted=pi**3/2*s.integrate(h**2*s.exp(-r*h)*minus_delta,(h,0,s.oo))
assert s.simplify(weighted-12*r/(1+4*T*r)**4)==0
print("finite form-factor mismatch and derivative contact checked")
