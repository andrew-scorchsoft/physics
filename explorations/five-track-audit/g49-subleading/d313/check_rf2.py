"""Independent n=1 disc normalisation, two-derivative test and plumbing. SymPy + mpmath."""
from itertools import combinations
import sympy as S
from sympy import I, Matrix, LeviCivita, pi, simplify
from sympy.physics.matrices import msigma
import mpmath as mp

def eta(sign):
    def component(a, i, j):
        if max(i,j) < 3:
            return LeviCivita(a,i,j)
        return sign*(int(i==3 and j==a)-int(j==3 and i==a))
    return [Matrix(4,4,lambda i,j: component(a,i,j)) for a in range(3)]

E, D = eta(1), eta(-1)
k = Matrix([1,I,0,0])
e = Matrix([0,0,1,-I])
v = Matrix([(e.T*f*k)[0] for f in E])
H = Matrix(3,3,lambda a,b: (k.T*E[a]*D[b]*k)[0])
assert all((e.T*f*k)[0]==0 for f in D)
assert v.dot(v.conjugate())==8
assert k.dot(k)==e.dot(e)==k.dot(e)==k.dot(e.conjugate())==0
K=k.dot(k.conjugate())*e.dot(e.conjugate())
assert K==4

# Ordered exterior products of theta_(alpha,A) in lexicographic order.
def mul(lhs,rhs):
    out={}
    for m,x in lhs.items():
        for n,y in rhs.items():
            if m&n:
                continue
            sig=sum((m>>(i+1)).bit_count() for i in range(8) if n & (1<<i))
            out[m|n]=out.get(m|n,0)+(-1)**sig*x*y
    return {m:S.expand(x) for m,x in out.items() if S.expand(x)!=0}

def form(vec,sigma):
    T=sum((x*msigma(a+1) for a,x in enumerate(vec)),S.zeros(2))
    M=S.kronecker_product(T*(I*msigma(2)),sigma)
    assert M.T==-M
    return {(1<<i)|(1<<j):2*M[i,j] for i,j in combinations(range(8),2) if M[i,j]}

def desc(vec,h):
    # SWY (3.8) with three factors i, couplings and W^b stripped.
    out={}
    for sigma in E+[I*f for f in D]:
        for mask,c in mul(form(vec,sigma),form(h,sigma)).items():
            out[mask]=out.get(mask,0)+c
    return out

theta=sum(mul(desc(v,H[:,b]),desc(v.conjugate(),H[:,b].conjugate())).get(255,0)
          for b in range(3))
assert theta == 3*2**9*768, theta
g,ap=S.symbols('g ap',positive=True)
a=g/(16*pi**3)
c2=2*pi*g*ap**2
vac=pi**4*(pi/a)**S.Rational(3,2)*g**S.Rational(7,2)/(4*pi**14*ap**2)
assert simplify(vac-16*g**2/(pi**4*ap**2))==0
Q=-2*ap*k.dot(k.conjugate())
inst=vac*(2*pi*I)*(-c2)*ap**2/(24*256)**2*theta/(2*a)
ratio=simplify(inst/(-I*g*K))
assert simplify(ratio-pi*g*Q**2/4)==0
print('theta contraction, elementary ratio:',theta,ratio)

# Reduced Bose sum, vertical ghost and stub geometry.
z,p,q,b,y=S.symbols('z p q b y',positive=True)
def kernel(weight):
    return ((1+z)/(4*S.sqrt(z))-p*z**weight/2)/(1-z)**2
assert simplify(kernel(1)+kernel(-1)-2*kernel(0)+p/(2*z))==0
bc=(z-1)/y+1/(y-z)-z/(y-1)
dy=y*(y-z)*(y-1)
assert simplify(bc*dy**2/(z*(z-1))-dy)==0
t=q/b**2/(1+q/(4*b**2))**2
assert simplify(S.limit(t/q,q,0)-1/b**2)==0
assert simplify(S.diff(t,q)/t-1/q+2/(q+4*b**2))==0
# Finite wall with PCO in cluster at 1 and another moved from z to a fixed generic point.
f=1/(y-z)-1/(y-3)
wall=S.cancel((2*dy*S.diff(f,y)+S.diff(dy,y)*f).subs(y,1))
assert S.limit(wall,z,1)==1
print('Bose, plumbing, vertical wall OK')

# Two more derivatives. Raw radial r=bar w w, vacuum measure r^2 exp(-a r²) dr.
def moment(n,l):
    return a**(-S.Rational(l,2))*S.gamma(n+S.Rational(3+l,2))/S.gamma(n+S.Rational(3,2))
phase=lambda n:simplify(-pi**2*moment(n,-1)/S.sqrt(g))
merge=simplify(6*moment(0,1)/moment(0,2)*pi**2/2/S.sqrt(g))
assert (phase(0),phase(1),merge)==(-S.Rational(1,2),-S.Rational(1,3),1)
# Fourier coefficient of Z_s after exp(-2πy), y→∞.
def fourier(s):
    return simplify(2*pi**s/S.gamma(s))
f1,f2=fourier(1)/2,fourier(S.Rational(3,2))
goal=f2/f1/2
assert goal==2
B=simplify(goal*S.sqrt(g)/(2*g*moment(0,1)))
assert B==1/(8*pi)
assert simplify(phase(1)+merge+B*S.sqrt(g)*moment(1,1)-goal)==0
print('phase 0, phase 1, merge, B:',phase(0),phase(1),merge,B)

# Independent real quadrature, the endpoint at x=0 has been made regular.
mp.mp.dps=55
def kernel_int(p):
    return mp.quad(lambda x: 4*mp.expm1(-p*x)*mp.exp(-x)/(-mp.expm1(-2*x))
                   if x else -2*p,[0,1,mp.inf])
for h in [mp.mpf('0.5'),mp.mpf('-0.25'),mp.mpf('0.01')]:
    ref=2*(mp.digamma(mp.mpf('0.5'))-mp.digamma((1+h)/2))
    assert abs(kernel_int(h)-ref)<mp.mpf('1e-45')
slope=mp.quad(lambda x:2*x/mp.sinh(x) if x else 2,[0,1,mp.inf])
assert abs(slope-mp.pi**2/2)<mp.mpf('1e-45')
print('direct quadrature OK')
