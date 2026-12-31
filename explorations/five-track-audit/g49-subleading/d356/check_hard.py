"""D356. Ordinary ++-- tensors and the odd singleton disk, in stripped units."""
from itertools import product
import sympy as s

# b, M, L, d, a = w, mu, lambda, chi and theta counts.
def singles(sign):
    for b, m, l, d, a in product(range(5),repeat=5):
        g = 2*b+3*(m+l)+2*d-4
        j = a+2*sign
        if (0 <= g <= 4 and b+m >= 2 and (b+m)%2 == 0 and
            0 <= j <= b+l and (b+l-j)%2 == 0 and (m-l+a+2*d)%4 == 0):
            yield (a,g,b,m,l,d)
p,n = list(singles(1)),list(singles(-1))
rows = set()
for four in product(p,p,n,n):
    if sum(x[0] for x in four)==8 and sum(x[1] for x in four)<=4:
        rows.add(tuple(sorted((a,g) for a,g,*_ in four)))
assert rows=={((0,0),(0,0),(4,0),(4,0)),((0,0),(0,4),(4,0),(4,0)),
              ((0,0),(0,0),(4,0),(4,4)),((0,0),(1,3),(3,1),(4,0))}
print("singleton (theta,grade)", sorted(rows))

# Arbitrary dotted columns. Divide out the common <34>^4.
z = s.symbols('z0:8')
def sq(i,j):
    return z[2*i]*z[2*j+1]-z[2*j]*z[2*i+1]
S=sum(sq(0,i)**2*sq(j,k)**2 for i,j,k in [(1,2,3),(2,1,3),(3,1,2)])
odd=0
for i,j in product((0,1),(2,3)):
    k,l = 1-i,5-j
    # Average a polarised fourth moment: W_i W_ij W_k W_l.
    ang=sq(i,k)**2*sq(i,l)*sq(j,l)+sq(i,l)**2*sq(i,k)*sq(j,k)
    odd+=s.cancel(-sq(j,k)*ang/sq(i,k))
assert s.expand(odd+2*S)==0
r=s.symbols('r', positive=True)
mom=lambda m:s.gamma(s.Rational(7+m,2))/s.gamma(s.Rational(7,2))
assert s.simplify(mom(3)/mom(1))==4 and s.simplify(mom(-1)/mom(1))==s.Rational(1,3)
print("odd sum/S = -2; labelled pair factor",5*mom(-1)/mom(1))

# Dot product of H charges minus product of superghost powers.
q=s.Rational(1,2)
W=(q,-q,0,0,0,-1)
L=(q,-q,q,q,q,-q)
T=(-q,q,-q,-q,-q,q)
J=(-1,1,0,0,0,0)
def exponent(a,b):
    return sum(i*j for i,j in zip(a[:-1],b[:-1]))-a[-1]*b[-1]
assert [exponent(a,b) for a,b in ((W,T),(W,L),(T,L),(T,J),(L,J))]==[0,0,-1,1,-1]
assert not any(2*w+t+l+j for w,t,l,j in zip(W[:5],T[:5],L[:5],J[:5]))
u,v,x,d,e=s.symbols('u v x d e',positive=True)
kernel=1/(s.sqrt(u)*(u-v)*(1+v))
fixed = s.simplify(kernel.subs(u,v*x**2)*(2*v*x))
assert s.simplify(fixed-2/(s.sqrt(v)*(1+v)*(x*x-1)))==0
assert s.simplify(fixed+fixed.subs(x,1/x)/x**2)==0
assert s.integrate(1/(s.sqrt(v)*(1+v)),(v,0,s.oo))==s.pi
Lx=s.log((x-1)/(x+1))
assert s.simplify(s.diff(Lx,x)-2/(x*x-1))==0
assert s.limit(s.tanh(d/4)/s.tanh(e*d/4),d,0,dir='+')==1/e
print("ordinary odd disk: equal collars 0, right/left widths e -> -pi log(e)")

# Four distinct SO(6) spin weights. The first two theta's are raised.
normal=[(-q,-q,-q),(-q,q,q),(q,-q,q),(q,q,-q)]
theta=[((-q,q) if i<2 else (q,q))+z+((q,) if i<2 else (-q,))
       for i,z in enumerate(normal)]
left=(-1,-1,0,0,0,0)
for i,a in enumerate(theta):
    assert exponent(a,W)==(0 if i<2 else -q)
    assert exponent(a,left)==(0 if i<2 else -1)
    for b in theta[:i]:
        assert exponent(a,b)==0
assert all(2*W[j]+sum(a[j] for a in theta)+left[j]==0 for j in range(5))
m=lambda k:s.binomial(2*k,k)/4**k
mat=s.Matrix(4,4,lambda i,j:m(i+j+1)-m(i+j+2))
rad=24*mat.det()
assert rad==s.Rational(3,2**33)
# Independent expansion of the two Vandermonde determinants.
from itertools import permutations
def sign(p):
    return (-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
def mm(k):
    return s.factorial2(2*k-1)/s.factorial2(2*k)
def moment(k):
    return mm(k+1)-mm(k+2)
perms=list(permutations(range(4)))
assert sum(sign(p)*sign(q)*s.prod(moment(i+j) for i,j in zip(p,q))
           for p in perms for q in perms)==rad
# Integrated insertion from a traceless wave-dependent change of w.
dC,dD,emm,epm=-4,-2*3+8,4,2
assert 6*dC+2*dD+5*emm==0 and emm==2*epm
print("minus disk radius derivative / sigma =",rad,"; transported variation 0")
