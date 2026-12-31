"""NSNS ξ PCO rational Wick check and pure D3 physical RR residue rank test."""
import sympy as s
from itertools import combinations
z,t,x,y,u=s.symbols('z t x y u')
xs=[z,t,x,u]
def V(a):
    return s.prod(a[i]-a[j] for i,j in combinations(range(len(a)),2))
B=s.factor(s.diff(sum((-1)**i/(y-a)*V([b for j,b in enumerate(xs) if i!=j]) for i,a in enumerate(xs)),u).subs(u,x))
B0=-(x-t)**2*(z-t)*(x-z)**2/((y-t)*(y-x)**2*(y-z))
assert s.cancel(B-B0)==0
E=(y-z)**2*(y-t)**2*(y-x)**4/((z-t)*(z-x)**2*(t-x)**2)
T=s.cancel(E*B/(y-x)**2)
assert s.cancel(T+(y-t)*(y-z))==0
G=s.cancel(-s.Rational(1,4)*(s.diff(T,y)-2*T/(y-x)))
assert s.cancel(G-(z+t-2*x)/4+(x-z)*(x-t)/(2*(y-x)))==0
Gsym=s.cancel(G.subs({z:s.I,t:-s.I,x:0}))
assert Gsym==-1/(2*y)
assert Gsym.subs(y,s.I)==s.I/2 and Gsym.subs(y,-s.I)==-s.I/2
a,b=s.symbols('a b',nonzero=True)
F=s.series(G.subs(y,x+a*u+b*u**2),u,0,1).removeO().expand()
assert s.cancel(F.coeff(u,0)-(z+t-2*x)/4-(x-z)*(x-t)*b/(2*a*a))==0
# Clifford rank trace for RR F1 and one pure D3 massless open state.
I=s.I
P=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
Gm=[]
for j in range(5):
    for p in P[:2]:
        Gm.append(s.kronecker_product(*([P[2]]*j+[p]+[s.eye(2)]*(4-j))))
prod=lambda gs:s.prod(gs,start=s.eye(32))
chi=I**5*prod(Gm)
assert chi**2==s.eye(32)
Pm=(s.eye(32)-chi)/2
M3=prod(Gm[:4])
assert all(s.trace(Pm*g*M3*e)==0 for g in Gm for e in Gm)
assert all(s.trace(Pm*g*e)==16*int(i==j) for i,g in enumerate(Gm) for j,e in enumerate(Gm))
print('Exact Wick rational PCO dependence, ξ coordinate jets and D3/DD Clifford rank traces pass.')
# Mixed-side vertical average and absence of a finite endpoint jet.
D=y*(y-z)*(y-t)
def vertical(a,b,Y):
    f=1/(y-a)-1/(y-b)
    return s.cancel((-s.Rational(1,4)*(2*D*s.diff(f,y)+s.diff(D,y)*f)).subs(y,Y))
assert vertical(z,0,t)==-z/4 and vertical(t,0,z)==-t/4
vavg=s.cancel((vertical(z,0,t)+vertical(t,0,z))/2)
assert vavg==-(z+t)/8
Delta=s.symbols('delta',positive=True)
# theta = pi - delta: even numerator, odd denominator.
Vdd=(-(-2*s.cos(Delta))/8)*(5+3*s.cos(Delta))/(2*s.I*s.sin(Delta))
assert s.limit(Vdd-s.limit(Delta*Vdd,Delta,0)/Delta,Delta,0)==0
alpha,q,ap,B=s.symbols('alpha q ap B',positive=True)
w=q*(s.I*ap-B)
logphase=s.series(s.log((2*alpha-w)/(2*alpha+w)),q,0,3).removeO().expand()
assert s.simplify(logphase+w/alpha)==0
assert s.limit(8/(2*s.atan(ap*q/(2*alpha)))-8*alpha/(ap*q),q,0)==0
print('Symmetric vertical mean, Möbius phase, and absence of finite DD endpoint jet pass.')
# Symmetric NN pure scalar/open-vector cell: bosonic ∂X contraction cancels,
# antisymmetric two-fermion current has zero symmetric reflected screen trace.
assert 1/(-s.I)+1/s.I==0
E=s.Matrix(4,4,lambda i,j:s.Symbol(f'e{min(i,j)}{max(i,j)}'))
F=s.Matrix(4,4,lambda i,j:0 if i==j else (1 if i<j else -1)*s.Symbol(f'f{min(i,j)}{max(i,j)}'))
assert s.expand(sum(E[i,j]*F[i,j] for i in range(4) for j in range(4)))==0
print('Pure scalar/open-vector symmetric cell contraction vanishes.')
# Conditional h integral and tail powers for the isolated g r0 C(h) source.
h,r,a=s.symbols('h r a',positive=True)
assert s.simplify(r*s.integrate(h**3*s.exp(-h*r),(h,0,s.oo))/s.integrate(h**2*s.exp(-h*r),(h,0,s.oo)))==3
for n in range(3):
    norm=s.integrate(r**(2*n+2)*s.exp(-a*r*r),(r,0,s.oo))*2
    assert s.simplify(norm*a**s.Rational(2*n+3,2)-s.gamma(s.Rational(2*n+3,2)))==0
    raw=s.integrate(r**(2*n+6)*s.exp(-h*r),(r,0,s.oo))*h*h
    assert s.simplify(raw*h**(2*n+5)-s.factorial(2*n+6))==0
print('Isolated scalar insertion conditional Gamma bound and tail powers pass.')
