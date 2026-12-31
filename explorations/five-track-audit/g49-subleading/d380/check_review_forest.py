"""Independent checks, do not import the original D380 forest script."""
import itertools
import sympy as s
import mpmath as m
# Canonical independent two-form components: exact incidence for dLambda.
K=s.Matrix([1,2,-3,1,4,0,-2,1,3,1]); n=len(K)
pairs=list(itertools.combinations(range(n),2))
D=s.zeros(len(pairs),n)
for a,(i,j) in enumerate(pairs):
    D[a,j]=K[i]; D[a,i]=-K[j]
Q=(K.T*K)[0]
P=D*D.T/Q
assert P*P==P and P.trace()==n-1
assert D.T*D==Q*s.eye(n)-K*K.T
# Gaussian one-form change gives longitudinal two-form covariance P/Q.
assert D*(s.eye(n)/Q**2)*D.T==P/Q

# Four-dimensional independent curvature forms and Euclidean Hodge operator.
J=s.zeros(6)
J[0,5]=J[5,0]=1; J[1,4]=J[4,1]=-1; J[2,3]=J[3,2]=1
assert J*J==s.eye(6) and J.trace()==0
f=s.Matrix(s.symbols('f0:6'))
I=2*(f.T*f)[0]; P0=2*(f.T*J*f)[0]
grad=lambda F:s.Matrix([s.diff(F,v) for v in f])
lap=lambda F:s.expand(sum(s.diff(F,v,2) for v in f))
eq=lambda a,b:s.expand(a-b)==0
assert eq(lap(I**3),120*I**2)
assert eq(lap(I*P0**2),16*I**2+56*P0**2)
assert eq(lap((I**3-I*P0**2)/128),(13*I**2-7*P0**2)/16)
print("independent 10D longitudinal projector and 4D sextic trace: exact")

# Non-diagonal covariance/multivariate interacting heat identity.
x,y=s.symbols('x y')
z=s.Matrix([x,y]); C=s.Matrix([[3,1],[1,2]])
S=(x*x+2*y*y)/2+x*x*y*y/7+x**3*y/11
G=lambda F:s.Matrix([s.diff(F,u) for u in z])
H=s.hessian(S,z)
dc=lambda F:s.trace(C*s.hessian(F,z))
E=G(S)
# Derive heat differentiation via e^-S and polynomial product identity,
# independent of explicit symbolic differentiation of exponentials.
on_g=lambda p:s.expand(dc(p)-2*(G(p).T*C*E)[0]+p*((E.T*C*E)[0]-dc(S)))
d1=on_g(s.Integer(1))/2
d2=on_g(on_g(s.Integer(1)))/4
rhs=dc(dc(S))/4-(E.T*C*G(dc(S)))[0]-s.trace(C*H*C*H)/2+(E.T*C*H*C*E)[0]
assert s.expand(-d2+d1**2-rhs)==0
print("non-diagonal finite heat contraction through second order: exact")

# Differentiate Gaussian directly with angular average, not Schwinger identity.
coef=lambda b:-s.Rational(b,b+1)+s.Rational(b*b,2*(b+1)**2)
assert coef(0)-2*coef(1)+coef(2)==s.Rational(11,36)
m.mp.dps=40
# Actual shift covariance normalized positive, integrate by parts exact once
# then independently evaluate h' and h'' (rather than original h times q).
for R in [1,10,100,1000,10000]:
    def h(q):
        k=2*(m.expint(2,q/R)-m.expint(3,q/R))
        hp=2*(m.expint(2,q/R)-m.expint(1,q/R))/R
        e=m.exp(-q)
        return k*(1-e)**2, hp*(1-e)**2+2*k*e*(1-e)
    # Integration of second derivative by parts once yields
    # h'+(q/2)h'' -> ((1+q)/2) h' after boundary and exponential weighting.
    direct=m.quad(lambda q:m.exp(-q)*(1+q)*h(q)[1]/2,[0,1,m.inf])
    exact=m.quad(lambda q:m.exp(-q)*q*h(q)[0]/2,[0,1,m.inf])
    assert abs(direct-exact)<m.mpf('1e-35')
    print("actual shift covariance R",R,"p10 Taylor derivative",m.nstr(direct,16))
assert abs(direct-m.mpf(11)/36)<m.mpf('.002')
print("all independent checks passed")
