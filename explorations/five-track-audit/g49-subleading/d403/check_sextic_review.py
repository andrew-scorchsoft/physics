"""Independent D403 review checks: cutoff domains, shifted shape, outer Ramond tails."""
import mpmath as m
import sympy as s
m.mp.dps=32
Q=lambda x:2/m.expm1(x)
C=lambda x:1+Q(x)
f=lambda x:1/(2*m.sinh(x/2)**2)
log1=lambda x:m.log(-m.expm1(-x))
tol=m.mpf("1e-24")

# Crossing integral via u<=v, not by piecewise y overlap.
for e in map(m.mpf,[".09",".017"]):
    c=lambda x:3+x*x/(1+x)
    integ=lambda fn:m.quad(fn,[e,1,5,m.inf])
    p2_triangle=2*integ(lambda u:u*f(u)*Q(u))
    p2_y=e*Q(e)**2+integ(lambda y:Q(y)**2)
    assert abs(p2_triangle-p2_y)<tol
    zc=integ(lambda x:f(x)*c(x))-C(e)*c(0)
    M=integ(lambda x:x*f(x))
    p1=(integ(f)-C(e))*(integ(lambda x:f(x)*(c(x)-x))-C(e)*c(0))
    p3=integ(lambda y:-2*f(y)*log1(y))-C(e)*M
    assert abs(p1+p2_triangle+p3+zc)<tol
print("crossing via triangular domain, independent c(s): PASS")

# Symmetric removed pair length change to angle.
# 2 L(s) / s² ds -> 2 sqrt(3) (csc² u-1) du, primitive
# is 2 sqrt(3) (-cot u-u).
u=s.symbols("u",positive=True)
ss=2/s.sqrt(3)*s.sin(u)
intform=2*(2*s.cos(u))/ss**2*s.diff(ss,u)
expected=2*s.sqrt(3)*(1/s.sin(u)**2-1)
assert s.simplify(intform-expected)==0
# finite primitive lower endpoint expansion: 2√3 cot u0 − 4/e -> 0.
eps=s.symbols("eps",positive=True)
cot_u0=s.sqrt(1-3*eps**2/4)/(s.sqrt(3)*eps/2)
assert s.limit(2*s.sqrt(3)*cot_u0-4/eps,eps,0)==0
print("removed symmetric triple area: PASS")

# Asymmetric log shape difference, direct NS wall and bounded radial sliver.
t=s.symbols("t",positive=True)
beta=t*t*(1-t)**2*(1+3*t)
A=2*(1-t)/t+1-t/(1-t)-t
G=1+t**(-2)+(1-t)**(-2)
shift_N=s.simplify(s.integrate(A*s.diff(beta,t),(t,0,s.Rational(1,2)))
    -s.integrate(A.subs(t,1-t)*s.diff(beta,t),(t,s.Rational(1,2),1))
    -2*s.integrate(G*beta,(t,0,1)))
assert shift_N==s.Rational(17,96)
betam=s.lambdify(t,beta,"mpmath")
R0=lambda t:1/m.sqrt(1-t+t*t)
R=lambda t:R0(t)*m.exp(betam(t))
# Direct bulk primitive with full finite δ and shape subtraction; do each half.
M=lambda a,k:(a*Q(a)-2*log1(a))/(k*k)
T=m.mpf(40)
def primitive_wall(r): return 4*m.log(m.sinh(r/4))-m.log(m.sinh(r/2))
def ramp(Rf,d):
    left=m.quad(lambda t:(M(d*Rf(t),1)+M(d*Rf(t)*(1-t),1-t))/2,[0,.5])
    right=m.quad(lambda t:(M(d*Rf(t),1)+M(d*Rf(t)*t,t))/2,[.5,1])
    return left+right-primitive_wall(T)+primitive_wall(d*Rf(m.mpf(".5")))+T/2
for d in map(m.mpf,[".001",".00001"]):
    shift_R=ramp(R,d)-ramp(R0,d)
    err=abs(shift_R-m.mpf(17)/96)
    assert err < 3*d*d
print("asymmetric collar (17/96), independent finite δ Ramond integral: PASS")

# Tails derived directly from rectangular/angular bulk integrals; compare with wall.
for L in map(m.mpf,["2","7","14"]):
    T=2*L
    wallcorr=-4*log1(L)+log1(T)
    # integrate radial tail's angular factor algebraically by exact f derivative.
    radial=m.quad(lambda rr:rr*f(rr)/2 + C(rr/2)-C(rr),[T,T+1,T+10,m.inf])
    square=m.quad(lambda xx:Q(xx)-Q(2*xx)+xx*f(xx),[L,L+1,L+10,m.inf])
    assert abs(radial-(T*Q(T)/2+wallcorr))<tol
    assert abs(square-(L*Q(L)+wallcorr))<tol
    # independently compute diagonal correction from tail of coth minus 1
    wc=m.quad(lambda rr:(2*Q(rr/2)-Q(rr))/2,[T,T+1,T+10,m.inf])
    assert abs(wc-wallcorr)<tol
    assert abs(wc-radial+T/m.expm1(T))<tol
    assert abs(wc-square+2*L/m.expm1(L))<tol
    print("L",float(L),"radial residual",float(wc-radial),"square residual",float(wc-square))
print("matched finite outer reduced cuts: PASS")
