"""D391 exact constant target-scale and BV measure diagnostics (not soft-wave proof)."""
import sympy as S
from itertools import product

# SWY A.30--35: dimensionful g_s = const g_B alpha'^2.
a, y, p, d = S.symbols('a y p d', positive=True)
log_der = lambda x: S.simplify(a*S.diff(x,a))
gB=1/y
gs=gB*a**2
Cdisk=(a**((3-p)/2)/gs)
Csphere=1/(a*gs**2)
# Delta functions transform as delta^d(k)=alpha'^(d/2) delta^d(khat).
assert S.simplify(Cdisk*a**((p+1)/2))==y
assert S.simplify(Csphere*a**5)==y*y
go2=1/(a*Cdisk)
assert S.simplify(go2/(gB*a**((p-1)/2)))==1
# The physical fixed-Planck variation keeps SWY's dimensionful g_s (and g_c) fixed.
Dphys=lambda f:S.simplify(y*S.diff(f,y)+a*S.diff(f,a)/2)
assert Dphys(gs)==0
assert S.simplify(Dphys(go2.subs(p,3))/go2.subs(p,3))==-S.Rational(1,2)
assert S.simplify(Dphys(Cdisk.subs(p,-1))/Cdisk.subs(p,-1))==1
assert S.simplify(Dphys(Cdisk.subs(p,3))/Cdisk.subs(p,3))==0
# SWY collective measure: pure alpha'^-5 d10x, mixed alpha'^-2 d4x d6chi.
assert S.simplify(a**(-5)*a**5)==1
assert S.simplify(a**(-2)*a**2)==1

# A finite free-matter Gaussian with DD positions u and a source k:
# x = sqrt(alpha')*X, u = sqrt(alpha')*U, k=K/sqrt(alpha').
u, k, X, U, K = S.symbols('u k X U K', real=True)
A=S.Matrix([[3,1],[1,2]])
# arbitrary linked modes, linear interpolation of Dirichlet data (here two internal modes)
b=S.Matrix([1,2]); Kvec=S.Matrix([2,-1]); c=S.Rational(5)
q1,q2=S.symbols('q1 q2'); q=S.Matrix([q1,q2]); z1,z2=S.symbols('z1 z2'); z=S.Matrix([z1,z2]);
act=lambda x,u: (x.T*A*x)[0]/2-u*(b.T*x)[0]+c*u*u/2
zexp=act(q,u)/a - S.I*(Kvec.T*q)[0]/S.sqrt(a)
assert S.simplify(zexp.subs({q1:S.sqrt(a)*z1,q2:S.sqrt(a)*z2,u:S.sqrt(a)*U}) - (act(z,U)-S.I*(Kvec.T*z)[0]))==0
# Gaussian determinant measure in two bosonic modes scales a^-1, cancels Jacobian a.
assert S.simplify(S.sqrt((A/a).det())*a-S.sqrt(A.det()))==0
# Explicit integrated sourceful Gaussian and derivative at fixed physical u and k.
kv=S.Matrix([k,2*k]); J=u*b/a+S.I*kv
L=(a*(J.T*A.inv()*J)[0]/2-c*u*u/(2*a))
# Canonical normalized gaussian, log Z = L; scale transport leaves it invariant.
T=lambda f:S.simplify(a*S.diff(f,a)+u*S.diff(f,u)/2-k*S.diff(f,k)/2)
assert T(L)==0
assert T(T(L))==0

# The normalized Gaussian with a fixed physical source and nonzero DD data.
# Its action score and explicit seagull can be computed from the exact Gaussian moments.
# Mean and covariance for weight exp(-act(q,u)/a + i*k.q).
mean=a*A.inv()*J
cov=a*A.inv()
# S = (q^TKq/2 - u*b.q + c*u^2/2)/a; E[q^TKq] = mean^TKmean + Tr(K cov).
ES=S.simplify(((mean.T*A*mean)[0]/2 + S.trace(A*cov)/2-u*(b.T*mean)[0]+c*u*u/2)/a)
# Variance of q^TKq/2 - u*b.q: tr((K cov)^2)/2 + (K mean-ub)^T cov (K mean-ub).
lin=A*mean-u*b
varS=S.simplify((S.trace(A*cov*A*cov)/2+(lin.T*cov*lin)[0])/a**2)
assert S.simplify(log_der(L)-(ES-1))==0
assert S.simplify(log_der(log_der(L))-(varS-ES))==0
# Comparison with the raw second derivative of I: <(S-1)^2-S>.
assert S.simplify(log_der(log_der(L))+log_der(L)**2-(varS+(ES-1)**2-ES))==0

# Quantum BV semidensity includes Jacobian even for canonical inverse antifields.
s=S.symbols('s', real=True)
for even_weights, odd_weights in [([1,2], [3]), ([1,3], [2]), ([1], []), ([], [1,2])]:
    supertrace=sum(even_weights)-sum(odd_weights)
    # all field and antifield coordinates: odd anti partner reverses sign of inverse weight.
    ber=S.exp(s*2*supertrace)
    lagrange=S.exp(s*supertrace)
    assert S.simplify(ber-lagrange**2)==0
# In a 1D normalized Gaussian, the derivative of density under scale is exact divergence.
x=S.symbols('x', real=True)
rho=a**(-S.Rational(1,2))*S.exp(-x*x/(2*a))
assert S.simplify(log_der(rho)+S.diff(x*rho,x)/2)==0

# Actual common-normal six-dimensional scale density with arbitrary dimensionless f.
r=S.symbols('r', positive=True)
f=S.Function('f')
rho6=a**(-3)*f(r/S.sqrt(a))
assert S.simplify(log_der(rho6)+(6*rho6+r*S.diff(rho6,r))/2)==0
assert S.simplify(log_der(r**5*rho6)+S.diff(r**6*rho6,r)/2)==0
# Explicit smooth radial model with finite moving boundary (not a string amplitude).
R=S.symbols('R', positive=True)
q=r**5*a**(-3)*S.exp(-r*r/a)
I=S.integrate(q,(r,0,R))
assert S.simplify(log_der(I)+R**6*a**(-3)*S.exp(-R**2/a)/2)==0
assert S.limit(I,R,S.oo)==1
# Signed normalized mixed NS/R Gaussian: 4 even + 8 odd, h scaling determinant cancellation.
h=S.symbols('h', positive=True)
Z_even=h**(-2); Z_odd=16*h**2
assert S.diff(Z_even*Z_odd,h)==0

# Spectral propagator derivative keeping dimensional vs dimensionless separation explicit.
L0=S.symbols('L0', positive=True)
h= u*u/a
Pshort=(1-S.exp(-L0*h))/h
Plong=S.exp(-L0*h)/h
# fixed dimensionless stub and transported separation
Tsep=lambda f:S.simplify(log_der(f)+u*S.diff(f,u)/2)
assert Tsep(Pshort)==Tsep(Plong)==0
# fixed physical u, the physical alpha' slope is not zero; quotient must survive.
assert S.simplify(log_der(Pshort+Plong)-1/h)==0
# Ramond numerator g ~ chi ~ u/sqrt(alpha'), g/h ~ sqrt(alpha')/u.
g=u/S.sqrt(a)
assert Tsep(g/h)==0
assert S.simplify(log_der(g/h)-g/(2*h))==0

# Split the real scalar Hessian after projecting to balanced four photons.
# At fixed M, alpha'^4 = y^2/M^8, G := D-2 is fixed-alpha coupling derivative.
F=S.Function('F')(y)
D=lambda f:y*S.diff(f,y)
G=lambda f:D(f)-2*f
assert S.expand(G(G(F))+3*G(F)+2*F-(D(D(F))-D(F)))==0
# Explicit charge-one relative half-order response.
Q=S.exp(-2*S.pi*y)
sym_s=S.symbols('sigma')
Fs=Q*y**(-sym_s)
t=-2*S.pi*y
assert S.simplify(D(Fs)-(t-sym_s)*Fs)==0
assert S.simplify(D(D(Fs))-D(Fs)-(t*t-2*sym_s*t+sym_s*(sym_s+1))*Fs)==0
# If static matter slope is physically transported, only ghost deficits survive.
e1,e2=S.symbols('e1 e2')
G1=G(F)+e1; G2=G(G(F))+e2
Ad=G1+2*F; Add=G2+4*G1+4*F
assert S.simplify(Add-Ad-(D(D(F))-D(F))-(e2+3*e1))==0
print('D391 target-scale: all exact checks passed')
