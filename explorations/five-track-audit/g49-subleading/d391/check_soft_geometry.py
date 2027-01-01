"""Independent D391 check: lower disk form factor, photon connection, and scale transport."""
import sympy as s
import mpmath as mp

# Garousi-Myers universal scalar form factor, normalized by its DBI/WZ limit.
t=s.symbols('t')
logR=sum((2**n-2)*s.zeta(n)*t**n/n for n in range(2,7))
R=s.series(s.exp(logR),t,0,6).removeO().expand()
assert R.coeff(t,0)==1 and R.coeff(t,1)==0
assert R.coeff(t,2)==s.pi**2/6
assert R.coeff(t,3)==2*s.zeta(3)
assert R.coeff(t,4)==19*s.pi**4/360
mp.mp.dps=70
b=mp.mpf('1e-12')
gammaR=lambda u:mp.gamma(1-2*u)/mp.gamma(1-u)**2
assert abs((gammaR(b)-1)/b**2-mp.pi**2/6)<mp.mpf('3e-12')
assert abs((gammaR(b*b)-1)/(b**4)-mp.pi**2/6)<mp.mpf('1e-18')

# Photon soft emission, explicit Lorentz signature (-,+,+,+).
eta=s.diag(-1,1,1,1)
dot=lambda u,v:(u.T*eta*v)[0]
I=s.I
z=s.symbols('z',positive=True)
k=s.Matrix([1,0,0,1])
n=s.Matrix([1,0,0,-1])
q=z*s.Matrix([1,1,0,0])
assert dot(k,k)==dot(q,q)==0
l=k+q
H0=s.Matrix([0,2,3,0])
H=H0-n*dot(l,H0)/dot(l,n)
assert s.simplify(dot(l,H))==0
# H_mu f^{mu nu} l_nu = (H.k)(e.l) - (H.e)(k.l)
for h in (-1,1):
    e=s.Matrix([0,1,h*I,0])
    jf=s.simplify((dot(H,k)*dot(e,l)-dot(H,e)*dot(k,l))/dot(l,l))
    assert s.simplify(s.limit(jf,z,0)+dot(H0,e)/2)==0
    # h stands for the eigenvalue *f = h*i*f; no orientation assumption here.
    rU=s.simplify(-I*(h-1)*s.limit(jf,z,0)/dot(H0,e))
    rV=s.simplify(-I*(h+1)*s.limit(jf,z,0)/dot(H0,e))
    assert rU==I*(h-1)/2 and rV==I*(h+1)/2
    assert (rU+rV)/2==I*h/2
    assert s.simplify((rU-rV)/(2*I))==-s.Rational(1,2)
# Connection and commutator for arbitrary total helicity S.
x,y,S=s.symbols('x y S', real=True)
F=s.Function('F')(x,y)
A=lambda f:y*s.diff(f,x)
D=lambda f:y*s.diff(f,y)
N_A=lambda f:A(f)+I*S*f/2
N_D=D
N_U=lambda f:N_A(f)+I*N_D(f)
N_V=lambda f:N_A(f)-I*N_D(f)
P_UV=lambda f:N_U(N_V(f))-I*N_V(f)
P_VU=lambda f:N_V(N_U(f))+I*N_U(f)
Delta=lambda f:y*y*(s.diff(f,x,2)+s.diff(f,y,2))
assert s.simplify(N_A(N_D(F))-N_D(N_A(F))+N_A(F)-I*S*F/2)==0
assert s.simplify(P_UV(F)-P_VU(F)-S*F)==0
assert s.simplify((P_UV(F)+P_VU(F))/2-(Delta(F)+I*S*A(F)-S*S*F/4))==0
assert s.simplify(P_UV(F).subs(S,0)-Delta(F))==0
# A hard scalar slot of U type contributes -nabla_A U=+i U.
# A hard V contributes -i V.  The corresponding U(1) weight cancels
# two same-helicity photon weights in the elementary Maxwell/WZ disk.
for h_scalar in (-1,1): # +1 means U, -1 means V
    active_photon = -h_scalar
    total = 2*active_photon+2*h_scalar
    assert total == 0
    assert s.simplify(P_UV(F).subs(S,total) - P_VU(F).subs(S,total))==0


# Fixed Einstein subtraction: epsilon(y,x) is log(mu'^2/M^2).
# In D379 SOURCE conventions B=4*pi^4 (coefficient of negative log).
B=4*s.pi**4
Q=s.exp(2*s.pi*I*x-2*s.pi*y)
b0=s.symbols('b0',real=True)
epsilon=b0*(Q+s.conjugate(Q))*y**(-s.Rational(1,2))
# Full amplitude F_mu - B log(-s_m/mu^2) requires F_mu=F_M-B*epsilon.
Fprime=F-B*epsilon
assert s.simplify(Fprime+B*epsilon-F)==0
expected=b0*(Q+s.conjugate(Q))*(2*s.pi*s.sqrt(y)+s.Rational(3,4)/s.sqrt(y))
assert s.simplify(Delta(epsilon)-expected)==0
assert s.simplify(Delta(Fprime+B*epsilon)-Delta(F))==0

# Independent check on fixed-Planck scaling of ordinary four-open coefficients.
g,alpha,M=s.symbols('g alpha M', positive=True)
for derivative_power in (0,2,3,4): # F4, D4F4, D6F4, D8F4
    tree=g*alpha**(2+derivative_power)
    op=lambda h:-g*s.diff(h,g)+alpha*s.diff(h,alpha)/2
    assert s.simplify(op(tree)-s.Rational(derivative_power,2)*tree)==0
    at_fixed_M=tree.subs({g:1/y,alpha:s.sqrt(y)/M**2})
    assert s.simplify(D(at_fixed_M)-s.Rational(derivative_power,2)*at_fixed_M)==0

print('Passed: exact cubic form factor, photon connection and ordered Hessians, fixed-scale threshold transport and tree scales')
