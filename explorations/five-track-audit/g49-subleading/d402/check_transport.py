"""Finite affine auxiliary pushforward, mixed contact ledger, and projected controls.
Analytic Gaussian contour, not a worldsheet calculation. Python/SymPy/mpmath.
"""
import sympy as s
import mpmath as mp

rat = s.Rational
expand = lambda x: s.factor(s.cancel(s.expand(x)))
C,k,j,U,T,A,d,b = s.symbols('C k j U T A delta b', real=True)
# x_old = b*x_new + d. Treat the even Jacobian b via its positive branch.
kp = k*b*b
jp = b*(j-k*d)
Up = U+C*j*d/2-C*k*d*d/4
Tp = b*T
Ap = A+T*d  # log b is compensated separately by -log(kp/k)/2
assert expand(Up+C*jp**2/(4*kp)-U-C*j*j/(4*k)) == 0
assert expand(Ap+Tp*jp/kp-Tp*Tp/(C*kp)-(A+T*j/k-T*T/(C*k))) == 0
assert expand(kp/k-b*b) == 0
print("Affine Gaussian action, determinant, linear log-density and measure exactly invariant")
# Exact source Hessian, including the exchanged auxiliary pair contact.
z1,z2=s.symbols("z1 z2")
kz=1+z1/7+z2/11+z1*z2/13
jz=rat(2,3)+z1/2-z2/3+z1*z2/17
uz=z1/29+z2/5-z1*z2/19
eff=uz+C*jz*jz/(4*kz)
ji,k_i=s.diff(jz,z1),s.diff(kz,z1)
jj,k_j=s.diff(jz,z2),s.diff(kz,z2)
jij,kij=s.diff(jz,z1,z2),s.diff(kz,z1,z2)
grad=s.diff(uz,z1)+C*jz*ji/(2*kz)-C*jz*jz*k_i/(4*kz*kz)
hess=(s.diff(uz,z1,z2)+C*(ji-jz*k_i/kz)*(jj-jz*k_j/kz)/(2*kz)
      +C*jz*jij/(2*kz)-C*jz*jz*kij/(4*kz*kz))
assert expand(s.diff(eff,z1)-grad)==0
assert expand(s.diff(eff,z1,z2)-hess)==0
print("Source gradient and pair Hessian include the correctly signed exchanged auxiliary term")

# Independent contour quadrature with source-dependent centre, metric, shift,
# tadpole and scale. The Jacobian is included as an ordinary multiplier.
mp.mp.dps=40
def numeric_integral(q1,q2,transformed):
    c=mp.mpf(17); kk=mp.mpf("1.3")+q1/5+q2/3
    jj=mp.mpf(".42")+q1/7-q2/11+q1*q2/13
    uu=mp.mpf(".2")-q1/9+q2/8; tt=mp.mpf(".6")+q1/13+q2/7
    aa=q1/12+q2/17; bb=mp.mpf("1.27")+q1/2
    dd=mp.mpf(".31")+q2/4-q1/5
    mult=mp.mpf(1)
    if transformed:
        mult=bb
        uu+=c*jj*dd/2-c*kk*dd**2/4
        aa+=tt*dd
        jj=bb*(jj-kk*dd); kk*=bb**2; tt*=bb
    mean=(jj-2*tt/c)/kk
    integrand=lambda u: mult*mp.exp(-uu+aa+c*kk*(mean+1j*u)**2/4-(c*jj/2-tt)*(mean+1j*u))
    return mp.re(mp.quad(integrand,[-mp.inf,0,mp.inf]))
for q1,q2 in ((mp.mpf(0),mp.mpf(0)),(mp.mpf(".19"),mp.mpf("-.08")),
              (mp.mpf("-.21"),mp.mpf(".25"))):
    assert abs(numeric_integral(q1,q2,True)/numeric_integral(q1,q2,False)-1)<mp.mpf("1e-32")
print("Independent imaginary-contour quadrature agrees at three nontrivial two-source points")

# Weak-coupling polynomial expansion: X=xi/epsilon, C=epsilon^-2.
# J=epsilon*j1+epsilon^2*j2, k=1+epsilon*k1.
j1,j2,k1,d1,d2,u0,u1,m1,t1 = s.symbols("j1 j2 k1 d1 d2 u0 u1 m1 t1")
j1p = j1-d1
j2p = j2-d2-k1*d1
u0p = u0+j1*d1/2-d1**2/4
u1p = u1+(j2*d1+j1*d2)/2-k1*d1*d1/4-d1*d2/2
s0 = lambda a,b: a+b*b/4
s1 = lambda U,j,J,K: U+j*J/2-K*j*j/4
assert expand(s0(u0p,j1p)-s0(u0,j1)) == 0
assert expand(s1(u1p,j1p,j2p,k1)-s1(u1,j1,j2,k1)) == 0
assert expand(m1+t1*d1-k1/2+t1*j1p-(m1-k1/2+t1*j1)) == 0
print("All direct contacts through half order, including quadratic shift and tadpole, cancel")

# Integration over the actual saturated leading SWY measure.
R,H,a,u,m,n = s.symbols("R H a u m n", real=True)
def gamma_moment(N, power_R, power_H):
    # Conditional H~Gamma(3, rate R), R density R^(N+2)*exp(-R^2).
    assert N+3+power_R-power_H>0
    return (s.gamma(3+power_H)/2
            *s.gamma(rat(N+3+power_R-power_H,2))/s.gamma(rat(N+3,2)))
def mean_poly(expr,N):
    return s.simplify(sum(c*gamma_moment(N,*pq)
             for pq,c in s.Poly(s.expand(expr),R,H).terms()))
for N in (0,2,4,6):
    M=gamma_moment(N,1,0)
    assert s.simplify(gamma_moment(N,0,1)/M-rat(6,N+2))==0
    assert s.simplify(gamma_moment(N,3,0)/M-rat(N+4,2))==0
    assert s.simplify(gamma_moment(N,2,1)/M-3)==0
    assert s.simplify(gamma_moment(N,1,2)/M-rat(24,N+2))==0
    if N>0:
        assert s.simplify(gamma_moment(N,0,3)/M-rat(240,N*(N+2)))==0
# Signed radial ledger and projection.
lR,lH,pR,pH,s30,s21,s12,s03 = s.symbols("lR lH pR pH s30 s21 s12 s03")
def radial(N):
    v=(lR+N*pR)*R+(lH+N*pH)*H-s30*R**3-s21*R**2*H-s12*R*H**2
    if N>0: v-=s03*H**3
    return v
def projected(N):
    out=lR+N*pR-rat(N+4,2)*s30-3*s21+(6*(lH+N*pH)-24*s12)/(N+2)
    if N>0: out-=rat(240,N*(N+2))*s03
    return out
for N in (0,2,4,6):
    assert expand(mean_poly(radial(N),N)/gamma_moment(N,1,0)-projected(N))==0
assert expand((3*projected(4)-4*projected(2)+projected(0)).subs(s03,0)-(4*pR-2*s30))==0
# Omit the quadratic companion in U1. This produces an even defect,
# although pure R=0, a=0, and odd-in-a tests are blind.
x1=2*R-a*H/4
shift=a*H/4; K=m*R
J2=-K*shift
U1=m*R**3-K*shift**2/4
assert expand(s1(U1,x1,J2,K))==0
miss=s1(m*R**3,x1,J2,K)
assert expand(miss-m*a*a*R*H**2/64)==0
for N in (0,2,4):
    defect = -mean_poly(miss,N)/gamma_moment(N,1,0)
    assert expand(defect+rat(3,8)*m*a*a/(N+2))==0
print("Even missing U1 companion induces normalized row defect −3*m*a²/[8(N+2)]")
# Both auxiliary source directions, h and wbarw, simultaneously.
dh,dr=s.symbols("d_H d_R")
shift2=a*(dh*H+dr*R)
miss2=m*R*shift2**2/4
S30=m*a*a*dr*dr/4; S21=m*a*a*dh*dr/2; S12=m*a*a*dh*dh/4
assert expand(miss2-S30*R**3-S21*R**2*H-S12*R*H**2)==0
# Formal adversarial tune: a pure-isolated-invisible mixed Yukawa/density
# correction of H and R marks hides the error in two protected model rows,
# not in the quartic/source test. This is the known radial-family loophole.
tuned=(4*S30+3*S21)*R+(4*S12-rat(2,3)*S30)*H-miss2
for N in (0,2):
    assert mean_poly(tuned,N)==0
assert expand(mean_poly(tuned,4)/gamma_moment(4,1,0)+rat(2,3)*S30)==0
print("Simultaneous shift plus formal mixed residuals can hide in lower rows only at cost of nonzero quartic/source obstruction")
# Independent numerical radial/conditional integration of this missing contact.
# Integrate H first (exact gamma recurrence); independent numerical R quadrature.
for N in (0,2,4):
    den=mp.quad(lambda r: r**(N+2)*mp.exp(-r*r),[0,1,mp.inf])
    rn=mp.quad(lambda r: r**(N+3)*mp.exp(-r*r),[0,1,mp.inf])/den
    # a=4, m=1 -> miss=R H^2/4 and conditional H²=12/R².
    miss_n=mp.quad(lambda r: -3*r**(N+1)*mp.exp(-r*r),[0,1,mp.inf])/den
    assert abs(miss_n/rn+mp.mpf(6)/(N+2))<mp.mpf("1e-32")
print("Independent numerical radial quadrature reproduces quadratic negative control")

# A xi-dependent light w map: div(E[X_light]*rho) is not
# E[div(X_light)]*rho with only the naive action derivative at xi_c.
# The imaginary auxiliary Gaussian has E[X]=x1 and Var(X)=-2.
SR=2*R+H
correct=lambda N: u*((12+2*N)*x1-2*R*x1*SR+2*R*s.diff(x1,R))
naive=lambda N: u*((12+2*N)*x1-2*R*x1*SR)
for N in (0,2,4,6):
    assert mean_poly(correct(N),N)==0
    assert expand(mean_poly(naive(N),N)/gamma_moment(N,1,0)+4*u)==0
# Direct auxiliary contour quadrature of the covariance term.
for center in (mp.mpf(".4"),mp.mpf("-.2"),mp.mpf("1.7")):
    gauss=lambda t: mp.exp(-t*t/4)
    den=mp.quad(gauss,[-mp.inf,0,mp.inf])
    covariance=mp.quad(lambda t:(center+1j*t)*1j*t*gauss(t),[-mp.inf,0,mp.inf])/den
    assert abs(covariance+2)<mp.mpf("1e-32")
print("Transported w divergence contains +4uR covariance: omitting it gives false −4u in every row")

# Independent root GROUND-RESPONSE audit, extended to raw matched NS, R,
# photon and measure shifts in the separated geometric orbit.
h,J = s.symbols("h J", positive=True)
b,f,p,eta,t = s.symbols("b f p eta t")
Z = h*h/(h*h-J*J)
pert = s.diff((1+eta*t*h)*(h+f*t*h*h)**2/
              ((h+b*t*h*h)**2-J*J*(1+p*t*h)**2),t).subs(t,0)
assert expand(pert/Z/h-(eta+2*f-2*(b-p*(J/h)**2)/(1-(J/h)**2)))==0
F=lambda p:16*p*(p+2)*(p-1)*(p+1)
for N in range(2,7):
    # nth J^(2N) coefficient before applying two six-D Laplacians.
    coefficient = s.series(pert,J,0,2*N+1).removeO().expand().coeff(J,2*N)
    assert expand(coefficient/h**(1-2*N)-(eta+2*(f-b)+2*N*(p-b)))==0
def row(N):
    return rat(2*N-3,2*N+1)*(eta+2*(f-b)+2*N*(p-b))
curv=expand(3*sum(w*row(N) for w,N in zip((5,-7,3),(2,3,4))))
assert curv==4*b-2*f-2*p-eta
print("Geometric separated diagnostic = 4b−2f−2p−eta, not a physical coefficient by itself")
print("all D402 transport checks passed")
