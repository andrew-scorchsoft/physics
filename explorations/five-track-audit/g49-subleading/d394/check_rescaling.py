"""Exact SWY reduced marked-density and common-superfield-rescaling checks.
No string-vertex computation or physical extension assumed.
"""
from sympy import Matrix, Rational as Q, symbols, simplify, gamma, diag, I, sqrt, pi, exp, diff, zeros

n = symbols('n', nonnegative=True, integer=True)
# rows m (log measure), q (quartic), h (chi² R), y_+, y_- (Yukawas),
# d (chi mu-bar mu), p (one W² source), cols w,chi,mu+,mu-,lambda.
G0 = Matrix([[4,6,-4,-4,-8],
             [4,0,0,0,0],
             [2,2,0,0,0],
             [1,0,1,0,1],
             [1,0,0,1,1],
             [0,1,1,1,0],
             [2,0,0,0,0]])
GR = G0.copy()
GR[0,0] += 2
GH = G0.copy()
GH[0,1] += 2
U = Matrix([[0,1,0,0,0,0,-2]])
V0 = Matrix([[1,0,-3,4,4,0,-3]])
VR = Matrix([[1,0,-3,4,4,0,-4]])
VH = Matrix([[1,0,-4,4,4,0,-2]])
for G,V in [(G0,V0),(GR,VR),(GH,VH)]:
    L = U.col_join(V)
    assert G.rank()==5 and L.rank()==2 and L*G==zeros(2,5)
    # Exact completeness: reconstructed scaling for arbitrary coupling logs.
    coeff=Matrix(symbols('m q h yp ym d p'))
    m,q,h,yp,ym,d,p=coeff
    w=p/2
    chi=h/2-w
    lam=(yp+ym-2*w-d+chi)/2
    rp=yp-w-lam
    rm=ym-w-lam
    res=simplify(coeff-G*Matrix([w,chi,rp,rm,lam]))
    assert all(simplify(res[j])==0 for j in [2,3,4,5,6])
    assert simplify(res[1]-(U*coeff)[0])==0
    assert simplify(res[0]-(V*coeff)[0])==0
# Linear constant marks: explicit saturated response.
m,q,h,yp,ym,d,p=symbols('m q h yp ym d p')
v0=Matrix([m,q,h,yp,ym,d,p])
A0=Matrix([[1,-(n+3)/2,-3,4,4,0,n]])
assert A0*G0==zeros(1,5)
assert simplify((A0*v0)[0]-((V0*v0)[0]-(n+3)*(U*v0)[0]/2))==0

# Nonlinear residual coefficients linear in R or H.
xr=Matrix(symbols('mr qr hr ypr ymr dr pr'))
xh=Matrix(symbols('mh qh hh yph ymh dh ph'))
mR,qR,hR,ypR,ymR,dR,pR=xr
mH,qH,hH,ypH,ymH,dH,pH=xh
UR=(U*xr)[0]; UH=(U*xh)[0]; vR=(VR*xr)[0]; vH=(VH*xh)[0]
F=lambda N: vR-3*UH-(N+4)*UR/2+6*vH/(N+2)
# Compute by independent moment formula, not by projection: radial R^N+2 e^-R^2,
# conditional H=chi^2 density Gamma(3, rate R).
def moment(N,a,b):
    return gamma(3+b)/gamma(3)*gamma(Q(N+3+a-b,2))/gamma(Q(N+3,2))
for N in range(0,11):
    termsR=[(mR+4*(ypR+ymR)+N*pR,1,0),
            (-qR,3,0),(-hR,2,1)]
    termsH=[(mH+4*(ypH+ymH)+N*pH,0,1),
            (-qH,2,1),(-hH,1,2)]
    exact=sum(coef*moment(N,a,b) for coef,a,b in termsR+termsH)
    assert simplify(exact/moment(N,1,0)-F(N))==0, N
    row=Matrix([[F(N).diff(x) for x in list(xr)+list(xh)]])
    assert row*diag(GR,GH)==zeros(1,10)
# Prove the common raw orbit has codimension four but its projected rows have rank three.
Lraw=diag(U.col_join(VR),U.col_join(VH))
combined=diag(GR,GH)
assert combined.rank()==10 and Lraw.rank()==4 and Lraw*combined==zeros(4,10)
proj=Matrix([[F(N).diff(x) for x in list(xr)+list(xh)] for N in [0,2,4]])
assert proj.rank()==3
for N in range(0,12):
    assert proj.col_join(Matrix([[F(N).diff(x) for x in list(xr)+list(xh)]])).rank()==3
assert simplify(F(4)-Q(4,3)*F(2)+Q(1,3)*F(0)+Q(2,3)*UR)==0
# Counterexample: exact lower two projected zeros with nonzero 4-source mark.
sub={x:0 for x in list(xr)+list(xh)}
sub.update({qR:-Q(3,2),mR:-6,mH:1})
assert [F(N).subs(sub) for N in (0,2,4)]==[0,0,1]
# Verify by direct Gaussian-Gamma quadrature separately in actual w/chi radial variables.
import scipy.integrate as si
from math import exp as rexp
for N,answer in [(0,0.0),(2,0.0),(4,float(moment(4,1,0)))]:
    den=si.quad(lambda r:r**(N+2)*rexp(-r*r),0,20,epsabs=1e-10)[0]
    num=si.quad(lambda r:r**(N+2)*rexp(-r*r)*(-6*r+1.5*r**3+3/r),
                0,20,epsabs=1e-10)[0]
    assert abs(num/den-answer)<1e-10, (N,num/den,answer)
# An independent row inequivalence invisible after the particular saturated integration.
# U_H=1,V_R=3, U_R=V_H=0 gives F identically 0, but not a common multiplicative rescaling.
sub2={x:0 for x in list(xr)+list(xh)}
sub2.update({qH:1,mR:3})
assert simplify(F(n).subs(sub2))==0
assert (UH.subs(sub2),vR.subs(sub2))==(1,3)
# Auxiliary xi physical sign via a convergent analytically continued contour:
# integral exp(-K xi²/2 + i L xi R), K>0.
K,L,R,xi=symbols('K L R xi', positive=True)
dk,dl,mm=symbols('dk dl mm')
qeff=L**2/(2*K)
from sympy import log
Z=sqrt(2*pi/K)*exp(-qeff*R**2)
lhs=simplify((dk*K*diff(Z,K)+dl*L*diff(Z,L)+mm*Z)/Z)
rhs=mm-dk/2-qeff*(2*dl-dk)*R**2
assert simplify(lhs-rhs)==0
sx=symbols('sx')
assert simplify(rhs.subs({dk:2*sx,dl:sx,mm:sx}))==0
print('Exact rank, reconstruction, radial moment, counterexample, independent quadrature, and auxiliary Gaussian checks passed.')
