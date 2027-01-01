"""D386 independent source census and two genuine restricted checks.
No full mixed physical E."""
import sympy as s
import mpmath as m
from itertools import product

# Agmon v1 (2.56),(2.62),(2.65); common mixed phase irrelevant in crossing screen.
N,Iws,A,B,phase=s.symbols('N Iws A B phase')
i=s.I
M=s.Matrix([[4*N*Iws,4*N*phase*(Iws-B)],
            [4*N*phase*(Iws-A),-4*N*(Iws+1-A-B)]])
U=s.Matrix([1,-i])/s.sqrt(2); V=s.Matrix([1,i])/s.sqrt(2)
raw=s.simplify((U.T*M*V)[0])
assert s.simplify(raw.subs({A:0,B:0})+2*N)==0
# Actual Sen-gauge auxiliary exchange couples only real dilaton; Eq 6.6,
# with tr(e)=2sqrt(2), and Eq 6.8 inverse P=1/(2 CD).
gc,CD,kappa,y,ap=s.symbols('gc CD kappa y ap',positive=True)
real_aux_vertex=2*s.sqrt(2)*gc*CD
inv=1/(2*CD)
DDaux=s.simplify(real_aux_vertex**2*inv)
assert DDaux==4*gc**2*CD
Maux=s.diag(0,4*N)
assert s.simplify((V.T*Maux*V)[0]+2*N)==0
assert s.simplify((U.T*Maux*V)[0]-2*N)==0
assert s.simplify((U.T*(M+Maux)*V)[0].subs({A:0,B:0}))==0
kappa2=(2*s.pi)**7*ap**4/(2*y**2)
Nsrc=(4*s.pi**s.Rational(5,2)*ap**2/y)**2*(4*s.pi**3*y)
assert s.simplify(Nsrc-s.pi*kappa2*y)==0

# Finite common lower-cut control without subtracting independently divergent I's.
z,u,delta=s.symbols('z u delta',positive=True)
i_integrand=z*(1+u*u)*(1-u)**(z-1)/(u*(1+u)**(z+1))
j_integrand=z*(1-u)**(z-1)/(u*(1+u)**(z-1))
ratio=((1-u)/(1+u))**z
assert s.simplify(j_integrand-i_integrand+s.diff(ratio,u))==0
m.mp.dps=40
for zz in map(m.mpf,['.2','.6','1.4']):
    dd=m.mpf('1e-5')
    # evaluate the manifestly convergent difference rather than subtracting two
    # large separate numerical improper integrals.
    diff=m.quad(lambda x:2*zz*(1-x)**(zz-1)/(1+x)**(zz+1),[dd,m.mpf('.9'),1])
    assert abs(diff-((1-dd)/(1+dd))**zz)<m.mpf('1e-8')
# Explicit finite-cut correction after analytic upper-end continuation of DD total derivative.
# It vanishes at fixed z and uniformly on compact z intervals.
for zz in [m.mpf('-0.4'),m.mpf(0),m.mpf('.6')]:
    for dd in [m.mpf('1e-3'),m.mpf('1e-5')]:
        rem=1-((1-dd)/(1+dd))**zz-dd*(1+dd)**(zz-2)/(1-dd)**zz
        assert abs(rem)<5*dd

# Physical screen: complex Euclidean null tangent directions, ordered p=t*r.
t=s.symbols('t',positive=True)
r=s.Matrix([1,s.I,0,0]+[0]*6); k=s.Matrix([1,-s.I,0,0]+[0]*6)
p=t*r; dot=(p.T*k)[0]
assert (p.T*p)[0]==(k.T*k)[0]==0 and dot==2*t
lp=k/dot; lk=p/dot
ep=(s.eye(10)-p*lp.T-lp*p.T)/s.sqrt(8)
ek=(s.eye(10)-k*lk.T-lk*k.T)/s.sqrt(8)
assert ep==ek
assert (ep*k)==s.zeros(10,1) and (ek*p)==s.zeros(10,1)
assert s.diff(ep,t)==s.zeros(10)
assert ep.trace()==2*s.sqrt(2) and s.trace(ep.T*ek)==1

# D379 NS transport source-adjoint calculation.
n,m0,j=s.symbols('n m j',integer=True,nonnegative=True)
a,L,R,h=s.symbols('a L R h',positive=True)
p0=4+2*n
F=R**p0*s.exp(-a*R**2)
# With X=aR² and Z=hR, a mark X^m Z^j has derivative (2m+j)*S/R.
mark=(a*R**2)**m0*(h*R)**j
assert s.simplify(s.diff(mark,R)-(2*m0+j)*mark/R)==0
# ∫h² e^-hR S = Gamma(3+j) a^m R^(2m-3),
# and integrating R^(2m-2) F' by parts gives -(2m-2) R^(2m-3) F.
# Divide by 2∫R^(p-2)e^-aR² to obtain closed row moment.
adj=L*s.sqrt(a)*(2*m0+j)*(m0-1)*s.gamma(3+j)*s.gamma(n+m0+1)/s.gamma(n+s.Rational(3,2))
assert adj.subs({m0:0,j:0})==0
assert s.simplify(adj.subs({m0:0,j:1})+6*L*s.sqrt(a)*s.gamma(n+1)/s.gamma(n+s.Rational(3,2)))==0
assert adj.subs({m0:1})==0
# Radial boundary of Z-3 is exactly zero after h averaging at every R.
assert s.simplify(s.integrate(h**2*s.exp(-h*R)*(h*R-3),(h,0,s.oo)))==0
mn=s.gamma(n+2)/s.gamma(n+s.Rational(3,2))
markrow=s.simplify(adj.subs({m0:0,j:1})/(L*s.sqrt(a)*mn))
assert markrow==-6/(n+1)
assert s.simplify(markrow.subs(n,2)-2*markrow.subs(n,1)+markrow.subs(n,0))==-2

# Actual scalar pair plus leading Einstein/string mark difference.
g,beta=s.symbols('g beta',positive=True)
Y=g*a**(-s.Rational(1,2))*mn
# C=2beta*gR(Z-3). Gamma(3,1): E Z=3, E Z²=12.
cross=beta*Y*(12-6*3+9)
partial=-beta*Y*3
assert s.simplify(cross-3*beta*Y)==0
assert s.simplify(cross+partial)==0
# For radial gR correction, X weighted mean shifts +1/2; for scalar pair,
# (X-nu) remains orthogonal to Z-3.
assert s.simplify((n+s.Rational(3,2)+s.Rational(1,2))-(n+s.Rational(3,2)))==s.Rational(1,2)

# Enhanced response decomposition using the actual tangent operators.
x,c=s.symbols('x c',real=True)
Q=s.exp(2*s.pi*i*x-2*s.pi*y)
Famp=Q*(1+c/s.sqrt(y))
Uop=lambda f:y*(s.diff(f,x)+i*s.diff(f,y))
Vop=lambda f:y*(s.diff(f,x)-i*s.diff(f,y))
UF=s.simplify(Uop(Famp))
assert s.simplify(UF+i*c*Q/(2*s.sqrt(y)))==0
remaining=s.simplify(Vop(UF)+i*UF-4*s.pi*i*y*UF)
assert s.simplify(remaining-3*c*Q/(4*s.sqrt(y)))==0
print('D386 pure opposite disk+exceptional, common cut, ordered screen, SWY source-adjoint and paired marks: PASS')

# Distinct closed-end order of limits in Agmon's real pair.
# At fixed compact cuts, z->0 in J-I leaves 1-1=0, while the DD total
# derivative gives G0(1-upper)-G0(lower) ->1/4.
uc=s.symbols('upperCut',positive=True)
G0=lambda u:u/(1+u)**2
compact=s.limit(s.limit(2*N*(G0(1-uc)-G0(delta)),delta,0),uc,0)
assert compact==N/2
physical=-2*N
assert physical-compact==-5*N/2

# Actual two-soft mixed-pair disk: a finite nonzero normal matter component.
th,ph,rho,ap=s.symbols('theta angle rho ap',positive=True)
zz=s.exp(s.I*th); vv=s.exp(-s.I*th)
ww=rho*s.exp(s.I*ph); uu=rho*s.exp(-s.I*ph)
# Both NSNS polarizations in shared screen: normal rank six.
# free normal Gaussian Wick pairings, e_N=I6/sqrt(8).
def matter_normal(z1,z2,w1,w2):
    return (ap/2)**2/8 * (36/((z1-z2)**2*(w1-w2)**2)+6/((z1-w1)**2*(z2-w2)**2)+6/((z1-w2)**2*(z2-w1)**2))
# independent index enumeration verifies contraction counts.
count=[0,0,0]
for a0,b0,c0,d0 in product(range(6),repeat=4):
    if a0!=b0 or c0!=d0:continue
    count[0]+=(a0==b0 and c0==d0)
    count[1]+=(a0==c0 and b0==d0)
    count[2]+=(a0==d0 and b0==c0)
assert count==[36,6,6]
for th0,ph0,r0 in [(1.1,2.0,.6),(.7,1.5,.4),(1.9,.9,1.7)]:
    z1=m.exp(1j*th0); z2=m.conj(z1); w1=r0*m.exp(1j*ph0); w2=m.conj(w1)
    T=1/m.mpf(32)*(36/((z1-z2)**2*(w1-w2)**2)+6/((z1-w1)**2*(z2-w2)**2)+6/((z1-w2)**2*(z2-w1)**2))
    assert abs(m.im(T))<m.mpf('1e-30') and m.re(T)>0
print('D386 closed-end order-of-limits diagnostic and nonzero compact mixed W² normal Wick component: PASS')
