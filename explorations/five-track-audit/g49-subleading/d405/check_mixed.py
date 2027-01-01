"""D405: exact mixed-trace absolute calibration and ordered-collar level tests.

Uses independent theta sums in q=e^{-X/2}, half-period identities,
actual symmetric strip collar at leading plumbing geometry, and a separate
quadrature of the horizontal first-massive companion. No D390 or D404
code imported. The regulator-path numbers are oscillator-only differences
in one specified collar, not full physical amplitudes.
"""
import mpmath as m
m.mp.dps=45
pi=m.pi

# SWY kinetic determinant (2.16-18). Separate orientation pair,
# two complex NS fields and four complex Ramond Grassmann fields.
def z_ns(h): return (2*pi)**2/h**2
def z_r(h): return 16*h*h
N=1/(64*pi*pi)
# Each separate physical log determinant derivative, including both
# orientations, is +2/h in R and -2/h in NS.
for h in [m.mpf('.013'),m.mpf('.21'),m.mpf('2.7')]:
    assert abs(N*z_ns(h)*z_r(h)-1)<m.mpf('1e-40')
    gc=m.mpf('.027')
    dh=4*pi*gc*h
    r=m.diff(lambda b:m.log(z_r(b)),h)*dh
    ns=m.diff(lambda b:m.log(z_ns(b)),h)*dh
    # D404 graded normalization γη=-ig_c, B_t B_u bc trace -4πi,
    # mixed ground spin weight 4, reflection/GSO/CP factor 1/2.
    for X in [m.mpf('.7'),m.mpf(6),m.mpf(22)]:
        raw_per_dtdu=(m.mpf(4)/2)*(-4*pi*1j)*(-2*h)*m.exp(-h*X)
        phys_per_dX=(-1j*gc)*raw_per_dtdu*pi/(2*pi)
        assert abs(phys_per_dX-2*dh*m.exp(-h*X))<m.mpf('1e-40')
    assert abs(r+ns)<m.mpf('1e-40')
print('Mixed metric calibration: graded R equals +2 δh exp(-hX) per dX; opposite NS. Gaussian normalisation exactly one.')

# Long mixed spin trace, equal to 4 theta3^2 / theta4^2 times
# eta-vs-theta2 product. θ arguments here are in half-angle convention.
def th3(z,q): return 1+2*sum(q**(n*n)*m.cos(2*n*z) for n in range(1,9))
def th4(z,q): return 1+2*sum((-1)**n*q**(n*n)*m.cos(2*n*z) for n in range(1,9))
def t2scaled(z,q): return sum(q**(n*(n+1))*m.cos((2*n+1)*z) for n in range(9))
def t1scaled(z,q): return sum((-1)**n*q**(n*(n+1))*m.sin((2*n+1)*z) for n in range(9))
def eprime(q): return sum((-1)**n*q**(n*(n+1))*(2*n+1) for n in range(9))
def E(w,q): return 2*t1scaled(w/2,q)/eprime(q)
def Z_R(q):
    prod=m.fprod(1-q**(2*n) for n in range(1,35))
    return 4*t2scaled(0,q)**2*th3(0,q)**2/(prod**6*th4(0,q)**2)
for q in [m.mpf('.0001'),m.mpf('.01'),m.mpf('.12')]:
    z2=Z_R(q)
    # independent NS theta-exchange equality before ghost normalization.
    z3=m.jtheta(3,0,q)**2*m.jtheta(2,0,q)**2/(q**m.mpf('.5')*m.fprod(1-q**(2*n) for n in range(1,50))**6*m.jtheta(4,0,q)**2)
    assert abs(z2-z3)<m.mpf('1e-40')
ratio=m.taylor(lambda q: Z_R(q)/4,0,2)
assert m.almosteq(ratio[1],8) and m.almosteq(ratio[2],40)
print('R spin trace Z_R/4 = 1+8q+40q²+O(q³); NS trace identical.')

# Actual R primitive in mixed DD directions on a central half-period strip
# PCO, averaged over the two angular positions related by +pi. Derivation
# uses theta2(z+iX/4)/theta1(...) -> theta3(z)/theta4(z).
def ratio_pc(u,q,p):
    a=(p-u)/2; b=(p+u)/2
    R=th3(a,q)*th4(b,q)/(th3(b,q)*th4(a,q))
    return (R+1/R)/2

def ratio_D(u,q,p):
    # normalized primitive W(q)/W(0); ratio regular at u=pi/2 by limit.
    return (Z_R(q)/4)*(t2scaled(u,q)/t2scaled(0,q)/m.cos(u))*(2*m.sin(u)/E(2*u,q))*ratio_pc(u,q,p)

p=m.mpf('.74')
for u in [m.mpf('.27'),m.mpf('.91'),m.mpf('1.32')]:
    cs=m.taylor(lambda q: ratio_D(u,q,p),0,2)
    want=40+(32*m.sin(p)**2-8)*m.sin(u)**2
    assert m.almosteq(cs[0],1) and m.almosteq(cs[1],8) and m.almosteq(cs[2],want)
print('Central PCO DD ratio Taylor agrees with 8 and 40+(32 sin²p−8)sin²u.')

# One orientation’s weighted real-ledger primitive is 4π t_D cotu for
# total mixed pair after projection. On u∈[u0,π−u0] use symmetry,
# and log-variable s=log[tan(u/2)/tan(u0/2)] for stable quadrature.
def wall_vals(A,L,h=m.mpf(0)):
    u0=2*m.atan(1/(2*L)); Smax=m.log(2*L)
    def V(s,kind):
        u=2*m.atan(m.exp(s)/(2*L))
        X=2*m.log(A*L*m.sin(u)); q=m.exp(-X/2)
        cr=ratio_D(u,q,p)
        b=4*m.cot(u)**2*m.exp(-h*X)*m.sin(u)
        if kind==1:return b*8*q
        if kind==2:return b*q*q*(40+(32*m.sin(p)**2-8)*m.sin(u)**2)
        if kind==3:return b*(cr-1-8*q)
        return b*(cr-1)
    tab=[2*m.quad(lambda s:V(s,j),[0,Smax/4,Smax/2,3*Smax/4,Smax]) for j in [0,1,2,3]]
    return tab
def exact_first(A,L):
    return 32/(A*L)*(L**2-1/(16*L**2)-m.log(2*L))
def exact_second(A,L):
    u0=2*m.atan(1/(2*L)); C=m.cot(u0)
    # ∫ cot² csc² from u0 to π-u0 = (2/3)cot³ u0
    # ∫ cot² = 2cot u0−π+2u0; coefficient of sin²u in expansion.
    return 4/(A*L)**2*(40*(2*m.mpf(1)/3*C**3)+(32*m.sin(p)**2-8)*(2*C-pi+2*u0))
for A in map(m.mpf,[20,60,180]):
    L=A*A
    exact,first,second,after1=wall_vals(A,L)
    assert abs(first-exact_first(A,L))<m.mpf('1e-33')
    assert abs(second-exact_second(A,L))<m.mpf('1e-33')
    # isolate second oscillator: limit 320/3; next level O(1/A)
    assert abs(after1-second)<1000/A
    print('L=A² A=',int(A),'first/A=',m.nstr(first/A,10),'second=',m.nstr(second,10),
          'exact−first=',m.nstr(after1,10),'ordered-limit loss=',m.nstr(exact,12))
# Uniform finite h test, h=.15: first level predicted 32 L/A A^(-2h)/(1+h).
for A in map(m.mpf,[30,120]):
    h=m.mpf('.15'); L=A*A
    _,first,_,_=wall_vals(A,L,h)
    estimate=32*L/A*A**(-2*h)/(1+h)
    assert abs(first/estimate-1)<m.mpf('.0001')
    print('finite h=.15 first/endpoint-asymptotic:',m.nstr(first/estimate,12))

# Explicit adjoining strip compensation for first excited DD level, in
# a curved shared collar. Integrands derived independently:
# G_1=32π cotu exp[-(h+1/2)X]; horizontal Fdiff=−32π csc²u exp[-(h+1/2)X].
# Positive orientation: wall + horizontal correction integral, where
# horizontal X region W_base..W(u). X_base agrees at both endpoints.
# Units include 1/2π in X coordinate. Arbitrary tD multiplicative.
def companions(A,L,h,nd=False,asymmetric=False):
    u0=2*m.atan(1/(2*L)); u2=pi-u0; z=h+m.mpf('.5')
    B=2*m.log(A*L*m.sin(u0)); d=m.mpf('.7') if asymmetric else m.mpf('0')
    # add endpoint deformation d at upper end; deliberately not in matched collar.
    def W(u):return 2*m.log(A*L*m.sin(u))+d*(u-u0)/(u2-u0)
    def Wp(u):return 2*m.cot(u)+d/(u2-u0)
    if nd:
        # first mixed ND primitive 4π cscu*(6+2cos2u) e^-zX
        G=lambda u: 2*m.csc(u)*(6+2*m.cos(2*u))
        Gp=lambda u: -2*m.csc(u)*(m.cot(u)*(6+2*m.cos(2*u))+4*m.sin(2*u))
    else:
        G=lambda u:16*m.cot(u)
        Gp=lambda u:-16*m.csc(u)**2
    splits=[u0,2*u0,m.mpf('.15'),pi/2,pi-m.mpf('.15'),pi-2*u0,u2]
    seam=m.quad(lambda u:G(u)*m.exp(-z*W(u))*Wp(u),splits)
    horiz=m.quad(lambda u:Gp(u)*(m.exp(-z*B)-m.exp(-z*W(u)))/z,splits)
    edge=G(u2)*(m.exp(-z*B)-m.exp(-z*W(u2)))/z
    assert abs(seam+horiz-edge)<m.mpf('1e-37')
    # removing boundary mismatch is necessary if endpoint itself moved.
    return seam,horiz,edge
for A,L,h in [(20,400,m.mpf(0)),(40,1600,m.mpf('.15'))]:
    for nd in [False,True]:
        a,b,c=companions(A,L,h,nd=nd)
        print('matched',('ND' if nd else 'DD'),A,h,'wall=',m.nstr(a,9),'horizontal=',m.nstr(b,9))
        if not nd:assert abs(a)>1 and abs(a+b)<m.mpf('1e-37')
        a,b,c=companions(A,L,h,nd=nd,asymmetric=True)
        assert abs(c)>m.mpf('.01')
        print('asymmetric endpoint diagnostic residual=',m.nstr(c,12))
print('All mixed absolute-normalisation and oscillator-collar tests passed.')
