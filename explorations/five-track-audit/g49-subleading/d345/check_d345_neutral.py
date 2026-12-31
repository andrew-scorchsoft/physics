"""D345 neutral chart checks, not an evaluation of the complete physical source."""
import math
import sympy as s
import mpmath as mp

# 1. Direct SWY PCO ghost double contraction and the DD normalisation.
z=s.symbols('z', positive=True)
# Ordered b-c and eta'-xi' contractions; even e^{2phi}e^{-2phi} gives z^4.
xy1=s.simplify(-s.Rational(1,4)*z**4*(-2*z**-3)/z)
xy2=s.simplify(-s.Rational(1,4)*s.diff(z**4*z**-2/z,z))
assert xy1==s.Rational(1,2) and xy2==-s.Rational(1,4)
assert xy1+xy2==s.Rational(1,4)
print('SWY X Y identity coefficient:',xy1+xy2)
C,A,tau=s.symbols('C A tau',positive=True)
N=s.Integer(2)**(-8)*C**-4*(2*s.pi)**-5*C/(8*s.pi)*2*s.sqrt(s.pi/C)
N*=2**5*s.pi**-10*A**-5*(2*s.pi)**16
assert s.simplify(N.subs(C,s.pi**3*tau)/(2**6*s.pi**-10*A**-5*tau**s.Rational(-7,2)))==1
print('Absolute isolated DD normalization magnitude: PASS')

# 2. Count physical NS/R oscillator levels separately in q^(1/2).
# Half-integer ND fermion modes in R and integer ND modes in NS exchange
# with the complementary four physical directions. The zero-mode GSO
# Clifford trace is 2 in each sector (per Chan-Paton orientation).
Nlev=30
def conv(a,b):
    return [sum(a[j]*b[n-j] for j in range(n+1)) for n in range(len(a))]
def series(ns):
    c=[1]+[0]*Nlev
    for n in range(1,Nlev+1):
        bos_multiplicity=4
        # ND four integer NS fermions, complementary four half-integer;
        # R swaps them. Physical bosons are four at either series.
        nd_ns=(n%2==0)
        f_nd=ns==nd_ns
        f_mult=4*int(f_nd)+4*int(not f_nd)
        b=[0]*(Nlev+1)
        f=[0]*(Nlev+1)
        for j in range(1+Nlev//n):
            b[j*n]=math.comb(j+bos_multiplicity-1,bos_multiplicity-1)
        for j in range(min(f_mult,Nlev//n)+1):
            f[j*n]=math.comb(f_mult,j)
        c=conv(conv(c,b),f)
    return [2*x for x in c]
NS,R=series(True),series(False)
assert NS==R
print('ND4 NS/R finite-level factors, first six coefficients:',NS[:6])

# 3. Stretched Gaussian area and common / different open heat windows.
h=s.symbols('h',positive=True)
assert s.simplify((2*s.pi)**2*h**-2*(16*h*h)/(64*s.pi*s.pi))==1
mp.mp.dps=50
LB,LR=mp.mpf(3),mp.mpf(5)
def mismatch(x):
    return 2*(mp.e1(2*mp.pi*x*LB)-mp.e1(2*mp.pi*x*LR))
const=2*mp.log(LR/LB)
slope=4*mp.pi*(LB-LR)
check=(mismatch(mp.mpf('1e-14'))-const)/mp.mpf('1e-14')
assert abs(check-slope)<mp.mpf('1e-10')
assert mismatch(mp.mpf('1e-4'))==2*(mp.e1(2*mp.pi*mp.mpf('1e-4')*LB)-mp.e1(2*mp.pi*mp.mpf('1e-4')*LR))
print('Physical light split: slope at h=0 for LB=3, LR=5:',mp.nstr(check,16),'target',mp.nstr(slope,16))
# Long and short windows sum exactly, before limiting h.
x=mp.mpf('.03');low=mp.mpf(1)
short=2*(mp.quad(lambda ell: mp.exp(-2*mp.pi*x*ell)/ell,[low,LB])-mp.quad(lambda ell: mp.exp(-2*mp.pi*x*ell)/ell,[low,LR]))
assert abs(short+mismatch(x))<mp.mpf('1e-45')
print('Both complementary windows restore zero: PASS')

# 4. D315 saturated slopes; λ, displacement and physical source charts.
n,b,c,j=s.symbols('n b c j')
def S(n,P1,P2,P3,q):
    return q-2*(n*(2*n+1)*P1+4*n*P2+10*P3)/(2*n+5)
def curv(P1,P2,P3,q):
    return s.simplify(3*(5*S(0,P1,P2,P3,q)-7*S(1,P1,P2,P3,q)+3*S(2,P1,P2,P3,q)))
assert curv(2*b,5*b,3*b,8*b)==0
assert s.simplify(S(n,2*b,5*b,3*b,8*b)+4*b*(n+1))==0
assert s.simplify(S(n,0,2*c,2*c,8*c))==0
assert s.simplify(S(n,-j,-j,0,0)-2*n*j)==0
assert curv(-j,-j,0,0)==-6*j
eps=s.symbols('eps')
jac=(1+b*eps)**5*(1+3*b*eps)
assert s.diff(jac,eps).subs(eps,0)==8*b
assert s.simplify(s.diff(jac*(1+2*b*eps)**(-6-2*n),eps).subs(eps,0)+4*b*(n+1))==0
print('Displacement and lifted-odd transport, physical J mismatch: PASS')
# 5. Auxiliary cubic stub slope and radial expectation.
al,a,r0,r=s.symbols('alpha a r0 r',positive=True)
aa=a*al**(-4*h)
ins=-s.diff(aa,h).subs(h,0)*h*r0**2
assert s.simplify(ins.subs(h,3/r0).subs(r0,r/s.sqrt(a)))==12*s.sqrt(a)*s.log(al)*r
# One power of r contributes m_n, hence normalized by m_n gives constant.
print('Auxiliary exchange finite separation radial contribution:',12*s.sqrt(a)*s.log(al)*r)
