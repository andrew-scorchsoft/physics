"""Independent D361 modular pole-model audit; mathematical tests only."""
import mpmath as mp
import sympy as sp
from fractions import Fraction as Q
mp.mp.dps=60

a=mp.sqrt(3)/2
t=mp.exp(-2*mp.pi*a)
B=4*t/(1-t)**2
zeta3_hi=mp.mpf('1.203')
C=2*a**(-mp.mpf('.5'))*t*mp.exp(24*t/(1-t))*(1+240*zeta3_hi*t*(1+4*t+t*t)/(1-t)**4)**3
lo=mp.pi/4*(mp.pi/3-1/mp.e-(B+mp.mpf('.1')*C)/a)
hi=mp.pi/4*(mp.pi/3-mp.log(a)/a+(B+mp.mpf('.1')*C)/a)
L2=mp.zeta(4)*(1+2/a**4)+mp.pi/2*zeta3_hi/a**3
Xlo=8**(-mp.mpf(1)/510)
w0=8/mp.pi**2
b=(mp.pi**2/12-w0)/(1-w0)
Wlo=(lo-b)/(1-b)
Whi=(hi/Xlo-b)/(1-b)
assert C<mp.mpf('.126') and lo>mp.mpf('.50') and hi<mp.mpf('.981')
assert L2<8 and Xlo>mp.mpf('.9959') and 0<Wlo<Whi<1
print("global margins", *[mp.nstr(x,12) for x in (C,lo,hi,L2,Xlo,Wlo,Whi)])

# Exact gamma recurrence factors, with b generic rather than forward.
b_sym=sp.Symbol('b')
for k in range(1,13):
    # Γ(z+k−1)/Γ(z) is the rising factorial, including the empty product.
    ratio1=sp.rf(1-k-b_sym,k-1)
    ratio2=sp.rf(1+b_sym,k-1)
    r=sp.expand((-1)**(k+1)*(ratio1+ratio2)/sp.factorial(k))
    wanted=sp.expand((1+(-1)**(k-1))*sp.prod(b_sym+j for j in range(1,k))/sp.factorial(k))
    assert sp.simplify(r-wanted)==0
    if k%2==0: assert r==0
    if k==1: assert r==2
print("symbolic integer-pole recurrence and odd/even cancellation: PASS")

def T(a,b):
    c=-a-b
    return -2/mp.pi**2*sum(mp.gamma(-x)*mp.gamma(-y)/mp.gamma(1-x-y) for x,y in ((a,b),(a,c),(b,c)))
def P1(a,b):
    c=-a-b
    return (1/(1-a)+1/(1-b)+1/(1-c)-1)/2
h=mp.mpf('1e-22')
for aa in [mp.mpf('.17'),mp.mpf('.43'),mp.mpf('1.43')]:
    tf=T(aa,h)
    target=mp.tan(mp.pi*aa/2)/(mp.pi*aa/2)
    assert abs(tf-target)<mp.mpf('1e-19')
for k in range(1,8):
    for bb in [mp.mpf('-.31'),mp.mpf('-.74'),mp.mpf('.17')]:
        val=h*T(k+h,bb)
        actual=-2/mp.pi**2*(1+(-1)**(k-1))*mp.fprod(bb+j for j in range(1,k))/mp.factorial(k)
        assert abs(val-actual)<mp.mpf('1e-18')
        if k==1: assert abs(h*(T(k+h,bb)-w0*P1(k+h,bb)))<mp.mpf('1e-18')
print("independent numerical gamma poles and forward kernel: PASS")

# Rational complex arithmetic: transform τ and charge lattice exactly.
def mul(z,w):
    return z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0]
def div(z,w):
    z=mul(z,(w[0],-w[1])); d=w[0]**2+w[1]**2
    return z[0]/d,z[1]/d
def xs(t,m,n):
    u,y=t
    return y/((m+n*u)**2+(n*y)**2)
for tau in [(Q(7,13),Q(18,11)),(Q(-1,2),Q(6,7))]:
    u,y=tau
    for A,Bm,Cm,D in [(0,-1,1,0),(1,1,0,1),(2,1,1,1),(-1,2,1,-3)]:
        assert A*D-Bm*Cm==1
        tp=div((A*u+Bm,A*y),(Cm*u+D,Cm*y))
        for m,n in [(1,0),(0,1),(1,2),(-3,4),(7,-5)]:
            assert xs(tp,m,n)==xs(tau,D*m+Bm*n,Cm*m+A*n)
print("exact rational primitive lattice reindexing: PASS")
