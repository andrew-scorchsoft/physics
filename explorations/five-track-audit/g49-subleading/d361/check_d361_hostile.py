#!/usr/bin/env python3
"""Check the nonforward tree-level counterfamily; not D3 physical matching."""
import sympy as sp
import mpmath as mp
from itertools import permutations
x,z=sp.symbols('x z', real=True)
# Exact Abelian pole residue with positive (n-x)^-1 convention.
for n in range(1,26):
    R=sp.Poly(2*sp.prod(z+r for r in range(1,n))/sp.factorial(n),z)
    if n%2==0:
        assert (-1)**(n-1)+1 == 0
        continue
    R=sp.expand(R.as_expr().subs(z,-sp.Rational(n,2)*(1-x)))
    assert R.subs(x,-x)==R
    # Extract all Legendre coefficients by triangular highest monomial reduction.
    lhs=sp.Poly(R,x); vals={}
    for l in range(n-1,-1,-1):
        P=sp.Poly(sp.legendre(l,x),x)
        c=lhs.nth(l)/P.nth(l)
        assert c>=0,(n,l,c)
        vals[l]=c
        lhs=lhs-c*P
    assert lhs.is_zero
    assert all(vals[l]==0 for l in range(1,n,2))
    if n in [1,3,5,25]: print(f'pole {n}: all {len(vals)} Legendre coefficients nonnegative')
# Exact forward moment sum; a is an arbitrary positive scale.
a,s=sp.symbols('a s', positive=True)
Gf=sp.pi*sp.tan(sp.pi*a*s/2)/(a*s)
coeffs=sp.series(Gf,s,0,8).removeO().expand()
for h in range(4):
    expected=4*(1-sp.Rational(1,2)**(2*h+2))*sp.zeta(2*h+2)*a**(2*h)
    assert sp.simplify(coeffs.coeff(s,2*h)-expected)==0
assert coeffs.coeff(s,0)==sp.pi**2/2
assert coeffs.coeff(s,2)==sp.pi**4*a*a/24
print('forward moments h=0..3 agree exactly; D4 coefficient pi^4 a^2/48')
# Algebraic Fourier asymptotic: j=q^-1(1+744q+196884q^2+...). Use q and qbar independent.
q,qb,e=sp.symbols('q qb e')
j=(1+744*e*q+196884*e**2*q*q)/(e*q)
jb=j.subs(q,qb)
J=(j+jb)/(1+j*jb)
Jseries=sp.series(J,e,0,3).removeO().expand()
assert Jseries.coeff(e)==q+qb
assert Jseries.coeff(e,2)==-744*(q*q+qb*qb)
# SWY normalisation: 32 pi K Mpl^-4, stripped g0=pi²/2; D4 tree = (2/3)pi^5 y.
C=32*sp.pi*sp.pi**4/48
assert sp.simplify(C*6/sp.pi-4*sp.pi**4)==0
print('SWY (3.16) normalization exact, modular half deformation first term q+qbar')
# Numerical modular readback using eta product and Eisenstein E4 with convergent q expansions.
mp.mp.dps=65
pi=mp.pi

def eta4abs(tau):
    Q=mp.exp(2j*pi*tau)
    prod=mp.mpf(1)
    for n in range(1,80): prod*=abs(1-Q**n)**4
    return mp.exp(-pi*tau.imag/3)*prod

def jinv(tau):
    Q=mp.exp(2j*pi*tau)
    E4=1+240*mp.fsum((n**3*Q**n/(1-Q**n) for n in range(1,80)))
    Delta=Q*mp.fprod((1-Q**n)**24 for n in range(1,80))
    return E4**3/Delta

def base_delta(tau):
    j=jinv(tau); Y=mp.log(2+abs(j)**2)/(4*pi)
    return -3/pi*mp.log(tau.imag*eta4abs(tau)), (6/pi)*(2*j.real)/(1+abs(j)**2)/mp.sqrt(Y)

for tau in [mp.mpc('0.23','1.1'), mp.mpc('0.4','0.95'), mp.mpc('0.19','1.7')]:
    b,d=base_delta(tau)
    for other in [tau+1,-1/tau]:
        bo,do=base_delta(other)
        assert abs(bo-b)<mp.mpf('1e-45') and abs(do-d)<mp.mpf('1e-45')
    assert b+mp.mpf('0.01')*d>0 and b-mp.mpf('0.01')*d>0
print('S,T numerical invariance checked in 3 generic points (65 digits)')
for y in [2,3,5]:
    # First Fourier cosine projection of difference / expected; discrete quadrature exponentially accurate.
    N=32; terms=[]
    for l in range(N):
        tau=mp.mpc(mp.mpf(l)/N,y); _,d=base_delta(tau)
        terms.append(d*mp.exp(-2j*pi*l/N))
    ratio=mp.fsum(terms)/N/(6/pi*mp.exp(-2*pi*y)/mp.sqrt(y))
    assert abs(ratio-1)<mp.mpf('1e-5'), ratio
    print('half-mode ratio at y=',y, ':',mp.nstr(ratio.real,18))
# Nonforward crossing for rescaled abelian Veneziano amplitudes and forward closed form.
for aa in [mp.mpf('0.7'),mp.mpf('1.4')]:
    def G(u,v,w):
        u,v,w=aa*u,aa*v,aa*w
        return -(mp.gamma(-u)*mp.gamma(-v)/mp.gamma(1+w)+mp.gamma(-v)*mp.gamma(-w)/mp.gamma(1+u)+mp.gamma(-w)*mp.gamma(-u)/mp.gamma(1+v))
    st=(mp.mpf('0.21'),mp.mpf('-0.08'),mp.mpf('-0.13'))
    assert all(abs(G(*st)-G(*p))<mp.mpf('1e-60') for p in permutations(st))
    tiny=mp.mpf('1e-20')
    assert abs(G(st[0], tiny,-st[0]-tiny)-pi*mp.tan(pi*aa*st[0]/2)/(aa*st[0]))<mp.mpf('1e-17')
print('all checks pass; no actual D3 amplitude claim')

# Fixed-spectrum orbit + three slopes. For finite x, stable clipping identity.
r,sodd=5,7
L=1-(sp.Rational(1,r*r)+sp.Rational(1,sodd*sodd))/2
D=sp.Rational(1,r*r)-sp.Rational(1,sodd*sodd)
assert L==sp.Rational(1188,1225) and D==sp.Rational(24,1225)
w0,d=sp.symbols('w0 d')
assert sp.expand(1-w0+(w0/2+d)/r**2+(w0/2-d)/sodd**2)==1-L*w0+D*d
for n in [1,3,5,7,15]:
    assert (r*n)%2==1 and (sodd*n)%2==1
print('fixed-spectrum moment, no changes at odd levels 1 & 3 checked exactly')

def orbit(tau,N=4):
    Y=tau.imag; terms=[]
    import math
    for q in range(N+1):
        for p in range(-N,N+1):
            if q==0 and p<=0: continue
            if math.gcd(p,q)!=1: continue
            X=Y/abs(p+q*tau)**2
            W=mp.exp(-8*pi/X)
            terms.append((X,W))
    Z=mp.fsum(w for x,w in terms)
    return mp.fsum(x*w for x,w in terms)/Z,terms,Z

def clip(z,eta):
    # 1/2(1+sqrt(z²+eta²)-sqrt((z-1)²+eta²)); stable near 0 and 1.
    a=mp.sqrt(z*z+eta*eta); b=mp.sqrt((z-1)**2+eta*eta)
    if z<=mp.mpf('.5'):
        if z<0:
            return eta*eta/((a-z)*(a+b+1)) # stable rationalization
        return (1+(2*z-1)/(a+b))/2
    return 1-clip(1-z,eta)
# verify stable expression for negative z against direct analytic formula
for zz in [-20,-1,-.2,0,.2,.5,.9,2]:
    zz=mp.mpf(zz); et=mp.mpf('.03')
    raw=(1+mp.sqrt(zz**2+et**2)-mp.sqrt((zz-1)**2+et**2))/2
    actual=clip(zz,et)
    assert abs(raw-actual)<mp.mpf('1e-60'),(zz,raw,actual)

def model(tau,kappa):
    mu,_,_=orbit(tau)
    base,half=base_delta(tau)
    j=jinv(tau)
    eta=mp.exp(-abs(j)**2)
    l=mp.mpf(int(sp.numer(L)))/int(sp.denom(L)); dd=mp.mpf(int(sp.numer(D)))/int(sp.denom(D))
    w=clip((1-base/mu)/l,eta)
    # At weak cusp w>0 with enormous slack against eta; near strong points
    # numerically avoid subtracting tiny complementary weights for precision.
    d=w*(clip(mp.mpf('.5')+kappa*half/(mu*dd*w),eta)-mp.mpf('.5'))
    return mu*(1-l*w+dd*d),w,d,mu

for tau in [mp.mpc('.31','1.1'),mp.mpc('.12','1.9'),mp.mpc('.2','3')]:
    rho,w,d,mu=model(tau,mp.mpf('.1'))
    assert w>0 and w<1 and abs(d)<=w/2 # < analytically, may saturate at finite precision
    for tau2 in [tau+1,-1/tau]:
        assert abs(orbit(tau2)[0]-mu)<mp.mpf('1e-14')
print('primitive orbit moment invariant numerically under S,T; positive double-clip test passed')
for y in [3,5]:
    N=24; f=[]
    for i in range(N):
        tau=mp.mpc(mp.mpf(i)/N,y)
        rr,_,_,_=model(tau,mp.mpf('.1')); bb,_=base_delta(tau)
        f.append((rr-bb)*mp.exp(-2j*pi*i/N))
    ratio=mp.fsum(f)/N/(mp.mpf('.1')*6/pi*mp.exp(-2*pi*y)/mp.sqrt(y))
    assert abs(ratio-1)<mp.mpf('1e-6'),ratio
    print('fixed-spectrum half Fourier ratio at y=',y, ':',mp.nstr(ratio.real,18))
# Direct nonforward partial-fraction certificate, with rigorous coarse tail bound
# R_n<=2/n at -1<at<0 and n>=N>2 max(|as|,|au|) implies tail <=8/(N-1).
for aa in [mp.mpf('.7'),mp.mpf('1.4')]:
    xx=aa*mp.mpc('.24','.17'); zz=aa*mp.mpf('-.1'); uu=-xx-zz
    GG=-(mp.gamma(-xx)*mp.gamma(-zz)/mp.gamma(1+uu)+mp.gamma(-xx)*mp.gamma(-uu)/mp.gamma(1+zz)+mp.gamma(-zz)*mp.gamma(-uu)/mp.gamma(1+xx))
    N=1000; R=mp.mpf(2); terms=[]
    # Recurrence R_(n+1)/R_n=(n+z)/(n+1), using odd n only.
    for n in range(1,N):
        if n%2: terms.append(R*(1/(n-xx)+1/(n-uu)))
        R*= (n+zz)/(n+1)
    error=abs(GG-mp.fsum(terms))
    assert error<mp.mpf(8)/(N-1)
    print('partial-fraction value error with rigorous coarse tail bound:',mp.nstr(error,6),' < ',mp.nstr(mp.mpf(8)/(N-1),6))
