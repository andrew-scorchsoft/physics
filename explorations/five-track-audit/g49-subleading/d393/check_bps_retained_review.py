"""Independent exact normalizations, shell and retained finite-log checks."""
import sympy as S
import mpmath as m

# Metric determinant and axion flux, with algebraic sine-angle products.
f,h1,h2,g,N,ap,st,sp,ct,cp,b1,b2,k = S.symbols("f h1 h2 g N ap st sp ct cp b1 b2 k",positive=True)
pi = S.pi
c=(h1*h2)**(-S.Rational(1,4))
vol=c**5*f**S.Rational(1,2)*h1*h2
assert S.simplify(vol/(c*f**S.Rational(1,2)))==1
assert S.simplify(vol/(c*f**(-S.Rational(1,2))*h1)-f/h1)==0
L4=4*pi*g*N*ap**2/(ct*cp)
kappa=64*pi**7*g**2*ap**4
flux=S.simplify(4*S.I*pi**3*g*st*sp*L4/(2*kappa))
assert S.simplify(flux-S.I*N*st*sp/(8*pi**3*ap**2*ct*cp))==0
assert S.simplify((g**S.Rational(1,2))**(5-1))==g**2

# Independent Newton shell normalization and pointwise scaled limit.
a,b,r=S.symbols("a b r",positive=True)
rad=S.integrate(r/(a**4*b**4),(r,0,a))+S.integrate(r**(-3)/b**4,(r,a,b))+S.integrate(r**(-7),(r,b,S.oo))
assert S.simplify(rad-(1/(a**2*b**4)-1/(3*b**6)))==0
unsmeared = S.Rational(1,4)*(S.integrate(r,(r,0,1))+S.integrate(r**(-3),(r,1,S.oo)))
assert unsmeared==S.Rational(1,4)

# Probe expansion from direct H differentiation and independent normalization.
H,z=S.symbols("H z",positive=True)
probe=S.sqrt((1+(z*b1)**2/H)*(1+(z*b2)**2/H))-(1/H-1)*z**2*b1*b2
dseries=S.series(S.diff(probe,H).subs(H,1),z,0,6).removeO()
expected=-z**2*(b1-b2)**2/2+z**4*(b1**2-b2**2)**2/4
assert S.expand(dseries-expected)==0
Q=4*pi*kappa*k/(8*(pi**5/12)*g)
T=1/(8*pi**3*g*ap**2)
d=S.symbols("d",positive=True)
longitudinal=S.integrate(2*pi**2*r**3/(r**2+d**2)**4,(r,0,S.oo))
assert longitudinal==pi**2/(6*d**4)
assert S.simplify(Q*longitudinal/2-32*pi**5*k*g*ap**4/d**4)==0
assert S.simplify(-Q*longitudinal/(4*T)+128*pi**8*k*g**2*ap**6/d**4)==0

# Retained chart p inverse moments by independent t integral.
n=2
m.mp.dps=65
C=m.gamma(n+3)/(2*m.gamma(n+m.mpf("1.5")))
assert m.almosteq(C,32/(5*m.sqrt(m.pi)))
for p in [0,1,2,m.mpf("2.5")]:
    direct=m.gamma(3-p)*m.quad(lambda t:t**(2*n+2+p)*m.exp(-t*t),[0,1,m.inf])/m.gamma(n+m.mpf("1.5"))
    exact=m.gamma(3-p)*m.gamma(n+m.mpf("1.5")+p/2)/(2*m.gamma(n+m.mpf("1.5")))
    assert m.almosteq(direct,exact)
# Exact finite log constants, independently integrate J and J derivative in t.
constant=-m.euler-m.digamma(n+3)/2
kk=m.gamma(n+m.mpf("1.5"))
M2=m.gamma(n+m.mpf("2.5"))/(2*kk)
for x in map(m.mpf,("1e-4","1e-6","1e-8")):
    w=lambda t:t**(2*n+5)*m.exp(-t*t)/kk
    J=m.quad(lambda t:w(t)*m.exp(x*t)*m.e1(x*t),[0,1,5,15,40])
    Jprime=m.quad(lambda t:w(t)*(t*m.exp(x*t)*m.e1(x*t)-1/x),[0,1,5,15,40])
    D1=x*M2-x*x*J
    D2=2*x*J+x*x*Jprime
    # Subtract the logs independently to expose fixed finite constants.
    c1=(x*M2-D1)/(C*x*x)-m.log(1/x)
    c2=D2/(C*x)-2*m.log(1/x)
    budget=20*x*m.log(1/x)
    assert abs(c1-constant)<budget,(x,c1,constant,budget)
    assert abs(c2-(2*constant-1))<budget,(x,c2,2*constant-1,budget)
    print("x=",m.nstr(x,4),"D1 finite log constant:",m.nstr(c1,14),"D2:",m.nstr(c2,14))
assert S.simplify(2/((S.Rational(5,2)-1)*(S.Rational(5,2)-2)*(3-S.Rational(5,2))))==S.Rational(16,3)
print("All independent normalization, shell, probe and finite-log tests passed.")
