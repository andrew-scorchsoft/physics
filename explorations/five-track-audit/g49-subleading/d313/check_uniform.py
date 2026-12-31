"""Uniform remainder, moving separation layer and central charge checks."""
import sympy as S
import mpmath as m
h,H,t=S.symbols('h H t',positive=True)
def moment(n):
    return S.simplify(t**3*(t**(n-6)*t**3/3 + S.integrate(h**(n-4),(h,t,H))))
assert S.simplify(moment(2)-4*t**2/3+t**3/H)==0
assert S.simplify(moment(3)-t**3*(S.log(H/t)+S.Rational(1,3)))==0
m.mp.dps=40
ref=2*m.besselk(3,2)
for p,ex in [(m.mpf(1)/2,1.75),(m.mpf(3)/4,1),(m.mpf(11)/12,.5)]:
    assert m.almosteq(3-3*p+m.mpf(1)/4,ex)
    for scale in [120,180]:
        z=(p-1)*scale
        I=m.quad(lambda x:m.exp(3*x-6*max(x,z)-m.exp(x)-m.exp(-x)),
                 [-max(20,scale),z,-5,0,15])
        assert abs(I-ref)<m.mpf('1e-24')
print('Uniform remainder and boundary layer coefficient',m.nstr(ref,18))
x,j,v=S.symbols('x j v',positive=True)
u=S.symbols('u',positive=True)
D=(v+u-S.sqrt((v+u)**2-2*v*u*(1-S.cos(x))))/v
assert S.simplify(S.limit(D,v,0)-(1-S.cos(x)))==0
assert S.simplify(D.subs(x,-x)-D)==0
V=-2*S.pi/t**2*(1-S.cos(t*j/(2*S.sqrt(S.pi))))
assert S.expand(S.series(V,t,0,5).removeO()+j**2/4-t**2*j**4/(192*S.pi)+t**4*j**6/(23040*S.pi**2))==0
print('Finite-volume parity, noncompact limit and fixed-angle saddle through g^2 pass.')
