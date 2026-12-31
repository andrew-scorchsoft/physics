import sympy as sp
import mpmath as mp
u,g=sp.symbols('u g', positive=True)
assert sp.integrate(u/(u+g)**3,(u,0,sp.oo))==1/(2*g)
a,b,h=sp.symbols('a b h', positive=True)
R=a+b+h+g
f=R**-3
assert sp.diff(f,h,2)==sp.diff(f,a,b)
assert sp.integrate(sp.integrate(a*b*sp.diff(f,h,2).subs(h,0),(a,0,sp.oo)),(b,0,sp.oo))==sp.integrate(u/(u+g)**3,(u,0,sp.oo))
s,t=sp.symbols('s t')
assert sp.expand(s**3+t**3+(-s-t)**3-3*s*t*(-s-t))==0
# One strictly positive charge-one Poisson contribution, arbitrary fixed shape y.
mp.mp.dps=30
def integrand(v, aa,bb,c,d,y):
    R=aa+bb+c*d/(c+d)
    U=mp.matrix([[aa+bb+d,d],[d,c+d]])
    H=(4*mp.pi/v)*U
    n=mp.matrix([1,0]);w=mp.matrix([1,0])
    Z=mp.exp(-mp.pi*y*((n.T*H*n)[0]+(w.T*(H**-1)*w)[0]))
    G=(4*mp.pi)**-4*mp.det(U)**-2*y/mp.sqrt(mp.det(H))*Z
    return G/R
for v in [mp.mpf('0.1'),mp.mpf('3'),mp.mpf('17')]:
    p=[mp.mpf(x) for x in ['.2','.4','.5','.7']]
    q=integrand(v,*[v*z for z in p],mp.mpf(2))
    ref=integrand(mp.mpf(1),*p,mp.mpf(2))
    assert q>0 and abs(q*v**5/ref-1)<mp.mpf('1e-25')
print('first derivative boundary identity, cubic crossing and positive charge-one scaling pass')
