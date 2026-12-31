"""Local density test and hostile bump, without inferring a physical vertex."""
import mpmath as mp
import sympy as sp

n = sp.symbols('n', integer=True, nonnegative=True)
m = sp.gamma(n+2)/sp.gamma(n+sp.Rational(3,2))
def mom(k,p):
    return sp.gamma(3+p)/2 * sp.gamma(n+sp.Rational(3+k-p,2))/sp.gamma(n+sp.Rational(3,2))
assert sp.simplify(mom(1,0)-m)==0
assert sp.simplify(mom(0,1)-3*m/(n+1))==0
assert sp.simplify(sp.expand_func(mom(0,2))-24/(2*n+1))==0
assert sp.simplify(2*mom(2,1)-6*m)==0
# Only the joint-origin differential is assumed for this multiplicative error.
assert sp.Matrix([[1,1],[1,sp.Rational(1,2)]]).det()!=0
b,delta,alpha=sp.symbols('b delta alpha', real=True)
a=sp.atan(b)/sp.pi
G=1/(1+b*b)
def occ(x):
    return sp.series(sp.exp(-x*delta)/(1-sp.exp(-delta)),delta,0,1).removeO()
nu=a+sp.Rational(1,2)
orb=2*sp.I*alpha*G*(occ(1-nu)-occ(nu))
for i,j in [(1-a,a),(-a,1+a)]:
    spin=sp.I*G*(occ(i)-occ(j))/2
    current=sp.simplify(orb-4*alpha*spin)
    assert sp.diff(current,b).subs(b,0)==0
    assert sp.simplify(current**2+4*alpha**2*G**2)==0
print('Density response, real-cycle moment bounds and cap diagonal pass.')

mp.mp.dps=45
def bump(x):
    return mp.exp(-1/((x-1)*(2-x))) if 1<x<2 else 0
def curvature(x):
    if not 1<x<2:
        return 0
    v=(x-1)*(2-x)
    return bump(x)*((3-2*x)**2*(1-2*v)/v**4-2/v**2)
points=[1,mp.mpf('1.25'),mp.mpf('1.5'),mp.mpf('1.75'),2]
norm=mp.quad(bump,points)
for k in range(3):
    ans=mp.quad(lambda x:x**k*curvature(x),points)/(norm*mp.gamma(k+2))
    assert abs(ans-(mp.mpf(1)/3 if k==2 else 0)) < mp.mpf('1e-34')
print('Smooth bump passes both calibrations and shifts row 2 by 1/3 in m2 units.')
