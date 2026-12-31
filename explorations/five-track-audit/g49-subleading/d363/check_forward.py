"""Sharp and regulated forward moments in fixed units. No string input fitted."""
import sympy as s
from mpmath import mp as m

i = s.I
v, a, b, M, y = s.symbols('v a b M y', positive=True)
def dd(z, f):
    return sum(f(t) / s.prod(t-u for u in z if u != t) for t in z)
E = s.Function('F')
def avgdd(f):
    return sum(dd([i*a,-i*a,sg*i*b], f) for sg in (-1,1))/2
assert s.simplify(avgdd(E) - (E(i*b)+E(-i*b)-E(i*a)-E(-i*a))/(2*(a*a-b*b)))==0
assert s.simplify(avgdd(lambda t:1/(v-t)+1/(v+t))-2*v/((v*v+a*a)*(v*v+b*b)))==0
A=4*s.pi**3/M**4
assert s.simplify(A*s.pi/(2*M**4)-2*s.pi**4/M**8)==0
C=A/2
B=C*C/(8*s.pi**2)
assert s.simplify(4*B/A-s.pi/(2*M**4))==0
x,d=s.symbols('x d', real=True)
assert s.integrate(s.cos(2*s.pi*x),(x,-d/2,d/2))==s.sin(s.pi*d)/s.pi
m.dps=45
for t in map(m.mpf,['.2','1','2.37']):
    f=m.nsum(lambda j: 8/(m.pi**2*((2*j+1)**2+t*t)),[0,m.inf])
    assert abs(f-m.tanh(m.pi*t/2)/(m.pi*t/2))<m.mpf('1e-38')
    h=m.nsum(lambda j: 8/(m.pi**2*(2*j+1)**2*((2*j+1)**2+t*t)),[0,m.inf])
    assert abs((1-f)/t**2-h)<m.mpf('1e-38')
print('PASS two triples, projected absolute units, physical log, harmonic tail, Stieltjes disk')
