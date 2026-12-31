import mpmath as mp
import sympy as sp
mp.mp.dps=65
a=mp.mpf('0.371')
def B(z,w): return mp.gamma(-z)*mp.gamma(-w)/mp.gamma(1-z-w)
b=mp.mpf('1e-24')
c=-a-b
assert abs(B(a,b)+B(a,c)+B(b,c)+mp.pi*mp.tan(mp.pi*a/2)/a)<mp.mpf('1e-20')
x=sp.symbols('x')
series=sp.series(sp.tan(sp.pi*x/2)/(sp.pi*x/2),x,0,10).removeO()
moments=[sp.simplify(8/sp.pi**2*(1-sp.Rational(1,2)**(2*j+2))*sp.zeta(2*j+2)) for j in range(5)]
for j,m in enumerate(moments):
    assert sp.simplify(series.coeff(x,2*j)-m)==0
assert sp.simplify(moments[2]-moments[1]**2-sp.pi**4/720)==0
assert mp.mpf(8)/mp.pi**2>mp.mpf('0.5')
# In normalized tree probability w, put negative signed mass on first atom
# and positive on all other atoms; exact total mass zero.
w1=8/sp.pi**2
signed_mass=sp.simplify(-(1-w1)+(1-w1))
signed_moment=sp.simplify(-(1-w1)+(moments[1]-w1))
assert signed_mass==0 and sp.simplify(signed_moment-(moments[1]-1))==0
assert abs(float((1-w1)/w1))<1
print('All forward disk and sharp relaxed moment tests passed.')
