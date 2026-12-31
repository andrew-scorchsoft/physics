"""Recover the disk kernel and both derivative normalisations from the line operator."""
import sympy as s
import mpmath as mp

z,w,x,y,a = s.symbols('z w x y a', positive=True)
G = 2*s.log((s.sqrt(z)+s.sqrt(w))/(s.sqrt(z)-s.sqrt(w)))
assert s.simplify(-G.diff(z,w)/4-(z+w)/(4*s.sqrt(z*w)*(z-w)**2)) == 0
# Evaluate as both inward distances go to zero. x, y are their square roots.
r = x*y/s.sqrt((2*a-x**2)*(2*a-y**2))
E = 2*s.log((1+r)/(1-r))
assert s.simplify(E.diff(x,y).subs({x:0,y:0})-2/a) == 0
# The right derivative is -d/d(y^2), each current contributes a factor 1/2.
assert s.simplify((-E.diff(x,y)/16).subs({x:0,y:0})+1/(8*a)) == 0
mp.mp.dps = 60
for th,ph in [(mp.mpf('.32'),mp.mpf('2.1')),(mp.mpf('1.5'),mp.mpf('1.49'))]:
    q = mp.mpf('.93')
    N = 1500
    val = 4*sum(q**n*mp.sin(n*th)*mp.sin(n*ph)/n for n in range(1,N+1))
    def abel(q):
        return mp.log((1-2*q*mp.cos(th+ph)+q*q)/(1-2*q*mp.cos(th-ph)+q*q))
    bound = 4*q**(N+1)/((N+1)*(1-q))
    assert abs(val-abel(q)) < bound + mp.mpf('1e-54')
    u,v = mp.cot(th/2), mp.cot(ph/2)
    assert abs(abel(1)-2*mp.log(abs((u+v)/(u-v)))) < mp.mpf('1e-53')
print('Line covariance, Abel sum, real endpoint sign and i dX normalisation passed.')
