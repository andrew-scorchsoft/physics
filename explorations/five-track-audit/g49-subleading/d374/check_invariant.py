"""Actual leading SWY relative-cutoff response under a pure chi chart change."""
import mpmath as m
m.mp.dps=50
k=4*m.pi**m.mpf('1.5')
def avg(n,f):
    return 2*m.quad(lambda r:r**(2*n+2)*m.exp(-r*r)*f(r),[0,1,m.inf])/m.gamma(n+m.mpf('1.5'))
def mn(n):return m.gamma(n+2)/m.gamma(n+m.mpf('1.5'))
def curv(v):return v[2]-2*v[1]+v[0]
# Work directly with Gamma(3) z=h*r0 moments at r=q*r0.
def heat(n,t):
    return 3/k/mn(n)*avg(n,lambda r:r**-1*(1+t/r)**-4)
def cutoff(n,t):
    return 24*t/k/mn(n)*avg(n,lambda r:r**-2*(1+t/r)**-5)
def cutoff_direct(n,t):
    # V=8h-2h^2*r0, density multiplier for chi -> (1+h)chi
    return 24/k/mn(n)*avg(n,lambda r:r**-1*((1+t/r)**-4-(1+t/r)**-5))
def sharp(n,L):
    return L**4/k/mn(n)*avg(n,lambda r:r**3*m.exp(-L*r))
def sharp_direct(n,L):
    # Integrate 8 z - 2 z^2 at z in [0,L r], with z^2 exp(-z)/2.
    return avg(n, lambda r:(4*m.gammainc(4,0,L*r)-m.gammainc(5,0,L*r))/r)/k/mn(n)
for t in (m.mpf('0'),m.mpf('.2'),m.mpf('1'),m.mpf('3'),m.mpf('20')):
    a=[cutoff(n,t) for n in range(3)]
    b=[cutoff_direct(n,t) for n in range(3)]
    assert max(abs(x-y) for x,y in zip(a,b))<m.mpf('1e-47')
    c=[heat(n,t) for n in range(3)]
    print('t',t,'curv heat',m.nstr(curv(c),18),'curv chart edge',m.nstr(curv(a),18))
assert abs(curv([heat(n,0) for n in range(3)])-1/k)<m.mpf('1e-48')
assert abs(curv([cutoff(n,1) for n in range(3)]))>m.mpf('1e-4')
for L in (m.mpf('.5'),m.mpf('1'),m.mpf('2'),m.mpf('40')):
    v=[sharp(n,L) for n in range(3)]
    assert max(abs(v[n]-sharp_direct(n,L)) for n in range(3))<m.mpf('1e-46')
    print('L',L,'curv sharp edge',m.nstr(curv(v),18))
print('SWY exact smooth/finite-cutoff matching identities passed')
