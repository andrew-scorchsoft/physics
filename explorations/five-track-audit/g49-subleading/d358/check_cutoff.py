"""Check the nonzero Fourier coefficient of the neutral wrapped-M5 heat kernel.
All times are in units of the torus volume v0 in 2612.27028v1, sec 3.2.1.
No assertion about the full M-theory amplitude is made.
"""
import mpmath as m
m.mp.dps=65

def integrals(y,n,d,L):
    a=2*m.pi**2*y*n*n; b=y*d*d/2
    exact=m.sqrt(m.pi/b)*m.exp(-2*m.sqrt(a*b))
    # scaled quadrature on log time around the saddle, with bounded error from split tails
    u0=m.sqrt(b/a)
    f=lambda z: m.exp(-z/2-a*u0*m.exp(z)-b/u0*m.exp(-z))/m.sqrt(u0)/exact
    q=m.quad(f,[-20,-4,0,4,20]); assert abs(q-1)<m.mpf('1e-42'),(y,n,d,q)
    # upper tail integral after shift by L, factored out e^{-aL}
    qtail=m.quad(lambda w: (L+w/a)**(-m.mpf('1.5'))*m.exp(-w-b/(L+w/a)),[0,1,10,60,150])/a
    tail=m.exp(-a*L)*qtail/exact
    bound=L**(-m.mpf('1.5'))*m.exp(-a*L)/(a*exact)
    assert 0<tail<=bound, (tail,bound)
    # full positive charge contribution from the sign pair (n,d), after Fourier prefactor
    pair=2*m.sqrt(y/(2*m.pi))*exact
    assert abs(pair-2*m.exp(-2*m.pi*y*abs(n*d))/abs(d)) < m.mpf('1e-58')
    return u0, m.log10(tail), m.log10(bound)

for y in [m.mpf('1'),m.mpf('5'),m.mpf('20')]:
    for L in [m.mpf('0.1'),m.mpf('1'),m.mpf('10')]:
        u,lt,lb=integrals(y,1,1,L)
        print('y=',y,'Tcut/v=',L,'saddle=',m.nstr(u,10),'log10 fraction=',m.nstr(lt,9),'log10 bound=',m.nstr(lb,9))
    for n,d in [(1,2),(2,1),(3,2)]: integrals(y,n,d,m.mpf(1))
# same E0 Fourier amplitude, limits in opposite order
assert integrals(m.mpf(5),1,1,m.mpf(10))[1] < -400
print('fixed-charge Fourier coefficient checks and long-proper-time bound passed')
