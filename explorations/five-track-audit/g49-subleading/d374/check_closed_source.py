"""D374: modular spin/ghost residue and closed cutoff kernels."""
import mpmath as m
import sympy as s
m.mp.dps=65
def th(n,z,t):return m.jtheta(n,m.pi*z,m.exp(-m.pi*t))
def eta(t):
    q=m.exp(-2*m.pi*t)
    return m.exp(-m.pi*t/12)*m.qp(q,q)
def E(z,t):return th(1,z,t)/m.diff(lambda u:th(1,u,t),0)
def spin(z,e,t):return 2*th(1,z/2,t)**2*th(1,e*z,t)**2
# Exact cancellation of spin Gaussian by the prime form; use conjugate
# pair's Euclidean positive distance (overall moduli phase stripped).
for T,xs,es in [('0.35','.31','.12'),('.78','.62','-.18'),('1.5','.24','.07')]:
    t=m.mpf(T); x=m.mpf(xs); e=m.mpf(es); z=1j*t*x; Q2=m.mpf('.5')+2*e*e
    a=spin(z,e,t)*abs(E(z,t))**(-Q2)/eta(t)**12
    b=t**(4-Q2)*spin(x,e,1/t)*abs(E(x,1/t))**(-Q2)/eta(1/t)**12
    assert abs(a-b)<m.mpf('1e-52')*(1+abs(a)+abs(b))
# Closed massless limit of the normalized second-angle mark.
for xs in ['.11','.37','.79']:
    x=m.mpf(xs); t=m.mpf('.04')
    mark=4*x*x*th(1,x/2,1/t)**2*m.diff(lambda z:th(1,z,1/t),0)**2/eta(1/t)**12
    want=64*m.pi**2*x*x*m.sin(m.pi*x/2)**2
    assert abs(mark/want-1)<m.mpf('1e-50')
    # quarter from two SWY picture changes; half because Taylor coefficient.
    bos_spin=mark/(8*(m.sin(m.pi*x)/m.pi)**2)
    angle_coeff=2*m.pi**4*x*x/m.cos(m.pi*x/2)**2
    assert abs(bos_spin/angle_coeff-1)<m.mpf('1e-50')
# Explicit angular boundary divergence/finite constant in this chart.
for ds in ['.001','.0001','.00001']:
    d=m.mpf(ds)
    f=lambda x:2*m.pi**4*x*x/m.cos(m.pi*x/2)**2
    value=m.quad(f,[0,m.mpf('.5'),1-d])
    rem=value-8*m.pi**2/d-16*m.pi**2*m.log(d)
    assert abs(rem-16*m.pi**2*(m.log(m.pi)-1))<m.mpf('250')*d
# D373 transverse zero mode equals closed heat kernel with effective x d.
a,h,t,x=s.symbols('a h t x',positive=True)
D2=4*s.pi**2*a*h; L=s.pi*a/(2*t)
assert s.simplify(x*x*D2/(4*L)-2*s.pi*t*h*x*x)==0
# Massless closed cut and its cancelled-propagator contact.
ell,L,h,a=s.symbols('ell L h a',positive=True)
K=(4*s.pi*ell)**(-3)*s.exp(-s.pi**2*a*h/ell)
I0=s.integrate(K.subs(h,0),(ell,L,s.oo))
I1=s.integrate(s.diff(K,h).subs(h,0),(ell,L,s.oo))
assert s.simplify(I0-1/(128*s.pi**3*L**2))==0
assert s.simplify(I1+a/(192*s.pi*L**3))==0
assert s.simplify(s.diff(K,h).subs({h:0,ell:L})+a/(64*s.pi*L**4))==0
print('PASS: modular spin/prime cancellation, closed flux pole normalization and angular endpoint, effective displacement, finite closed heat kernels.')
