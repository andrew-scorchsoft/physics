"""D349 blind check. Units alpha'=1. Tests reduced CFT kernels, not the BV action."""
from itertools import product
import mpmath as m

m.mp.dps = 39
pi, j = m.pi, m.j
def check(a, b, tol='1e-28'):
    assert abs(a - b) < m.mpf(tol) * (1 + abs(b)), (a, b)

def geom(x):
    z = m.exp(j*x)
    return m.sin(x/2), m.cos(x/2), z, z.conjugate(), z - z.conjugate()

def spin(x, axis, ket):
    """Fix RR unit charge on one plane. Sum remaining GSO-allowed weights."""
    full = [h for h in product((-1, 1), repeat=5)
            if m.fprod(h) == 1 and h[axis] == 1]
    assert len(full) == 8
    # Both members of each pair agree on 'axis', hence no relative phase there.
    return m.fsum(m.exp(j*(x-pi)*sum(h[i]*ket[i] for i in range(2)
                                       if i != axis)/2) for h in full) / 8

def ns_chiral(x, t):
    s, c, z, w, d = geom(x)
    # Roots continued across the negative (D) ray.
    rz, rw = m.exp(j*x/2), -m.exp(-j*x/2)
    trace = 5 + 3*(z+w)/(2*rz*rw)
    return s**t * (3/(16*t*rz**3*rw) - c*trace/(8*rz*d))

def displaced(x, t, u, h4):
    """Keep the phase at the D3 origin. h4 = alpha' K^2. Inputs real."""
    s, c, z, w, d = geom(x)
    phi = m.exp(j*u*x)
    r = s**t * (1 + j*u*s/(t*c))/4
    n = ns_chiral(x, t).real + s**t * (
          (h4 + u**2/t)/(8*t) + u/t*(5-3*z.real)*z.real/(8*d))
    return phi*r, phi*n

def integral(t):
    return m.beta((t+1)/2, m.mpf('0.5'))

for x in (pi/19, pi/2, pi*9/10):
    s, c, z, w, d = geom(x)
    for ket in product((-1,1), repeat=2):
        check(spin(x, 0, ket), s)
        check(spin(x, 2, ket), s**2)
    for orientation in (1, -1):
        moment = orientation*(-2*c)/d
        check(moment*(-orientation*j*s/2), m.mpf('0.25'))
print('Spin weights and both raised endpoints agree.')

for t in map(m.mpf, ('0.75', '2', '3.5')):
    cut, u, h4 = pi/47, m.mpf('.62'), m.mpf('.55')
    value = m.quad(lambda x: ns_chiral(x, t), [0, pi/2, pi])
    check(value, integral(t)/4 + j/(2*t))
    check(integral(t), pi*m.gamma(1+t)/(2**t*m.gamma(1+t/2)**2))
    end = pi-cut
    s, c, z, w, d = geom(end)
    diff = m.quad(lambda x: m.fsub(*displaced(x,t,u,h4)), [0,end])
    base = m.quad(lambda x: m.sin(x/2)**t*m.exp(j*u*x), [0,end])
    check(diff, (3*s*c/(8*t)+j*u/(8*t**2))*s**t*m.exp(j*u*end) - h4*base/(8*t))
    eps = m.mpf('1e-15')
    for y in displaced(pi-eps, t, u, h4):
        check(eps*y, j*u*m.exp(j*u*pi)/(2*t), '1e-14')
print('NS chiral contact, beta integral, cut difference and both residues agree.')

def residual(t, u, cut, sector):
    end = pi-cut
    total = m.quad(lambda x: displaced(x,t,u,2*u*u)[sector].real -
                   displaced(x,t,0,0)[sector].real, [0,pi/2,end])
    return total + u*m.sin(pi*u)/(2*t)*m.log(1/cut)

for sector in (0, 1):
    vals = [residual(m.mpf(2),m.mpf(u),m.mpf('1e-5'),sector) for u in ('.002','.001')]
    check(vals[0]/vals[1], 4, '1e-4')
    print(('RR','NS')[sector], 'even residual ratio for u and u/2', m.nstr(vals[0]/vals[1], 11))
for power in (6,7):
    moment = lambda b: (3*m.quad(lambda r: r**(power-1)*m.exp(-b*r*r),[0,m.inf]) /
                       m.quad(lambda r: r**power*m.exp(-b*r*r),[0,m.inf]))
    check(moment(1)/moment(m.mpf(1)/16), 4)
print('Gaussian moment scales as the square root of the quartic coefficient.')
