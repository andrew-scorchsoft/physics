"""Displaced RR angular check, independent finite-part test, no full BV integration."""
import itertools as it
import mpmath as m

m.mp.dps=45
for ch in (-1,1):
    for r in ((1,-1),(-1,1)):
        for normal_plane in (2,3,4):
            for normal_charge in (-1,1):
                weights=[a for a in it.product((-1,1),repeat=5) if m.fprod(a)==ch and a[normal_plane]==normal_charge]
                assert len(weights)==8
                for phi in (m.mpf('.2'),m.pi/2,m.mpf('2.9'),m.pi):
                    fs=m.fsum((1 if a[0]!=a[1] else -1)*m.exp(.5j*(r[0]*a[0]+r[1]*a[1])*phi) for a in weights)/8
                    assert abs(fs+m.sin(phi/2)**2)<m.mpf('1e-42')
print('All normal RR spin sums match −sin^2(phi/2)')
for phi in (m.mpf('.2'),m.pi/2,m.mpf('2.9')):
    alpha=m.mpf('1.2'); d=m.mpf('.7'); k=m.mpf('2.1'); km=m.mpf('.3')
    t=alpha*d/2/(1j*alpha*km*m.sin(phi)); s=-m.sin(phi/2)**2*k/km
    assert abs(t*s-1j*d*k/(4*km**2)*m.tan(phi/2))<m.mpf('1e-40')
print('Normal term signed pure-reference normalisation passes')
# Full integrand arbitrary alpha'=1; p^2=-Q on shell.
def E(phi,Q):return m.sin(phi/2)**(-Q)
def R(z):return -2*z*m.sin(z)/m.pi
def D(phi,Q,z):return -Q*E(phi,Q)*(m.cos(z*phi/m.pi)-1)-z/m.pi*E(phi,Q)*m.sin(z*phi/m.pi)*m.tan(phi/2)
# Integrating at fixed cut and subtracting the same logarithmic germ on the full interval away from D3.
def FP(Q,z):
    c=R(z); cutoff=m.mpf('0.3')
    return m.quad(lambda x:D(x,Q,z),[0,m.pi-cutoff])+m.quad(lambda u:D(m.pi-u,Q,z)-c/u,[m.mpf('1e-16'),cutoff])+c*m.log(cutoff)
for Q in map(m.mpf, ['-.3','0','.2']):
    z=m.mpf('.02'); delta=m.mpf('1e-8')
    assert abs(delta*D(m.pi-delta,Q,z)/R(z)-1)<m.mpf('1e-7')
    ratios=[FP(Q,z/2**j)/(z/2**j)**2 for j in range(4)]
    assert abs(ratios[-1]-ratios[-2])<m.mpf('2e-5')
    print('Q',Q,'finite part / zeta^2',m.nstr(ratios[-1],12))
print('Retained pole residue and sign-averaged quadratic finite part pass')
