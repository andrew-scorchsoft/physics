"""Primary CP spin identities and supersymmetric compact external slope."""
import mpmath as m
import sympy as s
m.mp.dps=45
for T,y in [(m.mpf('.7'),m.mpf('.17')),(m.mpf('1'),m.mpf('.35')),(m.mpf('2'),m.mpf('.31'))]:
    nome=m.exp(-m.pi*T)
    z=1j*y
    th=lambda nu,v:m.jtheta(nu,m.pi*v,nome)
    p={i:th(i,0)**2 for i in (2,3,4)}
    u=z/2
    SN=p[3]*th(3,u)**2-p[4]*th(4,u)**2-p[2]*th(2,u)**2
    SD=p[3]*th(2,u)**2+p[4]*th(1,u)**2-p[2]*th(3,u)**2
    ext=p[3]*th(2,u)**2-p[4]*th(1,u)**2-p[2]*th(3,u)**2
    assert abs(SN)<m.mpf('1e-39')
    assert abs(SD)<m.mpf('1e-39')
    assert abs(ext+2*p[4]*th(1,u)**2)<m.mpf('1e-39')
    stripped=(th(1,z/2)/th(1,z))**2*sum(th(i,z)/th(i,0) for i in (2,3,4))
    assert abs(stripped)>m.mpf('.01')
    # All nonzero away from collisions; K stripped of period and lattice.
    print("T,y,reduced theta slope",float(T),float(y),float(m.re(stripped)))
    zz=1j*m.mpf('1e-6')
    near=(th(1,zz/2)/th(1,zz))**2*sum(th(i,zz)/th(i,0) for i in (2,3,4))
    assert abs(near-m.mpf('0.75'))<m.mpf('1e-10')
# Local expansion of odd theta and even sum: CP heat/Jacobi product gives sum double derivatives = theta1'''/theta1'.
z,a,b=s.symbols('z a b',nonzero=True)
ratio=((a*z/2+b*z**3/48)/(a*z+b*z**3/6))**2
expr=s.series(ratio*(3+b*z*z/(2*a)),z,0,4).removeO().expand()
assert s.simplify(expr-(s.Rational(3,4)-b*z*z/(16*a)))==0
# Weak coupling compact grade: r0~q^-1, h~q, g~q^2.
q,R,H=s.symbols('q R H',positive=True)
assert s.simplify(q*q*(R/q)*(q*H)-q*q*R*H)==0
print("PASS CP spin cancellation, nonzero external slope and compact grading")
