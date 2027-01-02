"""Recheck of the source arithmetic (sections 1 and 6), the moduli regions, and the germ shift of section 4.
Imports nothing from the repository.  Nonzero exit on failure."""
import sympy as s, mpmath as m, sys
m.mp.dps = 40; bad = []
def chk(n, c):
    print('  [%s] %s' % ('ok' if c else 'FAIL', n)); bad.append(n) if not c else None
L, pi, I = s.Symbol('L'), s.pi, s.I; R = s.Rational
a1 = lambda S: s.expand(S/(128*pi)+R(1, 128))
print('printed sum')
kap, Y, phi, th = -pi+2*L, 2*pi+2*L, -pi-10*L, 16*pi         # (2.45),(2.51),(2.58),(2.65)
S = s.expand(kap+Y+phi+th); wall = 16*L-8*pi
chk('S = 16 pi - 6 L, a1 = 17/128 - 3L/(64 pi)', S == 16*pi-6*L and s.expand(a1(S)-R(17, 128)+3*L/(64*pi)) == 0)
chk('(2.155): 1/8 - 3L/(64 pi)', s.expand(a1(S-pi)-R(1, 8)+3*L/(64*pi)) == 0)
chk('wall only: 9/128 + 5L/(64 pi)', s.expand(a1(S+wall)-R(9, 128)-5*L/(64*pi)) == 0)
dU, dUpp = -(pi/2+L), 4*pi                                   # (2.172) read through (2.56); dU'' from (2.58)
chk('(2.58) = 10 dU + dU"', s.expand(10*dU+dUpp-phi) == 0)
phi2 = s.expand(10*2*dU+dUpp); print('     without the factor 2 of (2.56): position trace =', phi2)
chk('= -20 L - 6 pi', s.expand(phi2+20*L+6*pi) == 0)
S2 = s.expand(S-phi+phi2+wall); print('     printed sum + wall + that change: S =', S2, ', a1 =', a1(S2))
chk('L cancels and a1 = 1/32, not 1/8', a1(S2) == R(1, 32))
print('phase and size of A')
ax, dil = I*s.sqrt(2)/pi, s.sqrt(2)/pi                       # (1.46), (1.41)
A = s.simplify((ax+I*dil)/s.sqrt(2))
chk('dtau_1 = axion, dtau_2 = dilaton in (A.25): A = 2i/pi', A == 2*I/pi)
chk('labels exchanged: the two cancel', s.simplify((dil+I*ax)/s.sqrt(2)) == 0)
two = s.simplify((2*I+I*2)/s.sqrt(2))                        # (1.45) axion, (1.43) dilaton, coefficient of p^mu
chk('(1.43),(1.45) in (A.25) give |2 sqrt2|, as printed in (2.57)', s.Abs(two) == 2*s.sqrt(2))
chk('(2.57)/(1.44) = 2/pi', s.simplify(2*s.sqrt(2)/(s.sqrt(2)*pi)-2/pi) == 0)
pair = lambda A: s.simplify(8/(4*pi**3*A**2)*pi/16)          # D2/(C_D A^2) = 16 C1/(pi tau2)
chk('a0 = -1/32 for 2i/pi, -1/64 for the printed (1.47)', pair(A) == -R(1, 32) and pair(2*s.sqrt(2)*I/pi) == -R(1, 64))
chk('one mark: (-1/256) A i S = S/(128 pi)', s.simplify(-R(1, 256)*A*I*L-L/(128*pi)) == 0)
x = 2*pi; chk('3/256 agrees with K_1: 1+3/(8x), x = 2 pi tau2', s.simplify(R(3, 256)*16/pi-R(3, 8)/x) == 0)

print('regions and the interface, straight from w1 w2 = -q')
def sew(beta, al, L, f, q, h=0):
    k = al*L*m.exp(h/2)                                      # h rescales both open coordinates: w -> e^{h/2} w
    M1 = m.matrix([[k, k*beta], [-beta-L*f, 1-L*f*beta]]); M2 = m.matrix([[k, -k*beta], [beta+L*f, 1-L*f*beta]])
    N = m.inverse(M1)*m.matrix([[0, -q], [1, 0]])*M2; d = m.sqrt(m.det(N)); T = m.acosh(abs(N[0, 0]+N[1, 1])/2/d)
    a, b, c = N[1, 0], N[1, 1]-N[0, 0], -N[0, 1]; r = m.sqrt(b*b-4*a*c); zs = sorted([(-b+r)/2/a, (-b-r)/2/a])
    return T, m.re(-1j*m.log((1j-zs[1])/(1j-zs[0])))
fp = lambda b: m.mpf(1)/2*(1-b*b)/(1+b*b)                    # bounded, reflection-odd
al, lam = m.mpf(10)**5, m.mpf(40); LL = al*lam
LL = m.mpf(40); # ordered limit: alpha large at fixed L
mn = min(2*sew(b, al, LL, fp(b), q)[0] for b in (1/(2*LL), m.mpf('.1'), m.mpf(1), 2*LL) for q in (1, m.mpf('.1')))
us = [sew(b, al, LL, fp(b), 1)[1] for b in (1/(2*LL), 2*LL)]
print('     C(OO): min 2 pi t = %s against log alpha^2 = %s ; u from %s to %s (1/L = %s)' % tuple(m.nstr(q, 6) for q in (mn, m.log(al**2), us[0], us[1], 1/LL)))
chk('C(OO) covers 2 pi t > log alpha^2, 1/L < u < pi-1/L : the range printed for CO-(O) on p.114, not (2.91)',
    abs(mn-m.log(al**2)) < 1e-2 and abs(us[0]*LL-1) < 1e-2 and abs((m.pi-us[1])*LL-1) < 1e-2)
print('germ shift, transverse representative, from the same maps')
def wallint(eps, L, al):
    hf = lambda b: eps*m.sin(2*m.atan(b))**2
    g = lambda y: sew(m.exp(y), al, L, fp(m.exp(y)), 1, hf(m.exp(y)))
    dl = m.mpf(10)**-12
    def F(y):
        T, u = g(y); return 8*m.cot(u)*(g(y+dl)[0]-g(y-dl)[0])/(2*dl)
    y0 = m.log(2*L); return m.quad(F, [-y0, -3, -1, 0, 1, 3, y0], maxdegree=5)
for LL in (40, 160):
    a = m.mpf(10)**7; w0 = wallint(0, LL, a); eps = m.mpf('.3'); w1 = wallint(eps, LL, a)
    u0 = 2*m.atan(1/(2*m.mpf(LL))); pred = 4*eps*(m.pi-2*u0)+8*eps*m.sin(u0)*m.cos(u0)*(-1)
    pred = 4*(m.quad(lambda u: m.cot(u)*eps*2*m.sin(u)*m.cos(u), [u0, m.pi-u0]))
    J = 2*LL-m.mpf(1)/(2*LL)-m.pi+4*m.atan(1/(2*m.mpf(LL)))
    print('     L=%d: 8J error %s ; shift %s, exact %s, 4 pi eps = %s' % (LL, m.nstr(w0-8*J, 3), m.nstr(w1-w0, 9), m.nstr(pred, 9), m.nstr(4*m.pi*eps, 9)))
    chk('wall = 8J and shift = 4 int cot u h\' du', abs(w0-8*J) < 1e-4 and abs(w1-w0-pred) < 1e-4)
chk('shift -> 4 pi eps', abs(w1-w0-4*m.pi*eps) < .05)
print('FAIL: %s' % bad if bad else 'PASS'); sys.exit(1 if bad else 0)
