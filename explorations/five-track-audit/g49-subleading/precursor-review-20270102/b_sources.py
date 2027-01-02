"""Source arithmetic, (A.27)/(A.28) ghost signs, the component table of section 4,
and what the one-mark ledger does and does not show.  Exit nonzero on failure."""
import sympy as s, sys, io, contextlib
from fractions import Fraction as Fr
import numpy as np
ok = True
def chk(n, c):
    global ok; ok &= bool(c); print('  [%s] %s' % ('ok' if c else 'FAIL', n))
L, pi = s.symbols('L'), s.pi
print('thesis arithmetic (values read from the page images)')
ann, pos, ferm, Y49, Y155 = -pi+2*L, -pi-10*L, 16*pi, 2*pi+2*L, pi+2*L        # (2.45),(2.58),(2.65),(2.51), and Y from (2.155)
S = s.expand(ann+Y49+pos+ferm)
chk('(2.66) = 16 pi - 6 L', S == 16*pi-6*L)
a1 = lambda S, c=2: s.expand((S/pi+s.Rational(c, 2))/128)
chk('(2.68) = 17/128 - 3L/(64 pi)', s.simplify(a1(S)-s.Rational(17, 128)+3*L/(64*pi)) == 0)
S155 = s.expand(S-Y49+Y155); print('     with (2.155) instead of (2.49): a1 =', a1(S155))
chk('with (2.155) the L-independent part is already exactly 1/8', a1(S155).subs(L, 0) == s.Rational(1, 8))
Sw = s.expand(S+16*L-8*pi); print('     printed ledger + wall only: S =', Sw, '  a1 =', a1(Sw))
chk('adding only the wall gives 9/128 + 5L/(64 pi): residual L grows from -6 to +10', Sw == 8*pi+10*L)
print('disc normalisation (1.47): needed size of A')
# relative correction = (sum_{i<j} D2)/(C_D A^2);  C_D = 4 pi^3 tau2 (1.48);  M_1/M_0 = C1*16/(pi tau2) from (1.9),(1.10)
a = s.Symbol('a'); pair = 8/(4*pi**3*a**2)*pi/16
print('     a0 from first principles: A=2i/pi ->', s.simplify(pair.subs(a, 2*s.I/pi)), '; printed (1.47) 2sqrt2 i/pi ->', s.simplify(pair.subs(a, 2*s.sqrt(2)*s.I/pi)))
chk('A = 2i/pi reproduces (2.40), (1.47) as printed does not', s.simplify(pair.subs(a, 2*s.I/pi)) == -s.Rational(1, 32) and s.simplify(pair.subs(a, 2*s.sqrt(2)*s.I/pi)) == -s.Rational(1, 64))
mark = s.I*s.Symbol('S')/(4*pi**3*(2*s.I/pi))*pi/16
chk('one mark i g_c S -> S/(128 pi), no use of (2.39)', s.simplify(mark-s.Symbol('S')/(128*pi)) == 0)
# independent: N=4 value 3/256 against K_1 asymptotics 1+3/(8x), x=2 pi tau2
chk('C1(4)=3/256 <-> K_1 expansion', s.Rational(3, 256)*16/pi == s.Rational(3, 8)/(2*pi))
print('ledger columns')
rows = {'wall': (16*L-8*pi, 24*L-8*pi), 'aux': (2*L-pi, 3*L-pi), 'gauge': (2*L, 3*L-pi), 'position': (-20*L+4*pi, -30*L+10*pi),
        'dilaton': (12*pi, 8*pi), 'axion': (8*pi, 8*pi), 'pair': (pi, 0)}
for k in (0, 1): chk('column %d sums to 16 pi' % (k+1), s.expand(sum(r[k] for r in rows.values())) == 16*pi)
print('     transverse rows minus the thesis rows: gauge', s.expand(rows['gauge'][0]-Y49), ' position', s.expand(rows['position'][0]-pos), ' fermions', rows['dilaton'][0]+rows['axion'][0]-ferm, ' wall', rows['wall'][0])
print('profile integrals')
z, e = s.symbols('z e'); f = s.Rational(1, 2)+e*(z-1)**2/z**3
I = s.integrate(s.expand(20/z**4-4*f/z**3+2*(1/z-f)*s.diff(f, z)/z), (z, 1, s.oo))
chk('16 int = 272/3 - 4e/3 - 16e^2/105', s.expand(16*I-(s.Rational(272, 3)-4*e/3-16*e**2/105)) == 0)
chk('first + remap rows', Fr(256, 3)+Fr(16, 3) == Fr(272, 3) and Fr(128, 3)+Fr(20, 3) == Fr(148, 3))

print('(A.27) against (A.28) on the disc one-point function')
src = open(__file__.replace('b_sources.py', 'b_disc_ratio.py')).read().split('z, x, y, k, w, r0')[0]
ns = {}; exec(src, ns); corr = ns['corr']; I_ = s.I
c1, l, sp = s.symbols('c1 l sp')
def one(tail):       # <dc(i) c c~ (...)>, doubled, tilde at -i
    return tail
pre = [('xi', sp), ('c', c1), ('c', I_), ('c', -I_)]
fin = lambda ex: s.simplify(s.diff(ex, c1).subs(c1, I_))
mat = -fin(corr(pre+[('phi', I_, -1), ('psi', I_), ('phi', -I_, -1), ('psi', -I_)]))          # minus: psi~ -> -psi
g1 = s.simplify(s.diff(fin(corr(pre+[('phi', I_, -2), ('xi', l), ('eta', -I_)])), l).subs(l, I_))
g2 = s.simplify(s.diff(fin(corr(pre+[('phi', -I_, -2), ('xi', l), ('eta', I_)])), l).subs(l, -I_))
print('     per direction matter %s ; ghost terms %s, %s' % (mat, g1, g2))
chk('10 matter + both ghost terms (plus signs) = 8 matter', s.simplify(10*mat+g1+g2-8*mat) == 0)

print('component table of section 4 (finite-radius contours, long neck)')
from b_torus_engine import oneform
for u in (0.8, 1.9):
    r = 0.37+7j*np.pi; Bt, Bu = oneform(7., u, r, 2, 'parts', hline=3.5*np.pi)
    k = (np.pi/np.tan(u))/Bt[0]; T = k*Bt/np.pi*np.tan(u); U = k*Bu
    print('     u=%.1f  t*\'B_t / cot^2: %s   B_u: %s' % (u, np.round(T, 6).real, np.round(U, 6).real))
    chk('rows (0,1),(0,1),(4,1)', np.allclose(T, [1, 1, 1], atol=1e-6) and np.allclose(U, [0, 0, 4], atol=1e-6))
print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
