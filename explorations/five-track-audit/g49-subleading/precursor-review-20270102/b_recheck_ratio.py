"""Recheck of section 3, 'A second derivation of the ratio'.  Own code; imports nothing.
Free fields are written out species by species and the reordering signs are put in by hand.
 (a) NS massless density and auxiliary loop from disc correlators, one rule for both loops:
     weight e^S, S = (1/2) psi.K.psi + (1/2) psi.N.psi, so loop = -(1/2) K^-1 N.
 (b) what integration by parts keeps and drops, edge by edge.
 (c) the density cannot see a t-independent F_u du: the second representative is the counterexample.
 (d) the L0=0 Ramond part of the two-form with the changer on the neck is zero.
Nonzero exit on failure."""
import sympy as s, mpmath as m, sys
bad = []
def chk(n, c):
    print('  [%s] %s' % ('ok' if c else 'FAIL', n)); bad.append(n) if not c else None
b, u, L, al, TM = s.symbols('b u L alpha T_M', positive=True); I = s.I
ccc = lambda x, y, z: (x-y)*(x-z)*(y-z)
x, y, z = s.symbols('x y z')
print('(a) two loops from the disc')
# U = c dc e^{-2phi} dxi and A = c e^{-phi} psi are both Grassmann odd, so the fields are both even.
# QU = 2 eta c for the term -gamma^2 b (gamma = eta e^phi).  Here derive it: b eta deta e^{2phi}(w) on U(0).
# b(w) c dc(0) -> +dc/w - c/w^2 ; eta deta(w) dxi(0) -> eta/w^2*(-deta..) ; leading pole 2 eta c /w after w^4.
K_U = 2*(-x**2)*(-1/x**2)                                    # <c dc(x) c(0)> <dxi(x) eta(0)>
# A with weight h: Q(cV) = -h c dc V ; <c(x) c dc(0)> = -x^2 ; <e^-phi psi(x) e^-phi psi(0)> = -1/x^2
K_A_over_h = -(-x**2)*(-1/x**2)
chk('<U|Q|U> = 2, <A|Q|A> = -h', K_U == 2 and K_A_over_h == -1)
# Both are primaries of weight 0 as h->0, so K does not depend on x.  Propagators -1/K: U: -1/2 ; A: +1/h = int_0^1 dq/q q^h
z1, z2, z3, z4 = -b, b, I, -I
v1p, v2p = -2*b/(1+b**2), 2*b/(1+b**2)                       # v'(-b), v'(b) of the (2.113) vector field, v = 1 there
# check v from (2.86): w1=0 at z=-beta, moving frame; f' parts are second order
B, Z, f = s.symbols('B Z f'); ff = s.Function('f')(B)
for sg, vp in ((1, v1p), (-1, v2p)):
    w = (Z+sg*B)/((1-sg*B*Z)-sg*L*ff*(Z+sg*B)); vel = s.simplify(s.diff(w, B)/s.diff(w, Z))*sg
    chk('puncture vector field at %+d beta' % -sg, s.simplify(vel.subs(Z, -sg*B)-1) == 0 and
        s.simplify(s.diff(vel, Z).subs(Z, -sg*B)-vp.subs(b, B)) == 0)
# vertex V^(0) at (i,-i): c j c j and (gamma psi)(gamma psi), equal coefficients (N=1 algebra, GG ~ 2T/z), <jj> = 1/z^2
bcA = -(ccc(z2, z3, z4)+ccc(z1, z3, z4))                     # -res_{-b} + res_{b} of b on c c c c
N_A = s.factor(bcA*(-1)/(z1-z2)**2/(z3-z4)**2)
d = lambda e, v, a: s.diff(e, v).subs(v, a)
c1dc2 = ccc(x, y, z); t_dc1_cdc2 = d(d(c1dc2, z, y), x, z1).subs(y, z2)
t_c1_cdc2 = d(c1dc2, z, y).subs(y, z2).subs(x, z1)
t_cdc1_dc2 = d(d(c1dc2, y, x).subs(x, z1), z, z2); t_cdc1_c2 = d(c1dc2, y, x).subs(x, z1).subs(z, z2)
bcU = -(t_dc1_cdc2-v1p*t_c1_cdc2)+(t_cdc1_dc2-v2p*t_cdc1_c2)
g = lambda a, c: -1/(a-c)**2                                 # <dxi(a) eta(c)>
sup = g(z2, z3)*g(z1, z4)-g(z1, z3)*g(z2, z4)
phi = ((z1-z3)*(z1-z4)*(z2-z3)*(z2-z4))**2/(z1-z2)**4/(z3-z4)
N_U = s.factor(s.simplify(bcU*(-1)*sup*phi/(z3-z4)))
print('   N_A per state =', N_A, '   N_U =', N_U)
tou = lambda e: s.simplify((e*(1+b**2)/2).subs(b, s.tan(u/2)))
loopU = s.Rational(1, 2)*(-s.Rational(1, 2))*tou(N_U)        # du
loopA = s.Rational(1, 2)*8*(+1)*2*tou(N_A)                   # dq/q = 2 dT (positive measures) ; 10 matter - 2 ghost
def const(e):
    v = [complex(s.N(e.subs(u, r))) for r in (.4, 1.1, 2.5)]; return v[0], max(abs(v[0]-w) for w in v) < 1e-12
cU, ok1 = const(loopU/s.cot(u)**2); cA, ok2 = const(loopA*s.sin(u)**2)
print('   loops: auxiliary %s cot^2u du ; NS massless %s csc^2u dT du' % (cU, cA))
chk('pure cot^2 and csc^2', ok1 and ok2)
chk('NS : auxiliary = -8 csc^2 dT du : -cot^2 du, same sign, factor 8', abs(cA/cU-8) < 1e-12)
# normalised so that auxiliary = -1: NS density -8, Ramond (Jacobi, same kernel for all spins) +8.
v = s.symbols('v', positive=True)                            # v = nome^(1/2)
N = 6
th3 = 1+2*sum(v**(n*n) for n in range(1, N)); th4 = 1+2*sum((-1)**n*v**(n*n) for n in range(1, N))
et = s.prod([(1-v**(2*n)) for n in range(1, N)])
ser = s.series((th3**4-th4**4)/et**12, v, 0, 3).removeO()
chk('massless part of P3-P4 is 16 = ground P2, no tachyon', s.expand(ser).coeff(v, 1) == 16 and s.expand(ser).coeff(v, 0) == 0)
HV = -cA/cU*(-1)
chk('H_V(Ramond, raw) = +8 csc^2', abs(HV-8) < 1e-12)

print('(b) integral of H_V over t>t_*, u0<u<pi-u0, cut at T=T_M')
T = s.log(al*L*s.sin(u)); u0 = m.mpf
def pieces(LL, a, TMv):
    uu = 2*m.atan(1/(2*m.mpf(LL))); Ts = lambda w: m.log(a*LL*m.sin(w))
    pts = [uu, 3*uu, .1, .5, m.pi/2, m.pi-.5, m.pi-.1, m.pi-3*uu, m.pi-uu]
    full = m.quad(lambda w: 8*m.csc(w)**2*(TMv-Ts(w)), pts)
    kept = -8*m.quad(lambda w: m.cot(w)**2, pts)
    edges = 16*m.cot(uu)*(TMv-Ts(uu))
    return full, kept, edges
full, kept, edges = pieces(50, m.mpf(10)**4, m.mpf(40))
print('   full %s = kept -8J %s + side edges %s' % tuple(m.nstr(q, 12) for q in (full, kept, edges)))
chk('full = -8J + 16 cot(u0)(T_M - T_*(u0))', abs(full-kept-edges) < 1e-12*abs(full))
chk('the dropped side-edge term is larger than the one kept', abs(edges) > abs(kept))

print('(c) blindness to a t-independent F_u')
c0 = s.symbols('c0'); Ft, Fu = 8*s.cot(u), c0
chk('dF unchanged by F_u = const', s.diff(s.diff(Ft, u), c0) == 0 and s.diff(Fu, TM) == 0)
J = s.symbols('J'); fin = lambda e: e.subs(J, 2*L-s.pi)
print('   the same argument for the second representative would give 12J -> %s, but the wall is 12J+4 pi -> %s'
      % (s.expand(fin(12*J)), s.expand(fin(12*J)+4*s.pi)))
chk('it misses 4 pi there', s.expand(fin(12*J)+4*s.pi-24*L+8*s.pi) == 0)

print('(d) ground Ramond level with one changer on the neck')
Ftraw = -8*s.cot(u)                                           # raw dT component of the vertical one-form, section 4
chk('d_u(-8 cot u) = 8 csc^2 u = H_V, hence H_p = 0 at L0=0', s.simplify(s.diff(Ftraw, u)-8/s.sin(u)**2) == 0)
# the same from the states: L0=0, b0=0 states of picture -3/2 are beta_0^n on c e^{-3phi/2} S (ghost number 1-n),
# of picture -1/2 gamma_0^n on c e^{-phi/2} S (ghost number 1+n).  X_0 keeps ghost number, so only n=0 -> n=0,
# and there the three terms of X(w) scale as w^p with p below; none has a w^0 term, so X_0 = 0 on them.
h = s.Rational
p_matter = h(3, 2)-h(1, 2)                                   # e^phi e^{-3phi/2}: +3/2 ; psi S: -1/2 ; dX regular, no momentum
p_cdxi, p_b = 1, 3-1                                         # c(w)c(0) ~ w ; e^{2phi}e^{-3phi/2} ~ w^3, b c ~ 1/w
chk('X_0 kills c e^{-3phi/2} S at zero momentum', min(p_matter, p_cdxi, p_b) > 0)
print('FAIL: %s' % bad if bad else 'PASS'); sys.exit(1 if bad else 0)
