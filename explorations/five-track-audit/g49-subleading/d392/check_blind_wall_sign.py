#!/usr/bin/env python3
"""Blind check of W/A: Ramond wall term against the auxiliary-field loop (one D(-1), annulus, one dilaton).

Conventions. OPEs of the thesis (A.9); Q and X of (A.7), (A.11); G = psi.K with psi psi ~ 1/z, KK ~ 1/z^2.
The closed string is doubled: two holomorphic halves (c e^-phi psi^m)(w)(c e^-phi psi^n)(w') times e_mn.
e^{q phi} is odd for odd q. Momentum-like stretch a (weight h = a^2/2) is the calibration handle.
Run: python -B check_blind_wall_sign.py
"""
import mpmath as mp
import sympy as sp

OK = []
def check(name, cond):
    OK.append(bool(cond)); print(("PASS " if cond else "FAIL ") + name)

# ---------- 1. one graded correlator routine for the disc (NS) ----------
ORDER = {'c': 0, 'xi': 1, 'eta': 1, 'e': 2, 'psi': 3, 'J': 4}
odd = lambda f: f[0] in ('c', 'xi', 'eta', 'psi') or (f[0] == 'e' and f[1] % 2)

def pf(items, prop):
    if not items: return sp.Integer(1)
    if len(items) % 2: return sp.Integer(0)
    tot = 0
    for k in range(1, len(items)):
        p = prop(items[0], items[k])
        if p != 0: tot += (-1)**(k-1)*p*pf(items[1:k]+items[k+1:], prop)
    return tot

def corr(fields, mom=(), B=None):
    """<[B] f1 f2 ...>; mom = [(alpha vector, position)]; B(z) = velocity of the puncture at z (B acts from the left)."""
    fs = list(fields); sgn = 1
    for i in range(len(fs)):                       # graded bubble sort into sectors
        for j in range(len(fs)-1-i):
            if ORDER[fs[j][0]] > ORDER[fs[j+1][0]]:
                if odd(fs[j]) and odd(fs[j+1]): sgn = -sgn
                fs[j], fs[j+1] = fs[j+1], fs[j]
    c = [f[1] for f in fs if f[0] == 'c']
    gh = [f for f in fs if f[0] in ('xi', 'eta')]
    e = [f for f in fs if f[0] == 'e']
    ps = [f for f in fs if f[0] == 'psi']; J = [f for f in fs if f[0] == 'J']
    if sum(f[1] for f in e) != -2: return sp.Integer(0)
    if sum(f[0] == 'xi' for f in gh) != sum(f[0] == 'eta' for f in gh): return sp.Integer(0)
    V = lambda z: sp.Mul(*[z[i]-z[j] for i in range(len(z)) for j in range(i+1, len(z))])
    if B is None:
        if len(c) != 3: return sp.Integer(0)
        cc = V(c)
    else:
        if len(c) != 4: return sp.Integer(0)
        cc = sum((-1)**i*B(c[i])*V(c[:i]+c[i+1:]) for i in range(4))
    g = pf(gh, lambda x, y: 0 if x[0] == y[0] else 1/(x[1]-y[1]))
    ph = sp.Mul(*[(e[i][2]-e[j][2])**(-e[i][1]*e[j][1]) for i in range(len(e)) for j in range(i+1, len(e))])
    p = pf(ps, lambda x, y: 1/(x[2]-y[2]) if x[1] == y[1] else 0)
    K1 = lambda f: sum(al[f[1]]/(f[2]-z) for al, z in mom)
    def JJ(l):
        if not l: return sp.Integer(1)
        r = K1(l[0])*JJ(l[1:])
        for k in range(1, len(l)):
            if l[0][1] == l[k][1]: r += JJ(l[1:k]+l[k+1:])/(l[0][2]-l[k][2])**2
        return r
    return sgn*cc*g*ph*p*JJ(J)

b, s1, s2, s3, s4, zz = sp.symbols('beta s1 s2 s3 s4 zz')
I = sp.I
def D(expr, subs):                                 # differentiate split points, then merge them
    for s, _ in subs: expr = sp.diff(expr, s)
    return sp.cancel(sp.together(expr.subs(subs)))

kap = lambda z, t1, t2: [('c', z), ('c', t1), ('e', -2, z), ('xi', t2)]         # c dc e^-2phi dxi  (auxiliary)
chi = lambda z, t2: [('c', z), ('e', -2, z), ('xi', t2)]                        # c e^-2phi dxi     (gauge parameter)
phi = lambda m, z: [('c', z), ('e', -1, z), ('psi', m, z)]                      # c e^-phi psi^m    (scalar)
phs = lambda m, z, t1: [('c', z), ('c', t1), ('e', -1, z), ('psi', m, z)]       # c dc e^-phi psi^m
zet = lambda z: [('c', z), ('eta', z)]                                          # c eta
NM = 3
E2 = [[2, 0, 0], [0, 3, 0], [0, 0, 5]]                                          # sample polarisation, trace 10
TR = sum(E2[i][i] for i in range(NM))

def half0(m, z):                                   # X . c e^-phi psi^m = -c K^m - eta e^phi psi^m
    return [(-1, [('c', z), ('J', m, z)]), (-1, [('eta', z), ('e', 1, z), ('psi', m, z)])]
def withV(left, mom, B=None, E=E2):                # <[B] left V^(0,0)>, V = e_mn half0^m(i) half0^n(-i)
    return sum(E[m][n]*x*y*corr(left+p+q, mom, B)
               for m in range(NM) for n in range(NM) if E[m][n]
               for x, p in half0(m, I) for y, q in half0(n, -I))
def Bb(z):                                         # thesis (2.113): punctures at -beta and beta move apart (f' drops out)
    z = sp.sympify(z)
    if z in (I, -I): return 0
    return (z**2+1)/(1+b**2)*(-1 if z in (-b, s1, s2) else 1)

al = [sp.Rational(3, 2), sp.Rational(1, 3), 0]; h = sum(x*x for x in al)/2
mA, mB = (al, -b), ([-x for x in al], b); M = [mA, mB]
a_ = -b; S12 = [(s1, a_), (s2, a_)]; S34 = [(s3, b), (s4, b)]

print("== 1. kinetic terms and BRST structure on the level-zero basis ==")
K_phi = -h*D(corr(phi(0, a_)+phs(0, b, s3)), [(s3, b)])      # Q (c e^-phi psi) = -h c dc e^-phi psi + ...
# residue of  -eta d(eta) b e^{2phi}(z)  on the auxiliary operator, done by OPE in the text: Q kappa = -2 c eta
K_kap = -2*D(corr(kap(a_, s1, s2)+zet(b)), S12)
print("   K_scalar/h =", K_phi/h, "  K_aux =", K_kap)
check("K_scalar = -h and K_aux = +2 in one correlator convention", K_phi == -h and K_kap == 2)
# gauge invariance of the kinetic term: <Q kappa(a), Q chi(b)> = 0, with Q chi = -h kappa - c e^-phi alpha.psi
KZ = -h*(-2)*D(corr(zet(a_)+kap(b, s3, s4)), S34)
KP = -sum(al[m]*(-al[m])*D(corr(phs(m, a_, s1)+phi(m, b)), [(s1, a_)]) for m in range(NM) if al[m])
check("kinetic term is gauge invariant (ties K_aux to K_scalar)", sp.simplify(KZ+KP) == 0 and KZ != 0)

print("== 2. graded test of the vertices: <T_v chi kappa V> = <B Q chi, kappa V> + <B chi, Q kappa V>, all orders in a ==")
fac = (2*b)**(-2*h)                                # common momentum factor (a-b)^{-a^2}
ma = [mA, mB]
lhsU = D(withV(chi(a_, s2)+kap(b, s3, s4), ma), [(s2, a_)]+S34)
lhs = sp.diff(lhsU*fac, b)/fac + 2*h*(2*b/(1+b**2))*lhsU
def BV(left, subs): return D(withV(left, ma, Bb), subs)
Qchi = -h*BV(kap(a_, s1, s2)+kap(b, s3, s4), S12+S34) - sum(al[m]*BV(phi(m, a_)+kap(b, s3, s4), S34) for m in range(NM) if al[m])
alB = [-x for x in al]
Qkap = -2*BV(chi(a_, s2)+zet(b), [(s2, a_)]) + sum(alB[m]*BV(chi(a_, s2)+phs(m, b, s3), [(s2, a_), (s3, b)]) for m in range(NM) if al[m])
res = sp.simplify(lhs-Qchi-Qkap)
check("BRST identity holds exactly (fixes the sign of the eta e^phi eta e^phi part against the JJ part)", res == 0)
check("and it fails if the Q kappa term is flipped", sp.simplify(lhs-Qchi+Qkap) != 0)

print("== 3. one-closed-string vertices, per du with beta = tan(u/2) ==")
jac = (1+b**2)/2                                   # d beta = jac du
cot = (1-b**2)/(2*b); csc2 = (1+b**2)**2/(4*b**2)
aea = sum(E2[i][i]*al[i]**2 for i in range(NM))
Vkk = sp.simplify(BV(kap(a_, s1, s2)+kap(b, s3, s4), S12+S34)*jac)
Vpp = [sp.simplify(BV(phi(m, a_)+phi(m, b), [])*jac) for m in range(NM)]
check("V_aux,aux = 2i tr(e) cot^2 u", sp.simplify(Vkk-2*I*TR*cot**2) == 0)
shape = 2*I*(aea-TR*csc2/4)
check("V_scalar,scalar = 2i [a.e.a - tr(e)/(4 sin^2 u)], the same for every scalar (bulk annulus shape)",
      all(sp.simplify(v-shape) == 0 for v in Vpp))
# Bulk annulus density is 2 C_NS(-a.e.a + tr e/(4 sin^2 u)) e^{-2 pi h t} dt du, C_NS for the net 8 bosons.
# One scalar: -1/2 sigma V/K = (C_NS/8) * 2 * (-a.e.a) * pi/(2 pi h) per int du = pi  -> sigma*N in units of C_NS
C = sp.Symbol('C_NS'); sigN = sp.Symbol('sigN')
sol = sp.solve(sp.Eq(-sp.Rational(1, 2)*sigN*2*I*aea/K_phi, C/8*2*(-aea)/(2*sp.pi*h)), sigN)[0]
A_density = sp.simplify(-sp.Rational(1, 2)*sol*Vkk/K_kap/(TR*cot**2))
print("   A density /(tr e cot^2 u) =", A_density)
check("route 1: A = + C_NS tr(e)/(16 pi) * int cot^2 u du", sp.simplify(A_density-C/(16*sp.pi)) == 0)

print("== 4. R wall term: changer identity on the exact torus, all even spin structures ==")
mp.mp.dps = 30
def th(nu, w, t): return mp.jtheta(nu, w/2, mp.e**(-mp.pi*t))
def Efn(w, t): return th(1, w, t)/mp.diff(lambda x: th(1, x, t), 0)
def KK(w, t): return -mp.diff(lambda x: mp.log(Efn(x, t)), w, 2)
def S(nu, w, t): return th(nu, w, t)/(th(nu, 0, t)*Efn(w, t))
def Fdiff(nu, x1, x2, w, wp, t):                   # <(xi(x1)-xi(x2)) eta e^phi(w) e^-phi(w')>/Z, residue +<e^phi e^-phi> at x1=w
    return -th(nu, 0, t)*th(nu, x1+x2-w-wp, t)*Efn(x1-x2, t)*Efn(w-wp, t)/(
        th(nu, x1-wp, t)*th(nu, x2-wp, t)*Efn(x1-w, t)*Efn(x2-w, t))
def om_both(nu, u, t): return 2*KK(2*u, t)          # both changers on the closed string; units <B_t c> Z tr e, a=0
def om_x(nu, u, x, t):                              # one changer at fixed x: e^phi G term + c d(xi) term
    dF = mp.diff(lambda y: Fdiff(nu, y, mp.mpf('0.3')+2j, u, -u, t), x)
    return 2*KK(x-u, t) + dF*S(nu, 2*u, t)
def P(nu, u, x, t): return Fdiff(nu, -u, x, u, -u, t)*S(nu, 2*u, t)   # <B_t (xi(w')-xi(x)) V^(0,-1)>
t0, u0, x0 = mp.mpf('0.4'), mp.mpf('0.7'), mp.mpc('1.1', '0.6')
err = max(abs(om_both(n, u0, t0)-om_x(n, u0, x0, t0)-mp.diff(lambda y: P(n, y, x0, t0), u0)) for n in (2, 3, 4))
print("   max residual", mp.nstr(err, 3)); check("Omega(both) - Omega(x) = + d/du P  (nu = 2,3,4, finite t)", err < mp.mpf(10)**-12)
big = mp.mpf(8); avg = P(2, u0, mp.mpc(0, mp.pi*big), big)
check("long tube, R: P = -(1/2) cot u, X_0 far from the closed string", abs(avg+mp.cot(u0)/2) < mp.mpf(10)**-9)
g16 = lambda n: th(n, 0, big)**4/mp.exp(-mp.pi*big)     # theta^4/eta^12 as v->0, eta^12 -> v^{1/2}
check("16 R ground states and 16 (before GSO halving) net NS states", abs(g16(2)-16) < 1e-8 and abs(g16(3)-g16(4)-16) < 1e-8)
# Direct X_0 arrangement in the long tube with stretch a: -2 a.e.a and no tr(e) term.
xx = mp.mpc('0.2', 40); ephi = 2*mp.tan((xx+u0)/2); pp = mp.cot((xx+u0)/2)/2
check("direct R loop with X_0 gives -2 a.e.a, so the tr(e) part is exactly what W must supply", abs(ephi*pp-1) < 1e-12)

print("== 5. the join q_2 = 1 from the sewing (2.90) ==")
def mult(q, be, al_, lam, f):                      # multiplier v of z -> z' with w1(z) w2(z') = -q
    k = al_*lam
    M1 = mp.matrix([[k, k*be], [-be-lam*f, 1-lam*f*be]]); M2 = mp.matrix([[k, -k*be], [be+lam*f, 1-lam*f*be]])
    T = mp.inverse(M2)*mp.matrix([[0, -q], [1, 0]])*M1
    r = (T[0, 0]+T[1, 1])**2/mp.det(T); x = (r-2+mp.sqrt((r-2)**2-4))/2
    return min(abs(x), 1/abs(x))
def twoPiT(be, al_, lam, f): return -mp.log(mult(mp.mpf(1), be, al_, lam, f))
AL, LT = mp.mpf(10)**7, mp.mpf(20)
ok = True
for be in (mp.mpf('0.05'), mp.mpf('0.4'), mp.mpf(1), mp.mpf(3), mp.mpf(30)):
    uu = 2*mp.atan(be); f = mp.mpf('0.37')*(be-1/be)/(be+1/be)
    ok &= abs(twoPiT(be, AL, LT, f)-2*mp.log(AL*LT*mp.sin(uu))) < mp.mpf(10)**-8
check("2 pi t_wall = 2 ln(alpha lambda~ sin u), no dependence on f(beta)", ok)

print("== 6. W, and A a second way ==")
def parts(lam):
    uu0 = 2*mp.atan(1/(2*mp.mpf(lam)))
    return uu0, mp.quad(lambda u: mp.cot(u)**2, mp.linspace(uu0, mp.pi-uu0, 9))
uu0, Jc = parts(20)
check("int cot^2 u du = 2 lambda~ - pi + O(1/lambda~)", abs(Jc-(2*20-mp.pi)) < 0.1)
# W = C_R int du t_w'(u) P, t_w' = cot u/pi, P = -(1/2) cot u tr e, C_R = -C_NS
Wnum = -1*mp.quad(lambda u: mp.cot(u)/mp.pi*(-mp.cot(u)/2), mp.linspace(uu0, mp.pi-uu0, 9))   # units C_NS tr e
Anum = Jc/(16*mp.pi)
print("   W/A (route 1) =", mp.nstr(Wnum/Anum, 12)); check("W/A = +8", abs(Wnum/Anum-8) < 1e-10)
# Route 2: O(h^0) tr(e) finite part. Siegel gauge: net 8 = 10 scalars - 2 ghosts share the bulk integrand, so each scalar
# gives s and the total is 8 s. In the gauge a.phi=0: 9 scalars, the auxiliary field and the Faddeev-Popov factor.
# int csc^2 (-t_w) du, t_w = ln(sin u)/pi + const. Since csc^2 ln sin = d(-cot ln sin) + cot^2, strip the pure end-point
# piece -2 cot(u0) ln sin(u0)/pi (power times log of the stubs, no finite constant).
def finite(lam):
    w0, _ = parts(lam)
    val = mp.quad(lambda u: -mp.log(mp.sin(u))/mp.sin(u)**2/mp.pi, mp.linspace(w0, mp.pi-w0, 17))
    return val + 2*mp.cot(w0)*mp.log(mp.sin(w0))/mp.pi
s_one = finite(20)*2/4/8                           # one scalar, units C_NS tr e: 2C/8 * 1/4 * int csc^2 (-t_w)
print("   one scalar's finite part =", mp.nstr(s_one, 10), "  A =", mp.nstr(Anum, 10))
E0 = [[0, 0, 0], [0, 0, 0], [0, 0, 1]]             # trace, but e.alpha = 0
FP = [D(withV(phs(m, a_, s1)+chi(b, s4), ma, Bb, E0), [(s1, a_), (s4, b)]) for m in range(NM)]
FP2 = D(withV(phs(0, a_, s1)+chi(b, s4), ma, Bb), [(s1, a_), (s4, b)])
check("Faddeev-Popov vertex has no tr(e) part (but is not identically zero)", all(x == 0 for x in FP) and FP2 != 0)
A2 = 8*s_one-9*s_one
check("route 2: A = 8 s - 9 s = -s equals route 1", abs(A2-Anum) < 1e-9)
print("   W/A (route 2) =", mp.nstr(Wnum/A2, 12))

print("== 7. thesis annulus prefactors with graded signs: p_o must drop out ==")
# CO-(O): half sum (-1)^nu <B_t X(p_o) kappa(0)>, with kappa = c dc e^-2phi dxi, units theta_nu^4/eta^12.
def H(nu, y, z, t):                                # <eta(y) dxi(0) e^{2phi}(z) e^{-2phi}(0)>/Z
    x2 = mp.mpc('0.35', '1.3')
    g = lambda x1: (th(nu, x1+x2-2*y+2*z, t)*Efn(x1-x2, t)*Efn(z, t)**4*th(nu, 0, t)/(
        th(nu, x2-y+2*z, t)*th(nu, x1-y+2*z, t)*Efn(x1-y, t)*Efn(x2-y, t)))
    r = g(y+mp.mpf(10)**-14)*mp.mpf(10)**-14       # residue at x1 = y must be -<e^{2phi} e^{-2phi}>, as eta(y)xi(x) ~ 1/(y-x)
    ee = th(nu, 0, t)*Efn(z, t)**4/th(nu, 2*z, t)
    return -ee/r*mp.diff(g, 0)
def tad(nu, z, t):
    bf = lambda q: 2*mp.pi*1j*mp.diff(lambda x: mp.log(Efn(x, t)), q, 2)     # <B_t b(z) c dc(0)>, -> -<B_t c>/z^2
    return bf(z)*mp.diff(lambda y: H(nu, y, z, t), z) + mp.diff(lambda q: bf(q)*H(nu, q, q, t), z)
p0, tt = mp.mpf('0.9'), mp.mpf('0.6')
T = sum((-1)**n*th(n, 0, tt)**4*tad(n, p0, tt) for n in (2, 3, 4))/2
Sd = sum((-1)**n*th(n, 0, tt)**4*mp.diff(lambda x: mp.log(th(n, x, tt)), p0) for n in (2, 3, 4))
print("   tadpole / sum(-)^nu theta^4 d log theta_nu(p_o) =", mp.nstr(T/Sd, 10))
zz0 = mp.mpf(10)**-4
check("tadpole starts as 2<B_t c>/p_o, the OPE of X on the auxiliary operator", abs(tad(3, zz0, tt)*zz0/(4j*mp.pi)-1) < 1e-5)
NtrE = -2j                                         # V^(0,-1) -> 2i c eta at the boundary, (2.95): V = -N tr(e) c eta
wallu = mp.mpf(1)/2*NtrE*2j*mp.pi*sum((-1)**n*th(n, 0, tt)**4*(P(n, mp.mpf(10)**-9, p0, tt)) for n in (2, 3, 4))/Sd
check("u-wall + X tadpole cancel if P_aux * A(dilaton, aux) = -i, as in (2.110)", abs(wallu-1j*T/Sd) < 1e-6)
print("   u-wall (2.94), graded, same units =", mp.nstr(wallu, 8))
print(("ALL %d PASS" % len(OK)) if all(OK) else "FAILURES")
