"""D390 CONTROLS-ROUTE: closed-leg number c from the W^2 disc, and what the protected rows then leave open.
Free-field Wick engine for the disc {NSNS wave, w, w+}, three picture-changer charts; exact row algebra; power count; countermodel."""
import itertools
import math
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 20
H = sp.Rational

# ------------------------------------------------------------------ 1. the disc {closed wave, w, w+} at h=0
# alpha'=2. w at 0, w+ at infinity, wave at z=e^{i th}, image v=1/z. D3 on z>0, D(-1) on z<0.
# Directions 0-3 ND (integer-moded fermions, zero modes = gamma/sqrt2), 4-9 DD.  p=(a,0,0,0), k=(i a) along 4, so Q=a' k_perp^2=-2a^2.
s0, s1 = np.eye(2), [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1.]).astype(complex)]
gam = [np.kron(np.array([[0, 1], [1, 0]]), np.eye(2)).astype(complex)] + [np.kron(np.array([[0, -1j], [1j, 0]]), s) for s in s1]
g5 = gam[0]@gam[1]@gam[2]@gam[3]
P = (np.eye(4) + g5)/2
assert abs(np.trace(P)-2) < 1e-12

def ferm(ops):
    """Spin-averaged <w+| psi..psi |w>; ops=[(direction, position)], outermost first. Roots: sqrt(z)=e^{i th/2}, sqrt(v)=e^{-i th/2}."""
    if not ops:
        return 1.
    def rec(rest, mats):
        if not rest:
            m = np.eye(4, dtype=complex)
            for q in mats:
                m = m@q
            return np.trace(P@m)/2
        (d, x), tail = rest[0], rest[1:]
        tot = 0
        if d < 4:                                            # leave as a zero mode
            tot += rec(tail, mats+[gam[d]/math.sqrt(2)/(x if x is not None else 1)])
        for j, (dd, xx) in enumerate(tail):
            if dd == d and x is not None:
                if d < 4:
                    c = 0 if xx is None else xx*xx/((x*x-xx*xx)*x*xx)    # nonzero modes only
                else:
                    c = 1/(x*x-xx*xx)
                # the zero modes already moved out stay to the left; pulling a pair out costs (-1)^j
                tot += (-1)**j*c*rec(tail[:j]+tail[j+1:], mats)
        return tot
    return rec(list(ops), [])
def dens(chart, M, Q, th):
    """Stripped density d(theta) for a polarisation e_MM (M transverse to the momentum). Positions are stored as square roots."""
    rz, rv = np.exp(.5j*th), np.exp(-.5j*th)
    z, v = rz*rz, rv*rv
    a = np.sqrt(complex(-Q/2))
    k = {0: a, 4: 1j*a}
    ref = lambda d: 1 if d < 4 else -1                       # right movers: N keeps the sign, D flips it
    E = math.sin(th/2)**(-Q)
    dX2 = -(z+v)/(2*rz*rv*(z-v)**2) if M < 4 else -1/(z-v)**2  # <dX dX>, chiral, a'/2=1; ND half-integer modes
    if chart == 'A':                                         # both changers on the wave, both w in picture -1
        out = (1j)**2*dX2*ref(M)
        for d, kd in k.items():
            for d2, kd2 in k.items():
                out += kd*ref(d2)*kd2*ref(M)*ferm([(d, rz), (M, rz), (d2, rv), (M, rv)])
        return out*E*z*v
    # one changer on w at 0, the other on one half of the wave. unraised half psi^M, raised half i dX + k.psi psi
    (u, r) = (rz, rv) if chart == 'B' else (rv, rz)
    zu, zr = u*u, r*r
    sg = 1 if chart == 'B' else -1                           # reorders psi^M and e^{-phi} past the raised half
    out = 0
    if M < 4:                                                # raised half dX^M contracts the twist field tau_M
        out += 1j*1j*(-.5)*r**(-3)*ref(M)*ferm([(M, u), (M, None)])
    for d, kd in k.items():
        kr = kd*ref(d) if chart == 'B' else kd
        tau = 1j*(a)*(1/rz+1/rv)                             # tau_0 against the exponentials
        out += ref(M)*kr*1j*tau*ferm([(M, u), (d, r), (M, r), (0, None)])
    return sg*out*E*z*v
def integral(chart, M, Q):
    """Finite part: D3 end converges for Q<-1; 1/delta^2 at the D(-1) end dropped (chart A only)."""
    x, w = np.polynomial.legendre.leggauss(60)
    def quad(f, lo, hi):
        t = .5*(hi-lo)*x+.5*(hi+lo)
        return .5*(hi-lo)*sum(wi*f(ti) for wi, ti in zip(w, t))
    th1 = np.pi-.02
    c2 = None
    if chart == 'A':
        c2 = dens('A', M, Q, np.pi-1e-3)*1e-6
        c2 = round(c2.real, 4)
    f = lambda t: dens(chart, M, Q, t) - (c2/(np.pi-t)**2 if c2 else 0)
    g = lambda u: f(u**2)*2*u                                # softens the D3 end
    tot = quad(g, 1e-9, 1) + quad(f, 1, 2) + quad(f, 2, np.pi-.2) + quad(f, np.pi-.2, np.pi-2e-3) + f(np.pi-2e-3)*2e-3
    return tot - (c2/np.pi if c2 else 0)
def HQ(Q):
    return float(mp.gamma((1-mp.mpf(Q))/2)/(mp.sqrt(mp.pi)*mp.gamma(1-mp.mpf(Q)/2)))

unit = .25                                                   # a'/8 with a'=2
signs = set()
for Q in (-2.6, -4.1):
    for M in (1, 3, 5, 9):
        want = math.pi*Q*HQ(Q)/2
        A, B, C = (integral(c, M, Q)/unit for c in 'ABC')
        sB, sC = np.sign(B.real*want), np.sign(C.real*want)  # overall sign of each chart, must not depend on Q or M
        signs.add((sB, sC))
        assert abs(A-want) < 2e-3*abs(want), (Q, M, A, want)
        assert abs(sB*B.real-want) < 2e-3*abs(want), (Q, M, B, want)
        assert abs(abs(B.imag)-1) < 2e-3 and abs(sB*B.imag+sC*C.imag) < 2e-3, (Q, M, B, C)
        assert abs(sC*C.real-want) < 2e-3*abs(want)
        signs.add(('imag', np.sign(sB*B.imag)))
assert len(signs) == 2, signs                                # one sign per chart, and one common sign of the leftover
# A wrong relative sign between the two terms of a chart would spoil the match, so the engine is over-tested by the 8 cases.
print("1 W^2 disc, real wave: every transverse direction gives pi Q H(Q)/2 in chart A;\n"
      "  charts B, C give the same plus +-i, independent of Q and of direction. No 1/Q: c=0 after the xi^1 exchange")

# size of the leftover +-i against the xi^1 exchange it must cancel, using factorisation only
g, R, yy = sp.symbols('g R y', positive=True)
JJw = -2*g/(16*sp.pi**3)*R**2                                # SWY quartic exp(-g R^2/16 pi^3) is all xi^1 exchange: (J_w J_w G)/2
JJ1 = 2*sp.pi/g                                              # xi^1 exchange between two marks: +4N when the pair is -4N, and the pair is -2 pi y in units D=y d/dy
cross2 = sp.simplify(JJw*JJ1)                                # (J_w J_1 G)^2 = (J_w J_w G)(J_1 J_1 G)
assert sp.simplify(cross2 + R**2/(4*sp.pi**2)) == 0          # so the exchange is +- i R/2 pi
leftover = (-2*sp.pi/g)*g*R/(8*sp.pi)*(8*sp.I)/(4*sp.pi)     # bare mark x  g R/(8 pi) x I/(4 pi),  I=8 directions x i
assert sp.simplify(sp.Abs(leftover) - R/(2*sp.pi)) == 0
t, r = sp.symbols('t r', positive=True)                      # t=sqrt g, R=4 pi^{3/2} r/t
bad = sp.simplify((t**2*R/(4*sp.pi**2)).subs(R, 4*sp.pi**H(3, 2)*r/t)/(t*r))
assert sp.simplify(bad-1/sp.sqrt(sp.pi)) == 0
print("  the +-i has exactly the size R/(2 pi) and the phase i of the xi^1 exchange; dropping it would fake |c| =", sp.N(bad, 5))

# ------------------------------------------------------------------ 2. row algebra
A, B, C, D, E, F, cB, cT, dF, r0, r1, pp, LL, e2 = sp.symbols('A B C D E F c_B c_T d_F rho0 rho1 p2v Lv e2')
p0, p1, p2 = A+2*B+F, A+3*B+2*C+2*D+2*E, B+2*C+4*E
y = lambda n: (p0+n*p1+n**2*p2)/(n+1)
L = F-2*D+2*E
assert sp.expand(3*(y(2)-2*y(1)+y(0))-L) == 0
# direct integral check of the moment formula: density r^2 e^{-r^2}, source z=j r x, x in (-1,1); J^{2n} coefficient
x = sp.symbols('x')
m = lambda n: sp.gamma(n+2)/sp.gamma(n+H(3, 2))
rad = lambda k: sp.gamma(H(k+1, 2))/2                        # int r^k e^{-r^2}
ang = lambda n: H(2, 2*n+1)
def row(name, n):                                            # coefficient of j^{2n} of int r^2 e^{-r^2} dr dx e^{j r x} f
    f = sp.factorial
    lead = rad(2+2*n)*ang(n)/f(2*n)
    val = {'A': lambda: rad(3+2*n)*ang(n)/f(2*n), 'B': lambda: rad(5+2*n)*ang(n)/f(2*n), 'F': lambda: rad(1+2*n)*ang(n)/f(2*n),
           'C': lambda: rad(3+2*n)*ang(n)/f(2*n-1) if n else 0, 'D': lambda: rad(1+2*n)*ang(n)/f(2*n-1) if n else 0,
           'E': lambda: rad(1+2*n)*ang(n-1)/f(2*n-2) if n else 0}[name]()
    return sp.simplify(val/lead/m(n))
for n in range(4):
    for s, nm in zip((A, B, C, D, E, F), 'ABCDEF'):
        assert sp.simplify(row(nm, n)-sp.diff(y(n), s)) == 0, (nm, n)
# legs: c_B bottom closed (theta^0), c_T top closed (theta^8), d_F top photon (theta^4). Each row in its two components.
ph0, ph1, ph1b, ph2 = y(0)+cB+cT, y(1)+cB+2*dF, y(1)+cT, y(2)+2*dF
ward = {cT: cB+2*dF}                                         # the two components of the SAME D^2RF^2 amplitude agree
assert sp.simplify((ph1-ph1b).subs(ward)) == 0
# identities, exact for arbitrary rho0, rho1:  3 ph2 = L + 6 rho1 - 3 rho0   and   3 ph2 = 2 p2 + 4 rho1 - rho0 - 2 c_B
assert sp.expand((3*ph2-(L+6*ph1b-3*ph0)).subs(ward)) == 0
assert sp.expand((3*ph2-(2*p2+4*ph1b-ph0-2*cB)).subs(ward)) == 0
controls = [ph0.subs(ward), ph1b.subs(ward), p2, L, cB]
unk = (A, B, C, D, E, F, cB, dF)
M = sp.Matrix([[sp.diff(q, u) for u in unk] for q in controls])
target = sp.Matrix([[sp.diff(ph2, u) for u in unk]])
def fixes(rows):
    S = M.extract(rows, range(len(unk)))
    return S.rank() == S.col_join(target).rank()
names = ['R2', 'D2RF2', 'p2', 'L', 'cB']
assert M.rank() == 4                                         # five controls, one relation: 2 p2 - 2 rho1 + 2 rho0 - 2 cB = L
assert sp.expand(2*p2-2*ph1b.subs(ward)+2*ph0.subs(ward)-2*cB-L) == 0
minimal = [s for k in range(1, 6) for s in itertools.combinations(range(5), k)
           if fixes(list(s)) and not any(fixes(list(u)) for j in range(1, k) for u in itertools.combinations(s, j))]
print("2 minimal sets of controls that force c_half=0 in the polynomial class:", [[names[i] for i in s] for s in minimal])
assert set(minimal) == {(0, 1, 3), (0, 1, 2, 4), (0, 2, 3, 4), (1, 2, 3, 4)}
assert all(fixes([i for i in range(5) if i != j]) for j in range(5))      # any one control may be dropped
# with the three worldsheet zeros (p2, L, c_B) the three rows share ONE number: R^2, D^2RF^2 and D^4F^4 have equal relative half-order / m_n
micro = sp.solve([p2, L, cB], [B, F, cB], dict=True)[0]
assert sp.simplify((ph2-ph0.subs(ward)).subs(micro)) == 0 and sp.simplify((ph2-ph1).subs(micro)) == 0
print("  p2=L=c_B=0 alone gives c_half/m_2 = rho_0 = rho_1: one protected row is then enough")
# L contains only the terms that are g^0 at fixed separation (one-loop cylinder); A, B, C (and r^2 h -> 3r) are absent
assert not (L.free_symbols & {A, B, C})

# ------------------------------------------------------------------ 3. what the protected equations say at fixed charge
h1, h2, lam, cc = sp.symbols('h1 h2 lambda c', positive=True)
f = sp.exp(-cc*yy)*(1+h1/sp.sqrt(yy)+h2/yy)
ode = sp.expand(sp.simplify((yy**2*(sp.diff(f, yy, 2)-cc**2*f)-lam*f)*sp.exp(cc*yy)))
ser = sp.expand(ode.subs(yy, 1/t**2))
assert sp.simplify(ser.coeff(t, -1)-cc*h1) == 0              # sqrt(y) term: c h1, so h1=0 for every eigenvalue
assert sp.simplify(ser.coeff(t, 0)-(2*cc*h2-lam)) == 0
assert sp.simplify((lam/(2*cc)).subs({lam: H(3, 4), cc: 2*sp.pi})-3/(16*sp.pi)) == 0
print("3 any eigenvalue equation: no 1/sqrt y; eigenvalue 3/4 gives 3/(16 pi y)")

# ------------------------------------------------------------------ 4. D^2R^2 and D^4RF^2 at their own half-order
# unreduced n=0 terms V = a1 r + b r^3 + c1 r^2 h + c2 r h^2 + c3 h, h|r ~ Gamma(3)/r.  The structure L=a'|k1+k2|_perp^2 comes from <h>.
a1, b, c1, c2, c3, al, be, be2, ga, JL = sp.symbols('a1 b c1 c2 c3 alpha beta beta2 gamma J_L')
def ev(ph, rp, n=0):                                         # <h^ph r^rp> in row n, units of m_n where natural
    return sp.gamma(3+ph)/2*sp.gamma(H(2*n+3+rp-ph, 2))/sp.gamma(n+H(3, 2))
V = [(a1, 0, 1), (b, 0, 3), (c1, 1, 2), (c2, 2, 1), (c3, 1, 0)]
R2 = sp.simplify(sum(u*ev(i, j) for u, i, j in V)/m(0))
LR = sp.simplify(sum(u*ev(i+1, j) for u, i, j in V))
assert sp.expand(R2-(a1+2*b+3*c1+12*c2+3*c3)) == 0 and sp.expand(LR-(3*a1+H(9, 2)*b+12*c1+120*c2+24*c3)) == 0
# field redefinitions must drop out: w->(1+alpha r)w, w->(1+beta h)w, chi->(1+gamma h)chi with the phase transported
for sub, ph in (({a1: 14*al, b: -4*al, c1: -2*al, c2: 0, c3: 0}, 0),
                ({a1: 0, b: 0, c1: -4*be, c2: -2*be, c3: 12*be}, 0),
                ({a1: 0, b: 0, c1: 0, c2: -2*ga, c3: 8*ga}, 2*ga*ev(2, 0))):
    assert sp.simplify(R2.subs(sub)) == 0 and sp.simplify(LR.subs(sub)+ph) == 0
# closed legs 2 c_B r, position map chi_phys=chi(1+beta2 h+gamma r), joined two-wave D(-1) disc J_L
Lrow = LR+2*cB*ev(1, 1)+2*be2*ev(2, 0)+2*ga*ev(1, 1)+JL
known = sp.Matrix([[sp.diff(q, u) for u in (a1, b, c1, c2, c3, cB, be2, ga, JL)] for q in (R2+2*cB, Lrow)])
assert known.rank() == 2
print("4 D2R2, |k1+k2|^2 part, next half-order: ", sp.expand(Lrow), "= 0")

# ------------------------------------------------------------------ 5. worldsheet power count  P = X - j/2 - d/4
# relative order of a connected piece replacing j leading W^2F discs is y^P; c_half needs P=-1/2.
hits = []
for X in range(1, -7, -1):
    for j in range(0, 9):
        for d2 in range(0, 25):                              # d in halves: w, chi = 2, mu, lambda = 3
            P_ = H(X)-H(j, 2)-H(d2, 8)
            if P_ == -H(1, 2):
                hits.append((X, j, H(d2, 2)))
assert max(j for X, j, d in hits) <= 3
assert all(H(X)-H(j, 2) != -H(1, 2) for X in range(1, -7, -1) for j in range(0, 20, 2))   # even j, no light legs: integer order
j3 = [q for q in hits if q[1] == 3]
assert j3 == [(1, 3, 0)]                                     # a disc with photons only: D3-only, no instanton boundary
assert [q for q in hits if q[1] == 2] == [(1, 2, 2)]         # W^2F^2, the E term
assert all((n_*(2*n_+1)*2*E/(n_+1)).subs(E, 1) != 0 for n_ in (1, 2)) and sp.diff(y(1), E) == 3   # and D^2RF^2 sees it
# LEDGER section 5: integrated W^2F^2 singlet ~ psi((1+s)/2)-psi(1/2) -> pi^2 s/4, one extra k.k
s = mp.mpf('1e-5')
assert abs((mp.digamma((1+s)/2)-mp.digamma(mp.mpf(1)/2))/s-mp.pi**2/4) < 1e-4
print("5 half-order photon pieces have j<=2; epsilon sqrt(g)(F.F)^2/g^2 would need Euler number 3/2")

# ------------------------------------------------------------------ 6. BPS input: the energy of the dissolved instanton is even
bb, Ten = sp.symbols('b T', positive=True)
M2 = sp.expand(((1-bb**2)*Ten+1)**2+(2*bb*Ten)**2)          # Maccaferri-Vosmera (4.20) squared, k=1, b=b', N->T large volume
bind = (1-bb**2)/(1+bb**2)                                   # M = T(1+b^2)+bind+O(1/T)
assert sp.simplify(sp.expand((Ten*(1+bb**2)+bind)**2-M2).coeff(Ten, 2)) == 0
assert sp.simplify(sp.expand(sp.expand((Ten*(1+bb**2)+bind)**2)-M2).coeff(Ten, 1).simplify()) == 0
gap = sp.simplify(1-bind)
assert sp.simplify(gap-2*bb**2/(1+bb**2)) == 0 and sp.simplify(gap-gap.subs(bb, -bb)) == 0
print("6 BPS gap 2b^2/(1+b^2): no |b|^3")

# ------------------------------------------------------------------ 7. countermodel outside the polynomial class
# density factor 1+sqrt(g) phi(r), phi smooth and supported in 0.3<r<3.9. Kill every control moment, keep n=2.
xs, ws = np.polynomial.legendre.leggauss(400)
rr, wr = 2.1+1.8*xs, 1.8*ws                                  # support 0.3<r<3.9
cent = np.linspace(.9, 3.3, 9)
def bump(r_, c_, w_=.6):
    u = (r_-c_)/w_
    out = np.zeros_like(r_)
    k_ = abs(u) < 1
    out[k_] = np.exp(-1/(1-u[k_]**2))
    return out
basis = np.array([bump(rr, c_) for c_ in cent])
mom = lambda n, q: (basis*rr**(2+2*n+q)*np.exp(-rr**2)*wr).sum(1)/(math.gamma(n+1.5)/2)
# rows: R^2, D^2RF^2; D^2R^2 (phase <1/r>_0, closed slope <r>_0); D^4RF^2 (<1/r>_1, <r>_1, joined photons <r>_0)
K = np.array([mom(0, 0), mom(1, 0), mom(0, -1), mom(0, 1), mom(1, -1), mom(1, 1)])
T2 = mom(2, 0)
sol = np.linalg.lstsq(np.vstack([K, T2]), np.array([0]*6+[1.]), rcond=None)[0]
assert np.max(abs(K@sol)) < 1e-9 and abs(T2@sol-1) < 1e-9
phi = sol@basis
# fixed separation: r0=r/sqrt(a) > .3/sqrt(a), so the weight is below exp(-.3 h/sqrt a); large flux: saddle r=J/2 outside the support
print("7 smooth phi passes all six protected moments, separated and flux tests, and gives c_half=1 (max|phi| = %.1f)" % np.max(abs(phi)))
m2 = 16/(5*sp.sqrt(sp.pi))
print("c_half = m2 [2 p2 + 4 rho1 - rho0 - 2 c_B]/3 = m2 [L + 6 rho1 - 3 rho0]/3,  m2 =", sp.N(m2, 6))
print("all checks passed")
