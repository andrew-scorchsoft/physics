"""D390 DILATON-MARKS: exact and numerical checks. One process, a few seconds."""
import mpmath as mp
import sympy as sp

mp.mp.dps = 25
Q = sp.Rational
half = Q(1, 2)

# 1. Leading ledger: weights under D=y d/dy at fixed M, alpha' ~ y^(1/2).
CD, AP = Q(1), half                           # C_D=pi^3 y ; alpha'
gs = 2*AP - 1                                 # SWY (A.35): g_s=16 pi^(5/2) alpha'^2/y
assert gs == 0 and CD == -gs + 2*AP           # (A.32) at p=-1
assert gs - AP == -half                       # (A.33) at p=3: g_o^2=16 pi alpha'/y
assert (gs - AP)/2 + AP/2 == 0                # g_o sqrt(alpha') k has weight zero
prefactor = -2*AP - Q(7, 2)                   # (2.26): alpha'^-2 y^-7/2
sources = 4*gs/2 + 2*AP                       # (3.7),(3.8): g_s^(1/2) each, alpha' per V_-
assert prefactor + sources + Q(7, 2) == 0     # <aR^2>=7/2 in the n=2 row; matches (3.16)
print("1 leading explicit weight zero")

# 2. Measure from the marked annulus: vertex part = -(zero-mode loop of marked kinetics).
def loop(wB, wG, wF, nB=10, nG=1, nF=16):     # K_B=C_D h, K_g=C_D h, K_F=C_D g, g~h^(1/2)
    return -Q(nB, 2)*wB + nG*wG + Q(nF, 2)*wF
hw = -half                                    # h=(dx)^2/(4 pi^2 alpha') at fixed Einstein dx
assert loop(CD, CD, CD) == 4                  # non-canonical fields: vertex part -4 = D log C_D^-4
assert loop(hw, hw, hw/2) == 0                # h part cancels; canonical fields: vertex part 0
h = sp.symbols('h', positive=True)            # (2.3) needs g^2=4h; printed 4h^2 leaves h^4
assert sp.simplify(Q(1, 256)*h**-4*(2*sp.sqrt(h))**8) == 1
assert sp.simplify(Q(1, 256)*h**-4*(2*h)**8) == h**4
can = 10*(half*CD - AP/2) - 16*(half*CD - AP/4) - half*CD   # canonical -> x_E, theta_E, gauge angle
raw = -5*AP - Q(7, 2) + 16*AP/4               # (2.13) with theta_E, x_E
assert can == raw == -4
assert -2*hw + 4*hw/2 == 0                    # mixed sector: w (4 real), mu (4 pairs)
print("2 measure weight -4 from the marked annulus, mixed measure weight 0")

# 3. Flux lemma: int d^2p <:dX dbarX:>/alpha' = (2 pi chi - pi n)/8 for n mixed legs.
def flux(chi, n):
    return (2*mp.pi*chi - mp.pi*n)/8
def Dmark(chi, n, screen=8):                  # D: -delta S = (1/2 pi alpha') int sum_8 <dX dbarX>
    return screen*flux(chi, n)/(2*mp.pi)
for chi, n, e in [(1, 0, -1), (1, 2, 0), (1, 4, 1), (1, 6, 2), (0, 0, 0), (0, 2, 1)]:
    assert abs(Dmark(chi, n) + e) < 1e-20     # empty D(-1) disk +1 = D log C_D; rest -e
    assert abs(Dmark(chi, n, 10) - Dmark(chi, n)*mp.mpf(5)/4) < 1e-20   # trace 5/4, ghost -1/4
assert abs((-6*mp.pi + 4*mp.pi)/16/mp.pi + mp.mpf(1)/8) < 1e-20         # photon: 6 DD + 4 N legs
for p in range(-1, 9, 2):                     # Dp disk: -(tr R_p+2)/8=(3-p)/4, the DBI weight
    assert Q(-((p+1)-(9-p)+2), 8) == Q(3-p, 4) == 1 - (p+1)*AP/2

# 3a. local coincident functions at a leg: right kernels, and radial flux r dg/dr = 1 for both
r, th = sp.symbols('r theta', positive=True)
lap = lambda g: sp.diff(r*sp.diff(g, r), r)/r + sp.diff(g, th, 2)/r**2
gND, gDD = sp.log(4*r) - sp.log(sp.tan(th/2)), sp.log(2*r*sp.sin(th))
for g, k in [(gND, sp.cos(th)), (gDD, -1)]:
    f = sp.lambdify((r, th), lap(g) - k/(r*sp.sin(th))**2, 'mpmath')
    assert all(abs(f(mp.mpf(u), mp.mpf(v))) < 1e-18 for u, v in [(.3, .7), (1.9, 2.4), (.8, 1.1)])
    assert sp.simplify(r*sp.diff(g, r)) == 1

# 3b. m=2 independently: rectangle a x b, N vertical sides, D horizontal, periods 2a, 2ib.
def S(z, a, b):
    return mp.fsum((mp.pi/(2*a))**2/mp.sin(mp.pi*(z+2j*b*k)/(2*a))**2 for k in range(-14, 15))
for a, b in [(1, 1), (1, '1.7'), ('1.3', '0.8')]:
    a, b = mp.mpf(a), mp.mpf(b)
    e2 = mp.re((mp.pi/(2*a))**2*(mp.mpf(1)/3 + 2*mp.fsum(
        1/mp.sin(mp.pi*2j*b*k/(2*a))**2 for k in range(1, 15))))
    et1 = 2*a*e2                              # zeta(z+2a)-zeta(z)
    et2 = 1j*(b*et1 - mp.pi)/a                # Legendre
    C = mp.re(-1j*et2/b)                      # from "both D sides at the same point"
    fp = lambda f, L, s: 2*mp.quad(lambda x: f(x) - s/(4*x*x), [mp.mpf('1e-7'), L/4, L/2]) - s/L
    num = (b*fp(lambda x: mp.re(S(2*x, a, b)) - e2, a, 1)
           + a*fp(lambda x: mp.re(S(2j*x, a, b)) - e2, b, -1) + C*a*b)/2
    assert abs(num - flux(1, 4)) < 1e-5, (a, b, num, flux(1, 4))
print("3 flux lemma: weights -e; direct m=2 integration gives -pi/4 at three moduli")

# 4. displaced classical part: (1/2 pi alpha')(1/4)|grad X_cl|^2 per dr/r = h/2
L_, al = sp.symbols('L alpha', positive=True)
assert sp.simplify(L_**2/(4*sp.pi)/(2*sp.pi*al) - half*L_**2/(4*sp.pi**2*al)) == 0

# 5. Rows: X=aR^2 ~ Gamma(n+3/2), Z=hR ~ Gamma(3), independent.
n, a, z, zR = sp.symbols('n a z z_R', positive=True)
def av(m, k):                                 # <R^m h^k>
    s = Q(m - k, 2)
    return sp.gamma(n+Q(3, 2)+s)/sp.gamma(n+Q(3, 2))*a**(-s)*sp.gamma(3+k)/sp.gamma(3)
red = lambda e: sp.simplify(sp.gammasimp(e))
parts = {'kinetic': z/2*av(1, 2), 'quartic': a*z*av(2, 1), 'sources': -z*n*av(0, 1),
         'Yukawa w': -2*z*av(0, 1), 'w annulus': -z*av(0, 1),
         'mu legs': -2*zR*av(0, 1), 'mu annulus': 2*zR*av(0, 1)}
vals = {k: red(v/av(-1, 0)) for k, v in parts.items()}
print("5 collar terms in units <1/R>:", vals)
assert sp.simplify(sum(vals.values())) == 0
l0 = sp.symbols('l0')                         # Z_h=exp(-2 h l0), z=-2 l0; per leg h l0/2
assert sp.expand(-(-2*l0)/4*h - h*l0/2) == 0
assert sp.expand(2*half*h*2*l0 + (-2*l0)*h) == 0   # short loop L<2 l0 supplies div V=-z h
for m in range(-1, 4):                        # faithful marks on g^j R^m h^k have mean -1/2
    for k in range(0, 4):
        j = half - Q(k - m, 2)
        if j < 0 or j != int(j):
            continue
        m0 = a*av(m+2, k) + half*av(m+1, k+1) - (n+3)*av(m, k)
        assert red((m0 + (-j - half*k)*av(m, k))/av(m, k) + half) == 0

# 6. Target normalisation, n=2, a=1/(16 pi^3 y)
y = sp.symbols('y', positive=True)
at2 = lambda e: sp.simplify(e.subs(n, 2).subs(a, 1/(16*sp.pi**3*y)))
assert sp.simplify(at2(av(1, 0)) - Q(64, 5)*sp.pi*sp.sqrt(y)) == 0
assert sp.simplify(at2(av(-1, 0)) - 4/(15*sp.pi**2)/sp.sqrt(y)) == 0
assert sp.simplify(sp.sqrt(1/(16*sp.pi**3))*sp.gamma(4)/sp.gamma(Q(7, 2)) - 4/(5*sp.pi**2)) == 0
R, j2, CS, ep = sp.symbols('R j2 C_S epsilon')
ex = -(-R/4 + ep**2*j2/2)**2/CS               # exponent -J^2/C_S
assert sp.simplify(sp.diff(ex, ep, 2).subs(ep, 0) - R*j2/(2*CS)) == 0

# 7. Coordinator/D391 algebra: E=-4 pi r-2 pi c+C, and what closes it
c, rr, CC = sp.symbols('c r_h C')
f = 1 + c/sp.sqrt(y)
D = lambda g: y*sp.diff(g, y)
t = -2*sp.pi*y
E = sp.expand(2*t*(rr/sp.sqrt(y) - D(f)) + CC*sp.sqrt(y) - (D(D(f)) - D(f)))
Ec = sp.limit(E/sp.sqrt(y), y, sp.oo)
assert sp.simplify(Ec - (-4*sp.pi*rr - 2*sp.pi*c + CC)) == 0
assert sp.solve(Ec + 2*sp.pi*c, CC) == [4*sp.pi*rr]          # D379 alone: c drops out
assert sp.simplify(Ec.subs(rr, -c/2) - CC) == 0              # with r=-c/2: E=C, c=-C/(2 pi)
Cval = Q(64, 5)*sp.pi*j2/(2*CS)
assert sp.simplify(-Cval/(2*sp.pi) + Q(16, 5)*j2/CS) == 0
print("6,7 normalisation and E=-4 pi r-2 pi c+C confirmed")

# 8. one-mark angular finite parts on the two-leg disk vanish direction by direction
s = sp.symbols('s')
for k, prim in [(1/sp.sin(s)**2, -sp.cot(s)), (sp.cos(s)/sp.sin(s)**2, -1/sp.sin(s))]:
    assert sp.simplify(sp.diff(prim, s) - k) == 0
    assert sp.series(prim, s, 0, 2).removeO().coeff(s, 0) == 0
    assert sp.simplify(abs(prim.subs(s, sp.pi - s)) - abs(prim)) == 0   # same at the other end
# 9. a hard picture changer supplies d_zG(p,z0)*G(p,z1); no finite flux round it, bulk or boundary
rho, ph, c0, c1, c2 = sp.symbols('rho phi c0 c1 c2', positive=True)
bulk = (sp.exp(-sp.I*ph)/rho)*(c0 + c1*rho*sp.exp(sp.I*ph) + c2*rho*sp.exp(-sp.I*ph))
assert sp.simplify(sp.integrate(sp.expand(rho*sp.diff(bulk, rho)), (ph, 0, 2*sp.pi))) == 0
bdN, bdD = sp.cos(ph)/rho*(c0 + c1*rho*sp.cos(ph)), sp.sin(ph)/rho*c1*rho*sp.sin(ph)
for g in (bdN, bdD):
    assert sp.simplify(sp.integrate(sp.expand(rho*sp.diff(g, rho)), (ph, 0, sp.pi))) == 0
print("8 two-leg disk: each direction's finite part is zero\nall checks passed")
