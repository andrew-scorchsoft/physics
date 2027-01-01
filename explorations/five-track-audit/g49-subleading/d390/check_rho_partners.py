"""Checks for RHO-PARTNERS.md. One process, about 20 s. Needs numpy, sympy, mpmath."""
from fractions import Fraction as Fr
from itertools import product
import numpy as np, sympy as sp, mpmath as mp

# ---------------------------------------------------------------- 1. normalisation of x3
R, C, rho, xi, K, lw, lb, h = sp.symbols('R C rho xi K l_w l_wb h', positive=True)
S4 = R**2/(16*C)
act = lambda S, c: sp.diff(S, R)*2*R*c                   # w -> w(1+c): R -> R(1+2c)
assert sp.simplify(act(S4, rho*R/C) - rho*R**3/(4*C**2)) == 0
Scl = -C*xi**2/4 + xi*R/4
xcl = sp.solve(sp.diff(Scl, xi), xi)[0]
assert xcl == R/(2*C) and sp.simplify(Scl.subs(xi, xcl) - S4) == 0
# Off-shell test fixes sign: marked cubic with radii a_i^h_i has h-slope (l_w+l_wb)/2 * S3,
# and must equal (weight)*S3 + x.d(h R) with x = c*w, S3 = K xi R.
cw = sp.symbols('c_w')
sol = sp.solve(sp.Eq(h*(lw+lb)/2*K*xi*R, act(h*R, cw)), cw)[0]
assert sp.simplify(sol - K*xi*(lw+lb)/4) == 0
assert sp.simplify(sol.subs({K: sp.Rational(1, 4), xi: xcl, lb: lw}) - lw*R/(16*C)) == 0
print('1  x3=(rho/C)R w, Delta_6=rho R^3/4C^2, rho=+l*/16 (sign from off-shell weight h)')

# ---------------------------------------------------------------- 2. SWY plumbing: radii at the faces
al = sp.symbols('alpha', positive=True); w, z, v = sp.symbols('w z v')
f1, f2, f3 = 2*w/(2*al+w), (2*al+w)/(2*al-w), (w-2*al)/(2*w)
assert sp.diff(f1, w).subs(w, 0) == 1/al and sp.limit(1/(f3*w), w, 0) == -1/al
# marked two-BCC disk: zeta=u/alpha at its inner leg, 1/zeta=-v/alpha at its outer leg; plumbing w3*u=-1
u = sp.solve(1/(u_:=sp.symbols('u_')/al)+v/al, sp.symbols('u_'))[0]
inv_z = -(-1/u)/al                                       # 1/z=-w3/alpha near the w puncture
assert sp.simplify(inv_z+v/al**3) == 0                   # own-leg radius alpha^-3, against alpha^-1
print('2  face radii: own leg alpha^-3, other legs alpha^-1; shift -2 l0, l0=log(alpha)')

# ---------------------------------------------------------------- 3. curvature-weighted stub on the cubic fibre
ALPHA = 2.5; L0 = np.log(ALPHA)
def legs(z):
    return (np.abs(2*ALPHA*z/(2-z)), np.abs(2*ALPHA*(z-1)/(z+1)), np.abs(2*ALPHA/(1-2*z)))
def dlegs(z):                                            # |d log w_i/dz|
    return (np.abs(2/(z*(2-z))), np.abs(2/((z-1)*(z+1))), np.abs(2/(1-2*z)))
def step(x, a, b):                                       # 1 below a, 0 above b, smooth
    y = np.clip((x-a)/(b-a), 1e-3, 1-1e-3)
    return 1/(1+np.exp(np.clip(1/(1-y)-1/y, -700, 700)))
def dens(z, eps, b):                                     # log metric density on the UHP
    ph = np.abs((z*z-z+1)/(z*z*(z-1)**2)); ps = np.abs(z*(z-1))**(-4/3)
    s0 = .25*np.log(ph**2+(eps*ps)**2); W = legs(z); D = dlegs(z)
    s = s0.copy()
    for Wi, Di in zip(W, D):
        bi = step(Wi, .45, b); s += bi*(np.log(Di)-s0)
    return s
def zof(q):                                              # unit disk -> UHP, cube roots -> 0,1,oo
    om = np.exp(2j*np.pi/3); k = (om-om**2)/(om-1)       # q=1->0, om->1, om^2->oo
    return k*(q-1)/(q-om**2)
t_ = (np.arange(900)+.5)/900; r_ = t_; th = 2*np.pi*(np.arange(1800)+.5)/1800
rr, tt = np.meshgrid(r_, th, indexing='ij'); q0 = rr*np.exp(1j*tt)
assert (zof(np.array([0.])).imag > 0).all()
def fibre(eps, b, tfun):
    e = 2e-4
    def s(q):
        zz = zof(q); om2 = np.exp(4j*np.pi/3); om = np.exp(2j*np.pi/3); k = (om-om2)/(om-1)
        return dens(zz, eps, b)+np.log(np.abs(k*(1-om2)/(q-om2)**2))
    lap = (s(q0+e)+s(q0-e)+s(q0+1j*e)+s(q0-1j*e)-4*s(q0))/e**2
    W = legs(zof(q0)); keep = np.min(W, axis=0) > .42    # inside the collars the metric is flat
    nu = np.where(keep, lap, 0)*rr/(2*np.pi)*(1/900)*(2*np.pi/1800)
    return nu.sum(), [float((nu*t).sum()) for t in tfun(W)]
compact = lambda a, b: lambda W: [step(x, a, b) for x in W]
def shared(W):
    s = [step(x, .42, .95) for x in W]; return [x+(1-sum(s))/3 for x in s]
def nd_only(W):                                          # centre value shared by w and wbar, none on xi
    s = [step(x, .42, .95) for x in W]; g = (1-sum(s))/2; return [s[0]+g, s[1], s[2]+g]
secs = {'A equal share at the centre': (.25, .9, shared), 'B shared by the two ND legs': (.25, .9, nd_only),
        'C ramp inside flat collar': (.25, .9, compact(.405, .45))}
rhos = {}
for name, (eps, b, tf) in secs.items():
    tot, T = fibre(eps, b, tf)
    assert abs(tot-.5) < 4e-3, tot                       # relative weight n/2-1 = 1/2
    assert abs(T[0]-T[2]) < 4e-3                         # w and wbar alike
    T = [T[0], T[2]]; rhos[name] = -L0/4*np.mean(T)
    print('3  %-30s weight %.4f  <t>=%.4f  rho=%+.5f' % (name, tot, np.mean(T)/tot, rhos[name]))
assert abs(rhos['C ramp inside flat collar']) < 1e-9
assert abs(rhos['A equal share at the centre']+L0/24) < .004 and abs(rhos['B shared by the two ND legs']+L0/16) < .004

# ---------------------------------------------------------------- 4. strip lemma
Ld, S0, dS, hh = sp.symbols('Lambda S0 dS h', positive=True); a1, m1, T = sp.symbols('a1 m1 T', positive=True)
Om = a1+sp.exp(-m1*T)                                    # retained constant plus any massive level
eff = lambda S: sp.integrate(Om, (T, 0, S))+sp.integrate(Om-a1, (T, S, sp.oo))
assert sp.simplify(eff(S0+dS)-eff(S0)-a1*dS) == 0        # only the retained residue survives
# order h: a mark (weight h/2 per length) on loops shorter than 2 l0 equals the Jacobian of w->w(1+h l0/2)
l0 = sp.symbols('l0', positive=True)
short = 2*sp.integrate(hh/2*sp.exp(-hh*T), (T, 0, 2*l0))
assert sp.simplify(sp.series(short, hh, 0, 2).removeO()-4*(hh*l0/2)) == 0
print('4  strip lemma: seam residue times cut shift; order-h short loop = 4*(h l0/2)')

# ---------------------------------------------------------------- 5. actual annulus with the xi^1 operator, spin sums
mp.mp.dps = 20
def omega(L, s, x0=mp.mpf('.77')):
    q = mp.exp(-mp.mpf(L)/2); th_ = lambda n, z, d=0: mp.jtheta(n, mp.pi*z, q, d)*mp.pi**d
    t1p = th_(1, 0, 1); eta = (t1p/(2*mp.pi))**(mp.mpf(1)/3); E = lambda z: th_(1, z)/t1p
    lg = lambda n, z: th_(n, z, 1)/th_(n, z)
    def H(a):
        def F(t):                                        # X_2=-(1/4)(2 d_eta + d_phi + d_b); xi zero mode at x0
            r1, r2 = s+2*t, s+t; n = x0-2*r1+2*r2; d1 = 2*r2-r1; d2 = x0-r1+2*r2
            P = th_(a, n)/(th_(a, d1)*th_(a, d2))*E(x0)/(E(x0-r1)*E(-r1))
            P *= lg(a, n)-lg(a, d1)-lg(1, x0)-lg(1, -r1)
            dG = th_(1, r2, 2)/th_(1, r2)-lg(1, r2)**2
            return P*E(r2)**4*dG
        return -mp.diff(F, 0)/4
    N = 1/(eta**6*th_(4, 0)**2)/(2*mp.pi)
    return N*th_(3, 0)**3*th_(2, 0)**2*H(3), N*th_(2, 0)**3*th_(3, 0)**2*H(2)
for s in (mp.mpf('.13'), mp.mpf('.2')+.9j):              # long strip: closed forms, and xi zero-mode independence
    a, b = omega(44, s); c, d = omega(44, s, mp.mpf('.41'))
    assert abs(a-mp.cot(mp.pi*s)) < 1e-5 and abs(b-2/mp.sin(2*mp.pi*s)) < 1e-5
    assert abs(a-c) < 1e-10 and abs(b-d) < 1e-10
def seam(L, f, n=16):                                    # X_0 on the ND seam
    v_ = [omega(L, mp.mpf(k)/n+1j*f*L/(2*mp.pi)) for k in range(n)]
    return [sum(x[i] for x in v_)/n for i in (0, 1)]
for L in (20, 10, 6, 4):
    ns, r = seam(L, .35); ns2, r2 = seam(L, .65)
    assert abs(r) < 1e-12 and abs(r2) < 1e-12            # Ramond strip: zero at every level
    assert abs(ns+ns2) < 1e-3*abs(ns)
    if L >= 10: assert abs(ns+1j*(1+8*mp.exp(-L/2))) < .003
    print('5  L=%2d  NS seam %s   R seam %s' % (L, mp.nstr(ns, 9), mp.nstr(abs(r), 2)))

# ---------------------------------------------------------------- 6. rows and target values
n, a = sp.symbols('n a', positive=True)
def av(m, k):                                            # <R^m h^k>, as check_dilaton_marks.py
    s = sp.Rational(m-k, 2)
    return sp.gamma(n+sp.Rational(3, 2)+s)/sp.gamma(n+sp.Rational(3, 2))*a**(-s)*sp.gamma(3+k)/2
red = lambda e: sp.simplify(sp.gammasimp(e))
# canonical (D') mark, exponent convention, x3=(rho/C)R w, 1/C=16a, unit rho
P = {'sextic -rho R^3/4C^2': -64*a**2*av(3, 0), 'h R term': -32*a*av(2, 1), 'eight Yukawa w legs': 128*a*av(1, 0),
     'photon disks': 16*a*2*2*n/2*av(1, 0)*1, 'w annulus (Jacobian)': 96*a*av(1, 0), 'mu annulus and mu legs': 0*a}
# photon row: 2n factors z, each gains 2(rho/C)R
P['photon disks'] = 2*n*32*a*av(1, 0)
unit = sp.sqrt(a)*sp.gamma(n+2)/sp.gamma(n+sp.Rational(3, 2))
tab = {k: red(e/unit) for k, e in P.items()}
assert sp.simplify(sum(tab.values())) == 0
A_, B_, C_ = 96-96+128, -64, 32                          # D309 class, units rho; D=E=F=0
quot = A_+(n+2)*B_+2*n*C_
assert sp.expand(quot) == 0 and (A_, B_, C_) == (32*4, 32*-2, 32*1)
p0, p1, p2 = A_+2*B_, A_+3*B_+2*C_, B_+2*C_
assert (p0, p1, p2) == (0, 0, 0)
for k, e in tab.items():
    print('6  %-24s' % k, [sp.simplify(sp.sympify(e).subs(n, j)) for j in range(5)])
# target row, physical D mark = minus the canonical mark; E=-(16/5pi) Delta L
val = {k: sp.simplify(sp.Rational(16, 5)/sp.pi*sp.sympify(e).subs(n, 2)) for k, e in tab.items()}
assert val['w annulus (Jacobian)'] == sp.Rational(1536, 5)/sp.pi and sum(val.values()) == 0
for name, rv in rhos.items():
    print('6  E pieces, section', name[0], {k.split()[0]: round(float(e*rv), 3)+0. for k, e in val.items()})
# interior constant k: -S_D contains k g_B R; <g_B R>=64 pi/5 /sqrt(y); E=-4 pi r
assert sp.Rational(64, 5)*sp.pi*(-4*sp.pi) == -sp.Rational(256, 5)*sp.pi**2
assert sp.simplify(-sp.Rational(16, 5)/sp.pi*16*sp.pi**3 + sp.Rational(256, 5)*sp.pi**2) == 0

# ---------------------------------------------------------------- 7. protected rows against a universal constant
k, c, s1, s2, j = sp.symbols('k c s1 s2 j')
assert sp.solve([k+2*c, k+c], [k, c]) == {k: 0, c: 0}    # with the affine closed-leg allowance (2c,c,0)
y = lambda nn: (s1+s2*nn+j*nn**2)/(nn+1)
assert sp.simplify(y(2).subs(sp.solve([y(0), y(1)], [s1, s2])) - sp.Rational(2, 3)*j) == 0
print('7  rows 0,1 remove a universal annulus constant; what they leave is 2 p2/3')

# ---------------------------------------------------------------- 8. frame lifts on the six-BCC disk
chords = [(i, m) for i in range(6) for m in range(i+2, 6) if (i, m) != (0, 5)]
cross = lambda x, y: x[0] < y[0] < x[1] < y[1] or y[0] < x[0] < y[1] < x[1]
count = 0
for mask in range(1 << len(chords)):
    ed = [c_ for i, c_ in enumerate(chords) if mask >> i & 1]
    if any(cross(x, y) for x in ed for y in ed): continue
    V = len(ed)+1; count += 1
    ext = [0, 1]*3                                       # w end 0, wbar end 1
    for ori in product((0, 1), repeat=min(len(ed), 3)):  # strip: weights (o,1-o) at its two ends
        assert V-sum(o+(1-o) for o in ori)-sum(ext) == -2
    assert Fr(V)-len(ed)*2*Fr(1, 2)-6*Fr(1, 2) == -2     # averaged lift
assert count == 45                                       # all dissections of the hexagon
# exchange of the two ends sends turning m+1/2 to -(m+1/2): no integral fixed point, average is 0
assert all(-(Fr(2*m_+1, 2)) != Fr(2*m_+1, 2) for m_ in range(-5, 5))
assert {m_ % 2 for m_ in range(-5, 5)} == {0, 1}          # H^1(Z2, Z sign) = Z / 2Z
print('8  all 45 hexagon dissections: index -2 for every strip orientation and for the average')
print('all checks passed')
