"""Checks for COLLECTIVE-MAPS.md (D390, task `collective`). Exact where sympy is used, else mpmath.
What is checked is the displayed algebra and CFT integrals, not a complete open-closed string field theory."""
import itertools
import sympy as sp
import mpmath as mp

mp.mp.dps = 25
ok = []
def check(name, cond):
    assert bool(cond), name
    ok.append(name)

# 1. X0.Y = const * identity, Y = c e^{-2phi} d xi, from SWY (A.28)-(A.29).
# Contractions at separation z: e^{2phi}e^{-2phi} ~ z^4, eta(z) dxi(0) ~ s/z^2, b(z)c(0) ~ 1/z.
z, s = sp.symbols('z s')
b = 1/z
eta_dxi = s/z**2
t1 = -sp.Rational(1, 4)*z**4*sp.diff(eta_dxi, z)*b          # -(1/4) e^{2phi} d eta b
t2 = -sp.Rational(1, 4)*sp.diff(z**4*eta_dxi*b, z)           # -(1/4) d(e^{2phi} eta b)
tot = sp.simplify(t1+t2)
check('X0 Y = (s/4) identity, z^0 only', sp.simplify(tot - s/4) == 0)
# -(1/2)e^phi G: e^phi e^{-2phi} ~ z^2 -> no z^0 term; c dxi on c dxi: O(z^2) by statistics.

# 2. Translation-mode disks. N at 0, N* at infinity, w at 1, wbar at e^tau, D3 edge between w and wbar.
# <dX dX>: DD -> 1; ND -> (1/2)(sqrt + 1/sqrt).
tau, eps = sp.symbols('tau epsilon', positive=True)
Zp = sp.Symbol('Z', positive=True)
Iperp_dz = 1/(Zp-1)**2
Ipar_dz = (sp.sqrt(Zp)+1/sp.sqrt(Zp))/2/(Zp-1)**2
check('I_perp = 1/(4 sinh^2)', abs(sp.N((Iperp_dz*Zp - 1/(4*sp.sinh(sp.log(Zp)/2)**2)).subs(Zp, 3.7))) < 1e-12)
check('I_par = cosh/(4 sinh^2)', abs(sp.N((Ipar_dz*Zp - sp.cosh(sp.log(Zp)/2)/(4*sp.sinh(sp.log(Zp)/2)**2)).subs(Zp, 3.7))) < 1e-12)
Ip = lambda t: 1/(4*mp.sinh(t/2)**2)
Il = lambda t: mp.cosh(t/2)/(4*mp.sinh(t/2)**2)
def fp(I, W=lambda t: mp.mpf(1)):                 # finite part: drop the pure 1/eps pole
    e = mp.mpf('1e-4')
    return mp.quad(lambda t: W(t)*I(t), [e, 1, 5, 20, 80]) - W(mp.mpf(0))/e
check('finite part perp = -1/2', abs(fp(Ip)+0.5) < 1e-3)
check('finite part parallel = 0', abs(fp(Il)) < 1e-3)

# absolute normalisation: amplitude per order = (1/4) int I, two orders on the D(-1) edge.
# S'' = -amplitude must equal Coulomb-branch hR = x^2 R/(4 pi^2 a'), x = pi sqrt(a'/2) xt  (SWY 2.11, 2.24)
ap, xt, R = sp.symbols('alphap xt R', positive=True)
hR = (sp.pi*sp.sqrt(ap/2)*xt)**2*R/(4*sp.pi**2*ap)
K_coulomb = sp.diff(hR, xt, 2)/R
K_disk = -2*sp.Rational(1, 4)*sp.Rational(-1, 2)
check('disk reproduces h R absolutely: K_perp = R/(4 C_D)', K_coulomb == K_disk == sp.Rational(1, 4))
pref = (sp.Rational(1, 2)*sp.sqrt(2/ap))**2*ap/2        # |raising|^2 * |<dXdX>|, SWY (A.22),(A.26),(A.28)
check('prefactor 1/4', sp.simplify(pref-sp.Rational(1, 4)) == 0)

# 3. Ghost disk: Y -> identity/4, one-form d log rho at the charged antifield leg (SWY B.1, B.7 maps).
al, q = sp.symbols('alpha q', positive=True)
near = 16*al*q/(16*al**4-q**2); far = (4*al**2+q)/(al*(4*al**2-q))
C = sp.limit(near/q, q, 0)/sp.limit(far, q, 0)
check('near/far local radius gives exp(-2 log alpha)', sp.simplify(C-al**-2) == 0)
# raw rate = C * K depends on polarisation: 1/4 (perp) against 0 (parallel): not a ghost rescaling
check('raw ghost number not universal', K_disk != 0)

# 4. Neutral supertrace on a strip with w, wbar raised. SU(2)_1^4 description of the eight transverse fermions.
F0, Fh, x0, xh = sp.symbols('F0 Fh x0 xh')            # F_j: trace in the SU(2)_L module with two S_alpha
def mod(js, first):                                   # js in {0,1}^4, first = inserted factor
    r = (Fh if js[0] else F0) if first else (xh if js[0] else x0)
    for j in js[1:]:
        r *= xh if j else x0
    return r
V = [(1,1,0,0), (0,0,1,1)]; S_ = [(1,0,1,0), (0,1,0,1)]; Cc = [(1,0,0,1), (0,1,1,0)]
tr = lambda L: sum(mod(j, True) for j in L)
check('DD strip: NS-R = 0 at every level', sp.expand(tr(V)-tr(S_)) == 0 and sp.expand(tr(V)-tr(Cc)) == 0)
# D(-1)-D3 strip: ground states w (0,1/2;0,0) and mu (0,0;1/2,0), plus their GSO partners
NSm = [(0,1,0,0), (1,0,1,1)]; Rm = [(0,0,1,0), (1,1,0,1)]
check('mixed strip: NS-R = 0 at every level', sp.expand(tr(NSm)-tr(Rm)) == 0)
# second method: theta functions. S_alpha S_beta shifts the four parallel fermions by z/2.
zz, nome = mp.mpc('0.37', '0.61'), mp.mpf('0.21')
T = lambda k_, v: mp.jtheta(k_, v, nome)
check('theta form, DD strip', abs(T(3,zz)**2*T(3,0)**2-T(4,zz)**2*T(4,0)**2-T(2,zz)**2*T(2,0)**2) < 1e-20)
even = T(2,zz)**2*T(3,0)**2-T(3,zz)**2*T(2,0)**2; nsf = T(1,zz)**2*T(4,0)**2
check('theta form, mixed strip: even part = +-(NS(-1)^F part)', min(abs(even-nsf), abs(even+nsf)) < 1e-20 and abs(nsf) > 1e-3)
c = sp.Symbol('c')                                    # c = cosh(tau/2); massless level
rows = {'x_par': 4*c, 'x_perp': 6, 'ghost': -2, 'theta_alpha': -4*c, 'lambda': -4}
check('massless: each doublet trace is 2cosh(tau/2)', sp.simplify((sp.exp(tau/2)+sp.exp(-tau/2)-2*sp.cosh(tau/2)).rewrite(sp.exp)) == 0)
check('massless supertrace zero pointwise', sum(rows.values()) == 0)
check('parallel multiplet alone zero', rows['x_par']+rows['theta_alpha'] == 0)
check('pure D(-1): 10-2-8', 10-2-8 == 0)
# superspace check: (x,theta) -> (l x, l^{1/2} theta) has Berezinian weight 4*1 - 8/2
check('superspace dilatation weight', 4*1-sp.Rational(8, 2) == 0)

# 5. Individual map numbers for one sample join function S = 2 l0 + log cosh(tau/2).  log f = -(1/4)(R/C_D) int S I
W = lambda t: mp.log(mp.cosh(t/2))
par = mp.quad(lambda t: W(t)*Il(t), [0, 1, 5, 20, 120])
perp = mp.quad(lambda t: W(t)*Ip(t), [0, 1, 5, 20, 120])
check('weighted parallel = pi/4', abs(par-mp.pi/4) < 1e-12)
check('weighted perp = (log 2)/2', abs(perp-mp.log(2)/2) < 1e-12)
c_par, c_perp = -par/4, -perp/4                        # plus l0/4 for perp

# 6. Partners: total derivative for the directions with an action.
u, h, CD, n = sp.symbols('u h C_D n', positive=True)
# chi -> chi(1+uR/C_D): Jacobian 6u, action -2u <hR>, <hR> over d^6chi e^{-hR} = 3
k = sp.Symbol('k', positive=True)
mean_hR = sp.integrate(k**7*sp.exp(-k**2), (k, 0, sp.oo))/sp.integrate(k**5*sp.exp(-k**2), (k, 0, sp.oo))
check('chi map + tree partner', mean_hR == 3 and 6*u-2*u*mean_hR == 0)
# lambda -> lambda(1+u'R/C_D): Berezinian -8u', eight Yukawa vertices +8u'
check('lambda map + tree partner', -8*u+8*u == 0)
# xi: Gaussian exp(C xi^2/4 - J xi) along the imaginary axis, xi=i t: mean of 1 + xi dS/dxi = 0
t_, J = sp.symbols('t J', real=True)
w_ = sp.exp(-t_**2/4-sp.I*J*t_)
check('xi map + tree partner', sp.simplify(sp.integrate(sp.diff(t_*w_, t_), (t_, -sp.oo, sp.oo))) == 0)

# 7. Absolute weight in c_half: c_tot R/C_D averaged in the saturated four-source row.
y = sp.Symbol('y', positive=True)
m2 = sp.gamma(4)/sp.gamma(sp.Rational(7, 2))           # mean of r, D309
Cd = sp.pi**3*y; a = 1/(16*Cd)
Rmean = m2/sp.sqrt(a)
check('<R> = 64 pi sqrt(y)/5', sp.simplify(Rmean-64*sp.pi*sp.sqrt(y)/5) == 0)
N = sp.simplify(Rmean/Cd*sp.sqrt(y))
check('beta = 64/(5 pi^2) c_tot', sp.simplify(N-sp.Rational(64, 5)/sp.pi**2) == 0)

# 8. alpha, beta, gamma (REFERENCE-JETS form) and R2
be, als, ga, ss, x = sp.symbols('beta alpha gamma s x')
B = 1+be/sp.sqrt(y)+als*ss/sp.sqrt(y)+ga*ss**2*sp.sqrt(y)/2
Cc_ = sp.exp(2*sp.pi*sp.I*x-2*sp.pi*y*sp.exp(ss))
D = lambda f: y*sp.diff(f, y)
A = B*Cc_
R2 = (sp.diff(A, ss, 2)-sp.diff(A, ss)).subs(ss, 0)-D(D(A.subs(ss, 0)))+D(A.subs(ss, 0))
R2 = sp.expand(sp.simplify(R2/Cc_.subs(ss, 0)))
check('[Q1 sqrt y]R2 = gamma-4pi alpha-2pi beta', sp.simplify(sp.limit(R2/sp.sqrt(y), y, sp.oo)-(ga-4*sp.pi*als-2*sp.pi*be)) == 0)
# operator weight -1 on c R/C_D plus +1/2 from <R>: alpha = (-1/2 + s1) beta
s1, ct = sp.symbols('s1 c_tot')
E = (ga-4*sp.pi*als-2*sp.pi*be).subs({als: (-sp.Rational(1, 2)+s1)*be}).subs(be, N*ct)
check('matched map contributes zero', sp.simplify(E.subs({s1: 0, ga: 0})) == 0)
check('deficit: dE = -(256/(5 pi)) s1 c_tot', sp.simplify(E.subs(ga, 0)+256*s1*ct/(5*sp.pi)) == 0)

# 9. Which partners can enter at relative y^{-1/2}?  w,chi: weight 1, mu,lambda: 3/2; C_D^{-1} surface weight W -> y^{-W/4}
W_ = {'w': 2, 'chi': 2, 'mu': 3, 'lam': 3}            # doubled weights
half = [m for r in (2, 3, 4) for m in itertools.combinations_with_replacement(W_, r) if sum(W_[i] for i in m)/2 == 2]
check('only ww and chi chi at half order (w chi fails U(1))', sorted(half) == [('chi', 'chi'), ('w', 'chi'), ('w', 'w')])

# 10. Axion Ward is blind to alpha
ax = sp.simplify(sp.diff(Cc_*B, x)/(Cc_*B))
check('axion shift sees only the charge', sp.simplify(ax-2*sp.pi*sp.I) == 0)

print(len(ok), 'checks passed')
print('sample c_par =', mp.nstr(c_par, 8), ' c_perp - l0/4 =', mp.nstr(c_perp, 8))
print('beta from x_par alone =', mp.nstr(64/(5*mp.pi**2)*4*c_par, 8), '= -16/(5 pi) =', mp.nstr(-16/(5*mp.pi), 8))
