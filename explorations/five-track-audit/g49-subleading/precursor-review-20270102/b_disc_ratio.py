"""Independent check of the relative sign and size (wall : auxiliary = +8) for the
transverse dilaton.  Uses only disc correlators, free-field formulae, and Stokes.

Route (does NOT use the annulus neck kernel of the manuscript):
  1. disc vertices  <B_beta O(-b) O(b) V^(0,0)>  for O = U and O = W^mu, same ordering;
  2. Gaussian contractions from the two kinetic pairings, same disc norm;
  3. NS massless annulus density H_NS = (1/2)*8*v_W*P_W*2pi  (8 = net NS states, from P_3-P_4);
  4. the summed density with both PCOs on V vanishes (Jacobi), so H_V^R = -H_NS;
  5. R sewing with X_0 has H_p^R -> 0 at long neck, so by Stokes
       wall = int_{t>t*} (H_V^R - H_p^R) dt du  (finite part) = int F_t dt_*.
Exit status nonzero on failure."""
import sympy as s, sys, itertools

ODD = {'b', 'c', 'xi', 'eta', 'psi'}

def is_odd(op):
    return op[0] in ODD or (op[0] == 'phi' and op[2] % 2 == 1)

ORDER = {'b': 0, 'c': 1, 'xi': 2, 'eta': 3, 'phi': 4, 'psi': 5}

def corr(ops):
    """ordered free-field sphere correlator (large Hilbert space).
    op = (type, position[, charge])."""
    idx = sorted(range(len(ops)), key=lambda i: (ORDER[ops[i][0]], i))
    sign = 1
    for a, b in itertools.combinations(range(len(idx)), 2):
        if idx[a] > idx[b] and is_odd(ops[idx[a]]) and is_odd(ops[idx[b]]):
            sign = -sign
    o = [ops[i] for i in idx]
    g = {k: [x for x in o if x[0] == k] for k in ORDER}
    r = s.Integer(sign)
    def vdm(l):
        p = s.Integer(1)
        for a, b in itertools.combinations(l, 2):
            p *= a[1]-b[1]
        return p
    assert len(g['c'])-len(g['b']) == 3, ops
    assert len(g['xi'])-len(g['eta']) == 1, ops
    for A, B in (('b', 'c'), ('xi', 'eta')):
        r *= vdm(g[A])*vdm(g[B])
        for a in g[A]:
            for b in g[B]:
                r /= a[1]-b[1]
    assert sum(x[2] for x in g['phi']) == -2
    for a, b in itertools.combinations(g['phi'], 2):
        r *= (a[1]-b[1])**(-a[2]*b[2])
    if g['psi']:
        assert len(g['psi']) == 2
        r /= g['psi'][0][1]-g['psi'][1][1]
    return r

z, x, y, k, w, r0 = s.symbols('z x y k w r')
b = s.symbols('b', positive=True)
I = s.I

def d(e, v, at, n=1):
    return s.diff(e, v, n).subs(v, at)

# ---- kinetic pairings ---------------------------------------------------------
# U = c dc e^{-2phi} dxi.  Q contains -(eta d(eta)) b e^{2phi}  (thesis (A.7): -eta∂eta b e^{2phi})
c1, c2, e1, e2, x1, x2 = s.symbols('c1 c2 e1 e2 x1 x2')
U = lambda p, cc, xx: [('c', p), ('c', cc), ('phi', p, -2), ('xi', xx)]
Q = [('eta', z), ('eta', e1), ('b', z), ('phi', z, 2)]
expr = -corr([('xi', r0)] + U(x, c1, x1) + Q + U(s.Integer(0), c2, x2))
expr = d(expr, c1, x); expr = d(expr, x1, x)
expr = d(expr, e1, z); expr = d(expr, c2, 0); expr = d(expr, x2, 0)
KU = s.simplify(s.residue(s.together(expr), z, 0))
# W = c e^{-phi} psi ; Q -> c_0 L_0,  c_0 = oint z^{-2} c(z)
W = lambda p: [('c', p), ('phi', p, -1), ('psi', p)]
expr = corr([('xi', r0)] + W(x) + [('c', z)] + W(s.Integer(0)))/z**2
KW = s.simplify(s.residue(s.together(expr), z, 0))
print('kinetic pairings  <U|Q|U> =', KU, '   <W|c0|W> =', KW)
# divide by the norm <xi c c c e^{-2phi}>/(z12 z13 z23) of this operator order
NORM = corr([('xi', r0), ('c', 2), ('c', 3), ('c', 5), ('phi', 7, -2)])/((2-3)*(2-5)*(3-5))
KU, KW = KU/NORM, KW/NORM
print('after dividing by the disc norm:', KU, KW)
PU, PW = -1/KU, -1/KW            # e^S Gaussian contractions (W per 1/L0)

# ---- picture raising of c e^{-phi} psi : X = e^phi G_m + b e^{2phi} d eta + d(b e^{2phi} eta)
#  G_m = i sqrt2 psi.dX (alpha'=1).  Only the two terms used below.
# ghost term: coefficient of eta e^{phi} psi.  Test against eta e^phi psi by comparing correlators.
def probe(ops):     # dual probe: c c , phi charge, psi, xi, plus spectator xi
    p = s.symbols('p1:7')
    return corr([('xi', p[0]), ('xi', p[1]), ('c', p[2]), ('c', p[3]), ('c', p[4]), ('phi', p[5], -3), ('psi', p[5])]+ops), p
ex, p = probe([('b', y), ('phi', y, 2), ('eta', k), ('c', w), ('phi', w, -1), ('psi', w)])
raised = s.diff(ex, k).subs(k, y) + s.diff(ex.subs(k, y), y)
raised = s.limit(s.together(raised.subs(dict(zip(p, (11, 5, 3, 7, -4, 13))))), y, w)
ref = corr([('xi', 11), ('xi', 5), ('c', 3), ('c', 7), ('c', -4), ('phi', 13, -3), ('psi', 13), ('eta', w), ('phi', w, 1), ('psi', w)])
cg = s.simplify(raised/ref)
# matter term: e^phi psi_rho (y) i sqrt2 dX^rho(y) c e^{-phi} psi^mu(w) -> cm * c i sqrt2 dX^mu
p0, p1, p2, p3 = 11, 3, 7, 13
m = corr([('xi', p0), ('c', p1), ('c', p2), ('phi', p3, -2), ('phi', y, 1), ('psi', y), ('c', w), ('phi', w, -1), ('psi', w)])
ref = corr([('xi', p0), ('c', p1), ('c', p2), ('phi', p3, -2), ('c', w)])
cm = s.simplify(s.limit(m/ref, y, w))
print('X(c e^-phi psi) = (%s) eta e^phi psi + (%s) c i sqrt2 dX' % (cg, cm))

# ---- disc vertices, per unit trace of the polarisation --------------------------
# moving vector field from w = const at fixed f: velocities -+1 at -+b, v'=... from (2.86)
h = 1+b**2
v1 = -(z**2+1)/h      # around -b   (the f'(beta) pieces are second order zeros: no contribution)
v2 = (z**2+1)/h       # around +b
#   check against the maps themselves
bb, ff, L, al, zz = s.symbols('bb ff L al zz')
ffun = s.Function('f')(bb)
for sg, v in ((1, v1), (-1, v2)):
    w1 = al*L*(zz+sg*bb)/((1-sg*bb*zz)-sg*L*ffun*(zz+sg*bb))
    vel = s.simplify(-s.diff(w1, bb)/s.diff(w1, zz))
    resid = s.simplify((vel - v.subs({b: bb, z: zz})))
    assert s.simplify(resid.subs(zz, -sg*bb)) == 0 and s.simplify(s.diff(resid, zz).subs(zz, -sg*bb)) == 0
def contour(f):   # anticlockwise residues at the two open punctures
    f1 = s.residue(s.together(f*v1), z, -b); f2 = s.residue(s.together(f*v2), z, b)
    return f1+f2
REFL = -1                                         # psi-tilde -> -psi on the Dirichlet boundary
# (0,0) vertex parts:  cg^2 eta e^phi psi(i) eta e^phi psi(-i) REFL ;  cm^2 c(i)c(-i) <i√2dX i√2dbarX>
Vg = [('eta', I), ('phi', I, 1), ('psi', I), ('eta', -I), ('phi', -I, 1), ('psi', -I)]
# closed-string order: c e^{-phi}psi  times tilde(c e^{-phi}psi); raising each in place is even-odd neutral
ex = corr([('xi', r0), ('b', z)] + U(-b, c1, x1) + U(b, c2, x2) + Vg)
ex = d(ex, c1, -b); ex = d(ex, x1, -b); ex = d(ex, c2, b); ex = d(ex, x2, b)
vU = s.factor(s.simplify(contour(ex)*cg**2*REFL))/NORM
ex = corr([('xi', r0), ('b', z)] + W(-b) + W(b) + [('c', I), ('c', -I)])
dXdX = s.Rational(1, 4)                         # <i√2∂X(i) i√2∂barX(-i)>, Dirichlet, alpha'=1
vW = s.factor(s.simplify(contour(ex)*cm**2*dXdX))/NORM
print('v_U =', vU, '   v_W (per direction) =', vW)

# ---- loops ---------------------------------------------------------------------
u = s.symbols('u', positive=True)
tou = lambda f: s.simplify((f*h/2).subs(b, s.tan(u/2)))       # db = (1+b^2)/2 du
aux = s.Rational(1, 2)*tou(vU)*PU
NS = s.Rational(1, 2)*8*tou(vW)*PW*2*s.pi
ra = complex(s.N((aux/s.cot(u)**2).subs(u, 0.7))); rn_over_pi = complex(s.N((NS*s.sin(u)**2/s.pi).subs(u, 0.7)))
print('aux density / cot^2 =', ra, '   NS density*sin^2/pi =', rn_over_pi)
for val in (0.3, 1.1, 2.2):                      # constancy in u
    assert abs(complex(s.N((aux/s.cot(u)**2).subs(u, val)))-ra) < 1e-10
    assert abs(complex(s.N((NS*s.sin(u)**2/s.pi).subs(u, val)))-rn_over_pi) < 1e-10
# Stokes: H_V^R = -NS = -rn pi csc^2 ; d_u F_t = H_V^R -> F_t = rn pi cot ; wall = F_t cot/pi
wall = rn_over_pi
ratio = wall/ra
print('wall / auxiliary =', ratio)
ok = abs(ratio-8) < 1e-9 and KU == 2 and KW == -1
print('PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
