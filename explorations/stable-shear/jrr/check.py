"""Exact forward-map check on arbitrary planar Einstein-Maxwell-scalar jets.

Run python check.py with SymPy. No files are read or written.
See README.md for conventions, invertibility and endpoint arguments.
"""
from itertools import product

import sympy as s
from sympy.polys.rings import ring

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")

# Vary the equations from the action. Indices are (time, r, x, y).
r, k, nu = s.symbols("r k nu")
names = "F z A Z P U PP ZP E G H J at ar X hty hry ay"
(F, z, A, Z, P, U, PP, ZP, E, G, H, J, at, ar, X, hty, hry, ay) = (
    s.Function(name)(r) for name in names.split()
)
ik = s.I*k
ind = range(4)
g = s.diag(-F, z*z/F, r*r, r*r)
gi = s.diag(-1/F, F/z**2, r**-2, r**-2)
h = s.Matrix([[E, nu*J, 0, hty], [nu*J, G, ik*H, hry],
              [0, ik*H, 0, 0], [hty, hry, 0, 0]])
a = s.Matrix([at, ar, 0, ay])


def d(expr, index, linear=False):
    if index == 1:
        return expr.diff(r)
    return (nu, 0, ik, 0)[index]*expr if linear else s.S.Zero


def dr(expr):
    return d(expr, 1)


def grad(expr, linear=False):
    return s.Matrix([d(expr, m, linear) for m in ind])


# Christoffel symbols, their variation, and the Palatini identity.
conn = {}
dc = {}
for m, j, l in product(ind, repeat=3):
    conn[m, j, l] = gi[m, m]*(d(g[m, j], l)+d(g[m, l], j)-d(g[j, l], m))/2
for m, j, l in product(ind, repeat=3):
    raw = (d(h[m, j], l, True)+d(h[m, l], j, True)-d(h[j, l], m, True))/2
    dc[m, j, l] = gi[m, m]*(raw - sum(conn[o, j, l]*h[o, m] for o in ind))

ric = {}
for j, l in product(ind, repeat=2):
    if j > l:
        continue
    ric[j, l] = sum(d(dc[m, j, l], m, True)-d(dc[m, j, m], l, True)
                    for m in ind) + sum(
        dc[m, m, o]*conn[o, j, l] + conn[m, m, o]*dc[o, j, l]
        - dc[m, j, o]*conn[o, l, m] - conn[m, j, o]*dc[o, l, m]
        for m, o in product(ind, repeat=2)
    )

# Maxwell tensors and their contractions, including inverse metric variation.
w = s.zeros(4)
w[1, 0], w[0, 1] = dr(A), -dr(A)
dw = s.Matrix(4, 4, lambda m, n: d(a[n], m, True)-d(a[m], n, True))
di = -gi*h*gi
fij = w*gi*w.T
dfij = dw*gi*w.T + w*gi*dw.T + w*di*w.T
f2 = (gi*fij).trace()
df2 = (gi*dfij+di*fij).trace()

# Trace-reversed Einstein equation. PP and ZP denote field derivatives of U and Z.
rhs = (ZP*X*(fij-g*f2/4) + Z*(dfij-h*f2/4-g*df2/4) + h*U+g*PP*X)/2
ein = {}
for (m, n), value in ric.items():
    kin = (d(P, m)*d(X, n, True)+d(P, n)*d(X, m, True))/2
    ein[m, n] = value-rhs[m, n]-kin

det = z*r*r  # sqrt(-det g)
dvol = (gi*h).trace()/2
mw = det*((Z*dvol+ZP*X)*gi*w*gi + Z*(di*w*gi+gi*w*di+gi*dw*gi))
mx = [sum(d(mw[m, n], m, True) for m in ind) for n in ind]
dv = det*((di+gi*dvol)*grad(P)+gi*grad(X, True))
sc = (sum(d(dv[m], m, True) for m in ind)/det - dvol*(PP+ZP*f2/4)
      - (dr(PP)+dr(ZP)*f2/4)*X/dr(P) - ZP*df2/4)

# Exact Laurent algebra. D replaces C as independent variable.
(RR, b, v, q, D, kk, N, p, p1, p2, p3, p4, p5, t, t1, t2, t3, t4, t5,
 x0, x1, x2, y0, y1, y2, xa, xg, ya, yg) = ring(
    "b v q D k nu p p1 p2 p3 p4 p5 t t1 t2 t3 t4 t5 "
    "x0 x1 x2 y0 y1 y2 xa xg ya yg", s.QQ
)


def inv(w):
    (e, c), = w.items()  # Require one monomial.
    out = RR.from_dict({tuple(-i for i in e): s.QQ(1)/c})
    assert out*w == 1
    return out


L = kk**2
ell = b*p*p/4
C = (D-L)*inv(b*q)
eqs = [
    (b, RR.one), (v, ell*v-C*b*b), (q, ell*q), (D, (inv(b)+ell)*(D-L)-b*t*t),
    (p, p1), (p1, p2), (p2, p3), (p3, p4), (p4, p5),
    (t, t1), (t1, t2), (t2, t3), (t3, t4), (t4, t5)
]


def db(w):
    assert not w.diff(p5) and not w.diff(t5)
    return sum((w.diff(var)*dw for var, dw in eqs), RR.zero)


def rad(w):
    return -b*b*db(w)


assert db(C) == -t*t*inv(q)
assert db(inv(b)) == -inv(b**2)
zz = inv(q)
f = v*zz*inv(b*b)
mm = 4*inv(t*t)
aa = 2*zz*b*b*inv(mm)
pot = 2*q*(b*db(v)-3*v)-b**4*t**2/2

# Invert Gravity 04's first square completion. T maps masters to (x,h,g).
S = p*p
m = L*inv(q)
delta = D*inv(q)
uu = t*t*inv(q)
pres = b*b*S*C/2+2*b*uu+2*C
Mc = db(b*v*S)-b*b*v*S-db(pres)
Ec = S*m*(1-b**3*S*C*inv(delta)/2+b*v*db(S)*inv(delta)/2
          + S*v*(b*b*m*S+2*b*b*uu+2*m)*inv(delta**2)/8)
n12 = b*(db(uu)+ell*uu)
n13 = -b*S*(v-b*C+m*S*v*inv(delta)/4)/2
zero = RR.zero
mat = [[Mc+Ec, n12, n13], [n12, uu, zero], [n13, zero, delta]]
I = inv(D)
Y = [[v*(b-p1*inv(p)), -v*b*kk*t*p*I/2, v*L*p*I/2],
     [-v*b*kk*t*p*I/2, v*(-t1*inv(t)-b*t*t*I), v*kk*t*I],
     [v*L*p*I/2, v*kk*t*I, v*C*q*I]]
T = [[inv(p), zero, zero], [zero, kk*inv(t), zero], [zero, -b*t*kk*I, L*I]]
idx = range(3)
W = [[sum(T[l][i]*mat[l][j]*T[j][o] for l, j in product(idx, repeat=2))
      - db(Y[i][o])+sum(Y[i][j]*Y[j][o] for j in idx)*inv(v)
      for o in idx] for i in idx]
xx = [x0, x1, x2]
yy = [y0, y1, y2]
for j in idx:
    force = sum(W[j][o]*xx[o] for o in idx)+N*N*inv(v)*xx[j]
    eqs += [(xx[j], yy[j]), (yy[j], inv(v)*(force-db(v)*yy[j]))]

# Longitudinal reconstruction. J uses delta g_tr = nu J, without a factor two.
phi = -2*b*x0-b*b*p*x2
hh = -b*(p*x0+2*t*inv(kk)*x1)*I-2*b*y2*inv(L)+(zz**2*inv(f)-2*(D-L)*inv(L)*I)*x2
gg = L*zz**2*b*inv(f)*hh-zz**2*b*p*inv(f)*phi/2-zz**4*D*b*inv(f**2)*x2
jj = hh-p*phi*inv(L)-2*f*gg*inv(zz**2*b*L)
ee = f*f*q*q*(gg-2*rad(hh)-2*(rad(f)*inv(f)-rad(zz)*q)*hh)
aar = -t*zz*N*inv(kk*f)*x1-2*aa*N*inv(L*f*b)*x2
aat = (aa*inv(zz**2)*(2*f*I+zz**2)*x2-p*b*aa*f*inv(zz**2)*I*x0
       + f*b*b*t*inv(kk*zz)*y1-f*b*t*inv(kk*zz)*(b*b*t*t*I+b*t1*inv(t))*x1)

# Transverse potential in the same b-coordinate convention.
Waa = t*db(v*db(inv(t)))+zz*(L+b*b*t*t)
Wag = -zz*b*kk*t
Wgg = db(v)*inv(b)+zz*L
eqs += [(xa, ya), (xg, yg),
        (ya, (Waa*xa+Wag*xg+N*N*inv(v)*xa-db(v)*ya)*inv(v)),
        (yg, (Wag*xa+Wgg*xg+N*N*inv(v)*xg-db(v)*yg)*inv(v))]
sets = {
    hty: f*q*inv(L)*(xg-b*yg), hry: N*zz*inv(b*L*f)*xg, ay: t*inv(kk)*xa/2,
    r: inv(b), k: kk, nu: N, F: f, z: zz, dr(A): aa, Z: mm, dr(P): -b*b*p,
    U: pot, PP: db(pot)*inv(p), ZP: db(mm)*inv(p), E: ee, G: gg,
    H: hh, J: jj, at: aat, ar: aar, X: phi
}


def reduction(w, table):
    """Translate a rational tensor expression into the Laurent ring."""
    if w in table:
        return table[w]
    if w.is_Rational:
        return RR(s.QQ(int(w.p), int(w.q)))
    if w.is_Derivative:
        assert all(u == r for u in w.variables)
        ans = rad(reduction(w.expr.diff(r, w.derivative_count-1), table))
        table[w] = ans
        return ans
    if w.is_Add:
        return sum(reduction(a, table) for a in w.args)
    if w.is_Mul:
        val = RR.one
        for a in w.args:
            val *= reduction(a, table)
        return val
    if w.is_Pow:
        u, vv = w.args
        assert vv.is_Integer
        base = reduction(u, table)
        return (inv(base) if vv < 0 else base)**abs(int(vv))
    raise ValueError(w)


def check(table):
    failures = []
    for name, expr in list(ein.items())+list(enumerate(mx))+[("scalar", sc)]:
        w = expr.expand()
        assert w != 0, name
        if w.has(s.I):
            w = (w/s.I).expand()
        if reduction(w, table):
            failures.append(name)
    return failures


failures = check(sets.copy())
assert not failures, failures
print("All 10 Einstein, 4 Maxwell and 1 scalar residuals vanish identically.")
# A mistaken sign for the time-radial metric component must fail.
assert (0, 1) in check({**sets, J: -jj})
assert (1, 3) in check({**sets, ay: -sets[ay]})
print("Wrong-sign controls failed in both sectors as required.")
