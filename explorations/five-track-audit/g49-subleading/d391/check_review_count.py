"""Hostile check of the D0 supertrace count. Run: python3 -B check_review_count.py
Written without the matrices or integrals of check_reverse.py. Tests algebra, light integrals and
the source-map problem. It does not test the string vertex or the full Hilbert-space trace."""
import functools as ft
import numpy as np, sympy as sp, mpmath as mp
from scipy.integrate import quad

# 1. Charges of a D0 on a fluxed D4, in an 11d basis (ten anticommuting alphas) ------------------
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1]).astype(complex); I = np.eye(2)
kr = lambda a: ft.reduce(np.kron, a)
al = [kr([Z]*i+[s]+[I]*(4-i)) for i in range(5) for s in (X, Y)]      # al[0:9]=momenta, al[9]=D0
B = 1j*kr([Z]*5); D0 = al[9]
D4 = ft.reduce(np.matmul, [al[0], al[1], al[2], al[3], al[9]])
N12, N34 = B@al[0]@al[1], B@al[2]@al[3]
def kept(f):                                                          # D4-preserved 16
    G = (D4+f*(N12+N34)+f*f*D0)/(1+f*f); assert np.allclose(G@G, np.eye(32))
    w, v = np.linalg.eigh(G); v = v[:, w < 0]; assert v.shape[1] == 16
    return v
def E_bps(f, P2):
    c = 1/(1+f*f); return -f*f*c+np.sqrt(c*c+c*P2)
p = np.array([.3, -.5, .2, .7]); PA = sum(p[i]*al[i] for i in range(4))
Q0 = None
for f in (1e-7, .3, .8):
    v = kept(f); pr = lambda A: v.conj().T@A@v
    e, x = np.linalg.eigh(pr(-D0)); M = (1-f*f)/(1+f*f)               # charge -1 is the anti-aligned D0
    assert np.allclose(e[:8], -M) and np.allclose(e[8:], 1)
    ep = np.linalg.eigvalsh(pr(PA-D0))
    assert np.allclose(ep[:8], -E_bps(f, p@p)) and ep[8] > ep[7]+.5   # 8 null charges at every P
    assert np.abs(pr(al[6])).max() < 1e-12                            # transverse momentum drops out
    Qb = v@x[:, 8:]
    Q0 = Qb if Q0 is None else Q0
    assert np.allclose(np.linalg.svd(Q0.conj().T@Qb)[1], 1, atol=1e-6)  # broken charges do not rotate with f
print("1 algebra ok: {U,U}=E-M(f), {Q,Q}=E+M0, 8 null at every P, Q independent of f")

# 2. D0 + D4 photon has no gap: threshold touches the BPS state -----------------------------------
for f in (0., .4):
    for P in (0., .6):
        best = min((E_bps(f, (P-k)**2)+abs(k)/np.sqrt(1+f*f)-E_bps(f, P*P), abs(k)) for k in np.linspace(-3, 3, 6001))
        assert abs(best[0]) < 1e-12 and best[1] < 1e-9
        assert E_bps(f, (P-.01)**2)+.01/np.sqrt(1+f*f)-E_bps(f, P*P) < .0101
print("2 photon continuum starts AT E_BPS(P), for every f")

# 3. Light D(-1)-D3 count -------------------------------------------------------------------------
def dens(z, ins):                                                     # d^4w w^8 chi^-6 -> flat d^3W
    sh = lambda r: 1. if r*z < 1e-9 else np.sinh(r*z)/(r*z)
    return 4*np.pi*(2*np.pi)**-1.5*quad(lambda r: r*r*ins(r)*np.exp(-(r*r+z*z)/2)*sh(r), 0, z+14, limit=300)[0]
for z in (0, .2, 1, 3): assert abs(dens(z, lambda r: 1)-1) < 1e-9
r, h = sp.symbols('r h', positive=True)
def shell(n):                                                         # chi-density with W^n: power of chi
    return -2*(n+6)                                                   # int dr r^(n+5) exp(-h r) ~ h^-(n+6)
assert sp.integrate(r**5*sp.exp(-h*r), (r, 0, sp.oo)) == 120/h**6
assert shell(0)+6 == -6 and shell(4)+6 == -14
m = lambda n: 2**((n+1)/2)*float(mp.gamma((n+3)/2))/np.sqrt(np.pi)
c4 = m(5)/m(4); assert abs(c4-np.sqrt(2)*16/(5*np.sqrt(np.pi))) < 1e-12
print(f"3 light count =1 at every flux; an unsupersymmetric insertion eps*|W| gives a half-order {c4:.4f} eps")

# 4. Escape surface: weakest allowed terms. harmonic h~r^-a, lambda^(2j) with j derivatives --------
def worst(dim, a):                                                    # current supplies 2 lambda; 6 from vertices
    return dim-1 - min([a+3, (a+2)+(a+1), 3*(a+1)])                   # one lambda^6 d^3h, or lambda^4, lambda^2
assert worst(5, 3) == -2 and worst(6, 4) == -2                       # general bound when four-derivative terms kept
assert 4-((3+2)+(3+1)) == -5                                          # REVERSE's exponent: two-derivative terms only
print("4 D0-escape surface bound r^-2 (not r^-5) once (v^2)^2 h terms are kept: still zero")

# 5. The four-momentum integral and the source map ------------------------------------------------
x, u, F, n = sp.symbols('x u F n', positive=True)                     # u=1/b, F=f^2, E/M0=(x+1-F)/(1+F)
def row(pw, k, N=6):
    w = sp.series((1+x/2)**pw, x, 0, N).removeO() if pw != 0 else 1   # ((E+M0)/2M0)=(1+x/2)/(1+F)
    poly = sp.Poly(sp.expand(w*(1+x)*(x*x+2*x)), x)
    J = sum(c*sp.factorial(d)*(u*(1+F))**(d+1) for (d,), c in poly.terms())*(1+F)**(-2-pw)
    s = sp.diff(J*sp.exp(2*F/(u*(1+F))), F, k).subs(F, 0)/sp.factorial(k)
    return sp.expand(s/(2*u*u))
res = {}
for pw in (-4, 0, 4):
    r0, r4 = row(pw, 0), sp.expand(row(pw, 2)*u**2/2)
    assert all(q.is_integer for q in (sp.Poly(r4, u).monoms()[0]))
    res[pw] = (r0.coeff(u, 1), r4.coeff(u, 1), r4.coeff(u, 1)-r0.coeff(u, 1))
    assert r0.coeff(u, 0) == 1 and r4.coeff(u, 0) == 1
assert res == {-4: (-1, 2, 3), 0: (3, 2, -1), 4: (7, 2, -5)}, res
# f=0 row: coefficient of 1/b is 3+pw, so only pw=-3 removes it, and then 1/b^2 survives
gen = sp.expand(sp.series((1+x/2)**n, x, 0, 3).removeO()*(1+x)*(1+x/2))
c1, c2 = sp.expand(gen.coeff(x, 1)*2), sp.expand(gen.coeff(x, 2)*6)
assert sp.solve(c1, n) == [] and sp.expand(c1-(3+n)) == 0 and c2.subs(n, -3) != 0
# the absolute f^4 row has 1/b coefficient 2 for EVERY goldstino power
q = sp.Symbol('q'); a_ = sp.Symbol('a')                               # a = b/(1+F); integral to relative order 1/b
J1 = (1+(3+q)*(1+F)*u)*(1+F)**(-q)
abs4 = sp.expand(sp.series(J1*sp.exp(2*F/(u*(1+F))), F, 0, 3).removeO().coeff(F, 2)*u*u/2)
assert sp.simplify(abs4.coeff(u, 1)-2) == 0
print("5 absolute quartic row = 1+2/b+... for every goldstino power; powers of 1/b are integer; 1/b terms (f^0, f^4, ratio):", res)
# Covariant loop of the same particle with two integrated vertices: exact exponential, no 1/b at all
mp.mp.dps = 20
g = lambda b: mp.quad(lambda T: T**mp.mpf(-1.5)*mp.exp(-T-b*b/(4*T)), [0, 1, 5, 20, 60])*b*mp.exp(b)
assert abs(g(2)/g(9)-1) < 1e-10
print("  two-vertex covariant loop is exactly exp(-b): the source map matters already at order 1/b")

# 6. Fugacity: weight 1+c/sqrt(b) is not exp(-beta*const) --------------------------------------------
bs, c = sp.symbols('b c', positive=True)
assert sp.simplify(sp.diff(sp.log(1+c/sp.sqrt(bs)), bs, 2)) != 0
# It multiplies both the f^0 and f^4 rows, so their ratio cannot detect it; absolute unit weight is needed.
print("6 a fugacity is invisible in flux ratios; only the absolute trace weight removes it")
print("all checks passed")
