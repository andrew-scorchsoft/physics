"""Rigorous check of the two one-variable inequalities in STRONGER.md (interval arithmetic, mpmath.iv).
Also re-derives the formulas with sympy. Run: python scripts/certify.py   (about a minute)"""
import sympy as sp
from mpmath import iv, mpf
iv.dps = 30

# ---------- algebra ----------
u, v, k, X, U, w, c, cp, e = sp.symbols('u v k X U w c cp e')     # cp = c'(v), e = (3-U)/v
zero = lambda q: sp.simplify(q) == 0
N = lambda B, u: B*(6-u)-4*u*v-B**2/u
Xdot = -4*v+3*X+k*v*X-X**2                                          # mode with perturbation speed s, background softness k
assert zero(X*u*(3-k*v-u)+u*Xdot-N(u*X, u)), 'softness cancels from the equation for B = uX'
Uv = U*(3-v-U)/(v*(U-1)); B = U*(2*U-v)/(U-1)
d = lambda q: sp.diff(q, v)+sp.diff(q, U)*Uv
assert zero(d(B)*v*(U-1)-N(B, U)), 'isothermal mode'
beta = B+c*w
I = (d(B)+cp*w+c*Uv)*v*(U-w-1)-c*(U-w)*(3-v-U+w)-N(beta, U-w)
L0 = -v*d(B)-v*c*Uv+v*cp*(U-1)-c*(3+v+U)-B-4*v+(B/U)**2+2*c*B/U
assert zero(I/w-L0-w*((c+B/U)**2/(U-w)-v*cp)), 'split into one-variable parts'
def L0v(v, e, c, cp):                                               # L0/v, regular at v = 0
    m = 2-v*e; K = (e-1)/m; X = 3+v*K
    return (3-v*e)*(4-X*(e-K)-c*(e-1))/m+cp*m+c*(2*K-1+e)+3*K+3*e+v*K*(e+K)-4
assert zero(L0v(v, e, c, cp)-(L0/v).subs(U, 3-v*e)), 'compact form of L0/v'
print('algebra: all identities hold')

# ---------- the function c(v) = (2U - v)/H(v) ----------
H = [iv.mpf(a)/10000 for a in (55181, -39658, 9915, -2063, 366)]
def poly(a, t):
    """interval value of a polynomial, expanded about the middle of the cell to keep it tight"""
    t = iv.mpf(t); m = iv.mpf((t.a+t.b)/2 if t.delta > 0 else t.a); m = iv.mpf(m.a); a = [iv.mpf(q) for q in a]; n = len(a)
    for i in range(n-1):                                             # Taylor shift by m
        for j in range(n-2, i-1, -1): a[j] = a[j]+m*a[j+1]
    s = iv.mpf(0)
    for q in reversed(a): s = s*(t-m)+q
    return s
def dpoly(a): return [q*i for i, q in enumerate(a)][1:]

# ---------- rigorous tube for e(v) = (3-U)/v:  v(2-ve) e' = 3-5e-ve+2v e^2, attracted to 3/5 at v = 0 ----------
from fractions import Fraction as Fr
top = 2.436
# An approximate polynomial for e(v), from a degree 24 fit to a numerical solution. Its values are frozen here so that the
# certificate doesn't depend on the fit. Nothing is assumed about it: the fences below prove how good it is.
co = [
    0.6000001463249299, 0.017097139450656593, 0.00714897379212312, -0.1024702090441389, 1.740487046697094, -18.169813722413817, 127.91770801275092,
    -641.8592033357451, 2387.158114460835, -6770.578347359822, 14956.07412590969, -26134.598810658525, 36535.429215705844, -41177.38575797131,
    37585.93883368485, -27828.27227909088, 16686.708146623678, -8063.14289770018, 3110.8461153574362, -944.1566097967509, 220.29198965267543,
    -38.10780521055865, 4.601109547680641, -0.3459572937674208, 0.01219093090669057]
P = [Fr(q) for q in co]
W = [Fr(0)]*21; W[0] = W[2] = Fr(2, 1000000); W[20] = Fr(2, 1000000)/2**20   # half-width of the tube
def pm(a, b):
    o = [Fr(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): o[i+j] += x*y
    return o
def pa(*ts):
    o = [Fr(0)]*max(map(len, ts))
    for q in ts:
        for i, x in enumerate(q): o[i] += x
    return o
def fence(sgn):
    """upper fence y needs v(2-vy) y' > 3-5y-vy+2v y^2, lower fence the reverse. Exact polynomial."""
    y = pa(P, [sgn*q for q in W]); V = [Fr(0), Fr(1)]
    lhs = pm(pm(V, pa([Fr(2)], [-q for q in pm(V, y)])), dpoly(y))
    rhs = pa([Fr(3)], [-5*q for q in y], [-q for q in pm(V, y)], [2*q for q in pm(V, pm(y, y))])
    return [sgn*q for q in pa(lhs, [-q for q in rhs])]
def toiv(a): return [iv.mpf(q.numerator)/q.denominator for q in a]
LO, UP = toiv(pa(P, [-q for q in W])), toiv(pa(P, W))
def tube(V): return poly(LO, V), poly(UP, V)
def sweep(test, a, b, name, n0=300):
    """prove test(V) > 0 on [a,b] by bisection"""
    todo = [(a+(b-a)*mpf(i)/n0, a+(b-a)*mpf(i+1)/n0) for i in range(n0)]; cells = 0; low = 9
    while todo:
        lo, hi = todo.pop(); q = test(iv.mpf([lo, hi])); cells += 1
        if q.a > 0: low = min(low, float(q.a)); continue
        if hi-lo < mpf(10)**-6: raise SystemExit('FAILED: %s near v = %s, value %s' % (name, lo, q))
        m = (lo+hi)/2; todo += [(lo, m), (m, hi)]
    print('%-46s proved on [%s, %s], %d cells, smallest lower bound %.2e' % (name, float(a), float(b), cells, low))
T = mpf(top)
def main():
    FU, FL = toiv(fence(1)), toiv(fence(-1))
    sweep(lambda V: poly(FU, V), mpf(0), T, 'upper fence for the isothermal curve')
    sweep(lambda V: poly(FL, V), mpf(0), T, 'lower fence for the isothermal curve')
    def parts(V):
        a, b = tube(V); E = iv.mpf([a.a, b.b]); Ui = 3-V*E; h = poly(H, V); hp = poly(dpoly(H), V)
        Pi = 2*Ui-V; Uvi = Ui*(E-1)/(Ui-1); ci = Pi/h; cpi = (2*Uvi-1)/h-Pi*hp/h**2
        return E, Ui, ci, cpi, Pi/(Ui-1)
    def first(V, scale=1):
        E, Ui, ci, cpi, Xi = parts(V)
        return L0v(V, E, ci*scale, cpi*scale)
    def second(V):
        E, Ui, ci, cpi, Xi = parts(V); return (ci+Xi)**2/Ui-V*cpi
    sweep(lambda V: poly(H, V), mpf(0), T, 'H > 0')
    sweep(lambda V: 3-V*iv.mpf([tube(V)[0].a, tube(V)[1].b])-1, mpf(0), T, 'U > 1')
    Ti = iv.mpf(T); assert (2*(3-Ti*tube(Ti)[0])-Ti).b < 0; print('2U < v at v = %s, so v* lies below it' % top)
    sweep(first, mpf(0), T, 'first inequality, L0/v > 0', 1500)
    sweep(second, mpf(0), T, 'second inequality, (c+B/U)^2/U > v c\'')
    try: sweep(lambda V: first(V, 0), mpf(0), T, 'control: c = 0'); raise AssertionError('the control should fail')
    except SystemExit as x: print('control with c = 0 fails, as it should:', str(x)[:60])
main()
