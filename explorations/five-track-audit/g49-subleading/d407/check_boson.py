"""D407. Local plumbing finite-part residues on the NS marked discs.

SymPy derives both translation and charge tensors from the same bc and
eta-xi rules and checks the independent two-auxiliary contraction.
No amplitude target. Run from any directory with Python 3 and SymPy.
"""
import sympy as s

i, a, d = s.I, s.I, -s.I
x, y, h, b = s.symbols('x y h b', real=True)
R = s.Rational


def eq(lhs, rhs):
    delta = s.cancel(lhs - rhs)
    assert delta == 0, delta


# Translation and spectator. K is the bc times exponential block.
# a=i carries the remaining X(y), d=-i the averaged xi(t).
# Both contours are disc circles, hence CT_d[1/(t-d)] = -1/(d-a).
def Q(w, n=0):
    return s.factorial(n) * (
        1/(x-w)**(n+1) - (1/(d-w)**(n+1) if w != d else -1/(d-a))
    )


def double(k, ky, rh, rhh, z=a):
    """Disc CT_y of (d_y+2 d_h)[k(y)r(h)/(y-z)] at h=y, r(z)=0."""
    return s.cancel(k*(R(3, 2)*rhh-rh/(2*z))+2*ky*rh)


def det(rows):
    return s.Matrix(rows).det(method='domain-ge')


def projected(gauge=False):
    if not gauge:
        # B_x c(x) gives 1, c dc at 0 gives -e^(2 sigma).
        # K_m has a simple zero at y=a.
        m1 = (a-d)*(a-x)**2/((1+x*x)*x)
        m = s.cancel(m1 * Q(a))
        eq(m, 1/x)
        # eta-xi Pfaffian for xi_diff, eta_h, dxi_z, eta_w
        # = -Q(h)/(z-w)^2 + Q(w)/(z-h)^2.
        # z=a: the latter double pole against (y-a)^3.
        ga = s.cancel(Q(d)/x)
        # z=d: simple bc pole, the Pfaffian vanishes when h=a.
        k = (a-d)**4*(a-x)**2/(d*d*(d-x)**2*x)
        ky = k*(3/(a-d)+2/(a-x))
        r1 = -Q(a, 1)/(d-a)**2 + 2*Q(a)/(d-a)**3
        r2 = -Q(a, 2)/(d-a)**2 + 6*Q(a)/(d-a)**4
        gd = double(k, ky, r1, r2)
        eq(ga, i*(x-i)/(2*x*(x+i)))
        eq(gd, i*(x+i)/(2*x*(x-i)))
        matter = 10*i/(2*x)-2*i*x/(1+x*x)
        return s.cancel(-2/(8*i)*(m*matter-(ga+gd)/x))

    # Lambda at x, K* at 0.  Extra eta(0), dxi(x).
    m1 = -(a-d)*(a-x)**2/(a*a*(d-x)**2)
    m = s.cancel(m1*(Q(a)/x**2-Q(0)/(x-a)**2)/(a-d))
    eq(m, i/(2*x*x))
    ga = s.cancel(-Q(d)/x**2+Q(0)/(x-d)**2)

    def col(z, n=0):
        return [Q(z, n), -s.factorial(n+1)/(d-z)**(n+2),
                -s.factorial(n+1)/(x-z)**(n+2)]

    def rd(n):
        return -det([col(a, n), col(a), col(0)])

    k = -(a-d)**4*(a-x)**4/(a*a*(d-x)**4)
    ky = k*(3/(a-d)+4/(a-x)-2/a)
    gd = double(k, ky, rd(1), rd(2))
    eq(ga + gd, i*(1-3*x*x)/(x*x*(1+x*x)))
    return s.cancel(2/(8*i)*(10*m+ga+gd))


tr2 = projected()
charge2 = projected(True)
eq(tr2, -R(3, 2)/x**2+1/(1+x*x))
eq(charge2, -tr2)
print('A.27 exact translation (per component), gauge densities per dx:', tr2, charge2)

# Cubic side. x=tan u, r the local radius at the fixed point 0.
# Compare the two c contractions rather than discarding the b0 term.
xb = 2*b/(1-b*b)
r = 2*b/(1+b*b)
eq(r.diff(b)/(r*xb.diff(b)), 1/(xb*(1+xb**2)))
k0 = -(a-d)*a*a*d*d/((y-a)*(y-d)*y**2)
k1 = (a-d)*a*(a-x)*d*(d-x)*(-x)/((y-a)*(y-d)*y*(y-x))
eq(1-k1/k0/(x*(1+x*x)), -x/(y-x))
print('Dual b0 term and cubic collar radius: PASS')

# Two U insertions. The matter contribution is the determinant with
# eta(a),eta(d),dxi(0),dxi(x). Reflection exchanges the two X(c eta).
j = 2*x/(1+x*x)
bc = -2*x+j*x*x
superghost = (a*d*(a-x)*(d-x))**2/(a-d)/x**4
m = s.cancel(bc*superghost/(a-d)*(1/a**2/(d-x)**2-1/(a-x)**2/d**2))
eq(m, 2*i/(x*x*(1+x*x)))


def aux_ghost(w):
    # X(y) c eta(w), with X Lambda collapsed to the identity at -w.
    base = -(w-x)*w**2*x**2/(y**2*(y-x))
    k = (base.diff(x)-j*base)*y**4*(y-x)**4/x**4
    r = 1/h**2/(w-x)**2-1/(h-x)**2/w**2
    return double(k.subs(y,w), k.diff(y).subs(y,w),
                  r.diff(h).subs(h,w), r.diff(h,2).subs(h,w), w)


ga, gd = aux_ghost(a), aux_ghost(d)
eq(ga, -2*i*(1+2*x*x)/(x*x*(1+x*x)))
eq(ga, -gd)
u1 = s.cancel(8*m/(16*i))
u2 = s.cancel((10*m-ga+gd)/(16*i))
eq(u1, 1/(x*x*(1+x*x)))
eq(u2-u1, 1/(2*x*x))
print('Auxiliary exact densities per dx:', u1, u2)

# x=tan u. Integral of dx/x^2 is H, dx/(1+x^2) is D.
L, D, H = s.symbols('L D H', positive=True)
x0 = xb.subs(b, 1/(2*L))
eq(2/x0, 2*L-1/(2*L))
assert s.limit(s.pi-4*s.atan(1/(2*L)), L, s.oo) == s.pi
rows = [(-10*H+4*D, H, H-D), (-15*H+10*D, 3*H/2-D, 3*H/2-D)]
for row in rows:
    print('Position, rigid, auxiliary in S units through constant:',
          tuple(v.subs({D:s.pi, H:2*L}) for v in row))
# The marked Gaussian. Its unmarked source and a shift must be carried together.
K, T, p, k, j, gamma, eta = s.symbols('K T p k j gamma eta')
def gaussian(p, k, j):
    return j-k/(2*K)+T*p/K
eq(gaussian(p-K*eta, k+2*K*gamma, j+gamma)+T*eta, gaussian(p,k,j))
print('Marked auxiliary shift and rescaling: PASS')
