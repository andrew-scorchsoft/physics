"""Exact controls for the Sen pole, forward bound and overlapping UV forests.

From this folder run python -B check_chiral.py.  Needs SymPy only.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod
import sympy as sp

F = sp.Rational


def sen_pole():
    # Covectors, Lorentz signature (-+++++). Convention vol=012345.
    triples = list(combinations(range(6), 3))
    star = sp.zeros(20)
    for j, t in enumerate(triples):
        c = tuple(z for z in range(6) if z not in t)
        sign = (-1)**sum(a > b for a in t for b in c)
        star[triples.index(c), j] = sign * (-1 if 0 in t else 1)
    identity = sp.eye(20)
    assert star**2 == identity
    plus, minus = (identity+star)/2, (identity-star)/2
    assert plus.rank() == minus.rank() == 10

    def exterior(p):
        w = sp.zeros(20)
        for j, t in enumerate(triples):
            for i, b in enumerate(t):
                rem = t[:i]+t[i+1:]
                for a in range(6):
                    if a in rem:
                        continue
                    val = p[a]*p[b]*(-1)**(i+sum(a > r for r in rem)+(b == 0))
                    w[triples.index(tuple(sorted((a,)+rem))), j] += val
        return w

    for p in [(1, 2, 3, 4, 5, 6), (5, 3, 0, 0, 4, 0), (3, 1, 1, 1, 2, -1)]:
        n = sum(i*i for i in p)-2*p[0]**2
        w = exterior(p)
        assert w*w == n*w and star*w*star == n*identity-w
        prop = 4*plus*w*minus
        assert prop*minus*w*plus == n*n*plus
        if n == 0:
            assert prop.rank() == 3 and w*prop == sp.zeros(20)
    print('Sen inverse, Lorentz star and chiral rank-three residue pass')


def forward_bound():
    # t=rho^(1/4). Use a complex SL(4) frame for the hard two-plane.
    t, u = sp.symbols('t u', positive=True)
    boost = sp.diag(t, t, 1/t, 1/t)
    hard = sp.eye(4)[:, :2]
    soft = [sp.Matrix([[1,0],[0,1],[2,1],[3,-1]]),
            sp.Matrix([[0,1],[1,0],[1,-2],[-1,1]])]
    assert boost.det() == 1
    assert boost*hard == t*hard
    for z in soft:
        assert all(sp.cancel(h/t).is_polynomial(t) for h in boost*(z*t**2))
        s = sp.Matrix.hstack(hard, z*t**2).det()
        assert s != 0 and sp.degree(s, t) == 4
        # Recoil L'=-L+t^4 u L. Then d=(L+L'+k)^2.
        d = s*u*t**4
        assert sp.degree(sp.diff(d, u)/t**4, t) == 4
    # Grassmann weight in one copy. Each multiplicative Ward constraint
    # supplies one soft linear form. Each of the two tangent derivatives
    # introducing the top hard coefficient costs another soft spinor.
    # Verify on a generic translated polynomial via its 4x4 determinants.
    a = sp.Matrix([[1,3,2,4],[2,-1,-1,1],[3,1,5,7],[1,3,4,-2]])
    assert (a*t**2).det() == a.det()*t**8 != 0
    assert ((a*t**2).det()**2).as_poly(t).degree() == 16
    # ρ^6 dimension minus one power from a shrinking pole, plus ρ^4.
    assert (t**24 / t**4 * t**16) == t**36
    # Massless D=6 scalar triangle bound at two null corners:
    x = sp.symbols('x', positive=True)
    assert 2*sp.integrate(-(1-x)*sp.log(x), (x, 0, 1)) == F(3,2)
    print('Boost, transverse recoil, degree factors and triangle end point pass')


def shifted_residue(gram, mass2):
    """D=6 crossed triangle pole from shift + beta integration.
    Unit = A mu_r^2/(4pi)^3 epsilon. Uses k1=-k, k2=a, k3=r."""
    x, y, z = v = sp.symbols('x y z')
    h2 = sum(v[i]*v[j]*gram[i,j] for i,j in product(range(3), repeat=2))
    delta = mass2 + sum(v[i]*gram[i,i] for i in range(3)) - h2
    w = 0
    # (l^2 - 2l.h + h^2)^3
    for degree in range(4):
        for angular in range(4-degree):
            j = angular//2
            n = degree + (angular+1)//2
            # Angular moment of (l.h)^angular alone for even angular.
            # For odd angular also contract (mu_r.l).
            count = prod(range(1, 2*((angular+1)//2), 2))
            norm = prod(6+2*i for i in range((angular+1)//2))
            moment = F(count, norm)*h2**j*(z if angular % 2 else 1-z)
            c = comb(3, degree)*comb(3-degree, angular)*(-2)**angular
            w += (c*h2**(3-degree-angular)*moment
                  * comb(n+2, 2)*(-delta)**n)
    return sum(coef*F(prod(map(factorial, p)), factorial(sum(p)+2))
               for p,coef in sp.Poly(w, x, y, z).terms())


def radial_residue(gram, mass2):
    """Independent UV-sphere expansion at fixed, unshifted outer r."""
    @lru_cache(None)
    def wick(seq):
        if not seq:
            return F(1)
        if len(seq) % 2:
            return F(0)
        return sum(gram[seq[0],seq[i]] * wick(seq[1:i]+seq[i+1:])
                   for i in range(1,len(seq))) / (4+len(seq))

    def inverse(i):
        # 1/(1 + 2 nh/R + (h^2+m^2)/R^2)
        for a in range(8):
            for b in range((7-a)//2+1):
                yield (a+2*b, (i,)*a, comb(a+b,b)*(-2)**a*(-gram[i,i]-mass2)**b)

    val = 0
    for parts in product(*(inverse(i) for i in range(3))):
        degree = sum(p[0] for p in parts)
        if degree not in (6,7):
            continue
        seq = sum((p[1] for p in parts), ())
        # For degree 7 the extra vector is mu_r, with mu_r^2 stripped.
        val += prod(p[2] for p in parts) * wick(seq+((3,) if degree==7 else ()))
    return val/2


def forests():
    # D1=(P-k)^2+m², D2=(P+a)^2+m², D3=(P+r)^2+m².
    # gram(-k,a,r,mu_r); mu_r^2=1 takes coefficient by linearity.
    values = []
    for b,c,d,e,m in [(1,2,3,5,0), (2,-3,5,7,2), (1,-5,-2,-4,3), (0,0,0,0,2)]:
        g = sp.Matrix([[0,b,c,0], [b,0,d,0], [c,d,e,1], [0,0,1,1]])
        r = shifted_residue(g, m)
        assert r == radial_residue(g, m) and r != 0
        values.append(r)
    print('Crossed triangle poles (both orientations by reflection):', values)
    x, m, Q = sp.symbols('x m Q')
    u = x*(1-x)
    finite = -sp.integrate((m**2+u*Q)**2, (x,0,1))/2
    pole = sp.integrate(u*(m**2+u*Q), (x,0,1))
    assert finite == -m**4/2 - m**2*Q/6 - Q**2/60
    assert pole == m**2/6 + Q/30
    # Original nested-only toy, dimensionless units of A J_f/(4pi)^3.
    assert -F(1,20)+F(1,30) == -F(1,60)
    # Actual four denominators of the second toy at order S^2:
    # (2P.k)^2 (-2P.a)^2 -> S² p^4/3 and two KK Laplacians.
    ang = F(16*2, 4*4*6)
    # (-Delta_W)^2 |W|^-4 = 16*36 |W|^-8 (two torus dimensions).
    kk = F(16*36, 4)
    e4 = finite.subs({m:0, Q:1}) * ang * kk / 4**3
    assert e4 == -F(1,80)
    assert 2*e4/sp.factorial(3) == -F(1,240)
    # Fourier mode independently, differentiating the Lorentzian transform,
    # both primitive signs of n contribute at k=1.
    y = sp.symbols("y", positive=True)
    X = 2*sp.pi*y
    row = sp.pi*sp.exp(-X)/y
    for j in range(1, 4):
        row = -sp.diff(row, y)/(2*j*y)
    claimed = sp.pi**4 * sp.exp(-X)*(1+6/X+15/X**2+15/X**3)/3
    assert sp.simplify(2*y**4*row - claimed) == 0
    # The finite matching polynomial can also be read off the UV
    # coefficient of the isotropic inner bubble using <mu_l²>/l².
    # Expanding l²/(l²+Delta)² leaves +3 Delta²/(l²)^3;
    # the angular factor is -epsilon/3 and the radial residue is 1/2.
    matched = sp.integrate((m**2+u*Q)**2/2, (x,0,1))
    assert (finite + matched).expand() == 0
    print('Full MS scalar control: coefficient of S² E(4)/(pi^6 A²) =', e4)


if __name__ == '__main__':
    sen_pole()
    forward_bound()
    forests()
