"""Exact certificate for the two C^2 splines in the accompanying note.

Run with Python 3.10+ and SymPy. Every comparison uses rationals.
Printing a decimal never feeds a result back into a sign test.
"""
from math import comb, factorial
from sympy import Poly, Rational as R, symbols, linear_eq_to_matrix, QQ

if not __debug__:
    raise RuntimeError("Enable Python assertions for certificate checks")

b, c0, A, y, w = symbols("b c0 A y w")
a, charge2, g, cross = R(1, 1000), 18, R(3, 25), 500000
s = 8*a
d = 1 - a*b**2
hs = [R(1), R(197, 200)]
knots = [R(17, 25)+i*R(4, 75) for i in range(6)]
# Rounded starting values from a linear feasibility search. Four entries
# (c0, A, y, w) come from four exact endpoint equations.
ys = [[R(v, 1000) for v in (-10900,57136,-62010,2715,1866,1607)],
      [y,w,R(-8970,1000),R(48022,1000),0,0]]


def primitive(c):
    return Poly(b**2*d*c, b).integrate()


def profiles():
    eqs, pieces = [], []
    for h, coeff in zip(hs, ys):
        c = c0 - charge2*b + A*b**3
        f = 1 - primitive(c).as_expr()
        cells = []
        for left, right in zip([0]+knots, knots+[h]):
            if left:
                dc = coeff[knots.index(left)]*(b-left)**3
                p = primitive(dc)
                c += dc
                f += p.eval(left) - p.as_expr()
            cells.append((left, right, c, f))
        pieces.append(cells)
        eqs.extend([c.subs(b,h)-g, f.subs(b,h)])
    variables = [c0,A,y,w]
    mat, rhs = linear_eq_to_matrix(eqs, variables)
    sol = dict(zip(variables, mat.inv()*rhs))
    rows = [[(l,r,Poly(c.subs(sol),b,domain=QQ),Poly(f.subs(sol),b,domain=QQ))
             for l,r,c,f in cells] for cells in pieces]
    return sol, rows


def certify(p, l, r, depth=0):
    # Convert from powers of b to powers of (b-l)/(r-l), then Bernstein.
    v = p.compose(Poly(l+(r-l)*b, b, domain=QQ))
    n = v.degree()
    low = min(sum(v.nth(j)*R(comb(k,j),comb(n,j)) for j in range(k+1))
              for k in range(n+1))
    if low > 0:
        return low
    assert depth < 10, (l,r,float(low))
    mid = (l+r)/2
    return min(certify(p,l,mid,depth+1),certify(p,mid,r,depth+1))


def check(sol, rows):
    D, x = (Poly(expr,b,domain=QQ) for expr in [d,b])
    dp = D.diff()
    zpp = 2*(3*sol[A]/charge2-a)/s
    assert sol[c0] > 0 and zpp > 0
    print('c0, A, y, w',*[float(sol[key]) for key in (c0,A,y,w)])
    for h, cells in zip(hs, rows):
        minima = {}
        for l,r,C,F in cells:
            u = -C.diff()
            assert F.diff() == -x*x*D*C
            # The final piece has a simple horizon. C is decreasing.
            assert C.eval(r) >= g and F.eval(r) >= 0
            # d^3 M, d^2 (e^2)' and d^6 u C times the Schur bound.
            M = s*((x*F).diff()*D-2*x*F*dp-x*x*F*D)
            M -= (s/2)*D*((x*x*C).diff()*D-x*x*C*dp)
            M -= 2*x*u.diff()*D**3
            e2p = s*(2*x*D-x*x*dp)
            L = M*D**3*u*C - x*x*(D*u.diff()-dp*u)**2*D**4*C
            L -= x*(s**2/4)*u*((D+s/4)*F+x*C*D**2)**2
            # d^2 times a polynomial lower bound for W_perp. Only
            # the first cell requires division by b^2 at the boundary.
            spectator = (x*C-x*x*u*(zpp/2)+2*cross*s*D)*D**2-2*a*F
            spectator = spectator*x*x+2*(F-D**2)*D
            if not l:
                spectator = spectator.exquo(x*x)
            for name, p in [('u',u),('Schur',L),('Hessian',M-(g/2)*e2p*D),
                            ('spectator',spectator)]:
                bound = certify(p,l,r)
                minima[name] = min(minima.get(name,bound),bound)
        assert C.eval(h)==g and F.eval(h)==0
        # Lower bound for the rescaled thermal determinant times 4Q^2/C0.
        muQ = sol[c0]-g
        eh2 = h*h*s/D.eval(h)
        lower = muQ+h*u.eval(h)-g*eh2/2-muQ**2/sol[c0]
        assert lower > 0
        print('h =', h, {name:float(v) for name,v in minima.items()},
              'thermal margin',float(lower))
    # Lower Darboux sum on the common early segment.
    F = rows[0][0][3]
    step = knots[0]/512
    bound = sol[c0]*step*sum(t*t*D.eval(t)/F.eval(t)
                             for t in (i*step for i in range(512)))
    assert bound > R(139,50)
    assert sum(R(27,10)**j / factorial(j)
               for j in range(12)) > R(100,7)
    print('s at the first knot >',float(bound), 'area gap',hs[1]**-2-1)


if __name__ == '__main__':
    check(*profiles())

