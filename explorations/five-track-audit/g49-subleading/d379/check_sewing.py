"""Finite mixed collar of SEWING.md. Python + SymPy. No string fit."""
from functools import lru_cache
import sympy as s


def zero(M):
    return all(x.expand() == 0 for x in M)


def pf(K):
    """Exterior top coefficient, even dimension. Entries commute."""
    assert zero(K.T+K)

    @lru_cache(None)
    def recurse(I):
        if not I:
            return 1
        i = I[0]
        return sum((-1)**(k-1) * K[i, I[k]] *
                   recurse(I[1:k] + I[k+1:])
                   for k in range(1, len(I)) if K[i, I[k]] != 0)
    return s.expand(recurse(tuple(range(K.rows))))


def ramond():
    # A = x.Sigma, B = x.SigmaBar. SWY A.6, A.7.
    x = s.symbols('x0:6')
    h = sum(t*t for t in x)

    def tensor(i, j):
        if max(i, j) < 3:
            return sum(s.LeviCivita(i,j,k)*(x[k]+s.I*x[k+3]) for k in range(3))
        if i == j:
            return 0
        k = min(i,j)
        return (1 if i == 3 else -1)*(x[k]-s.I*x[k+3])

    A = s.Matrix(4,4,tensor)
    B = A.subs({t:-t for t in x[:3]})
    H, M, N = 2*s.I*A, B/2, A/2
    assert zero(H*(-s.I*M)-h*s.eye(4))
    # K_BV= P x R - R x P. One b_0 on slot two gives -i M on P x P.
    # Check Q_total b_0 K_BV = h K_BV in all (C,E) components.
    Pq = (-h*s.eye(4)).row_join(N)
    dual = s.I*M.row_join(-s.eye(4)/4)
    bK = -s.I*M
    assert zero(bK*Pq-h*dual)
    assert zero(Pq.T*bK+h*dual.T)
    # Differentiated seam includes changes of Q and of the pair itself.
    for t in x:
        assert zero(bK.diff(t)*Pq+bK*Pq.diff(t)-2*t*dual-h*dual.diff(t))
    assert not zero(bK*Pq.diff(x[0]))
    # Nontrivial full 16-dimensional Berezin test. Bar w contracted via epsilon.
    d,c = s.symbols('d c')
    fixture = dict(zip(x,(1,-1,2,3,1,-2)))
    H = H.subs(fixture)
    K = s.zeros(4).row_join(H).col_join((-H.T).row_join(s.zeros(4)))
    for u,v in ((1+2*s.I,-3+s.I),(2,0)):
        spin = s.Matrix([[u,v],[-s.conjugate(v),s.conjugate(u)]])
        X = -s.I*s.kronecker_product(spin,s.eye(4))
        induced = (X.T*K.inv()*X).applyfunc(s.expand)
        assert zero(K.inv()*h.subs(fixture) -
                    s.zeros(4).row_join(bK.subs(fixture)).col_join(
                    bK.subs(fixture).row_join(s.zeros(4))))
        # Odd characteristic of the heat lift. Variation of the entire
        # exponent is one short and two endpoint terms, including signs.
        O = K.row_join(X).col_join((-X.T).row_join(s.zeros(8)))
        U = s.zeros(16)
        U[:8,8:] = -h.subs(fixture)*K.inv()*X/2
        derivative = U.T*O+O*U
        assert zero(derivative[:8,:8])
        assert zero(derivative[:8,8:]+h.subs(fixture)*X/2)
        assert zero(derivative[8:,8:]-h.subs(fixture)*induced)
        full = K.row_join(d*X).col_join((-d*X.T).row_join(c*induced))
        R = s.expand(u*s.conjugate(u)+v*s.conjugate(v))
        answer = pf(full)
        assert (answer-R**4*(d*d+c)**4).expand()==0
        assert s.diff(answer,c).subs({c:0,d:1}) == 4*R**4
        assert s.expand(answer.subs(c,1-d*d)) == R**4
        assert s.expand(answer.subs(c,d*d-1)-R**4) != 0


def ns():
    w0,w1,u0,u1,t,a = s.symbols('w0 w1 u0 u1 t a')
    j,k,l = s.symbols('j k l')
    T = s.Matrix([[l,j-s.I*k],[j+s.I*k,-l]])
    w, u = s.Matrix([w0,w1]),s.Matrix([[u0,u1]])
    R = (u*w)[0]
    z = (u*T*w)[0]
    J2 = j*j+k*k+l*l
    # Direct complex heat contraction of R^4 exp(tR+z) with t=i b/4
    F = t*R+z
    tot = 0
    for v,b in zip(w,u):
        der = R**4*s.diff(F,v)+s.diff(R**4,v)
        tot += s.diff(der,b)+der*s.diff(F,b)
    expected = 20*R**3+R**4*(2*t+(t*t+J2)*R+2*t*z)+8*R**3*F
    assert s.expand(tot-expected) == 0
    # t = i b/4, variance -2a, means from the normalised shifted Gaussian
    avg = s.cancel(expected/R**4)
    avg = avg.subs(t,-2*a*R) - a*s.diff(avg,t,2)
    assert s.cancel(avg-(20/R-22*a*R+4*a**2*R**3+8*z/R-4*a*R*z+J2*R)) == 0


def lift():
    # Keep the four coefficients of the Y coupling independent.
    w0,w1,u0,u1,a,h,t = s.symbols('w0 w1 u0 u1 a h t')
    w,u = s.Matrix([w0,w1]),s.Matrix([[u0,u1]])
    j=s.symbols('j0:3')
    l=s.Matrix(s.symbols('l0:2'))
    r=s.Matrix([s.symbols('r0:2')])
    pauli=(s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1))
    T=sum((b*S for b,S in zip(j,pauli)),s.zeros(2))
    R=(u*w)[0]
    Y=(u*l+r*w)[0]
    for g in (t*R,-a*R**2):
        I=g+(u*T*w)[0]+Y
        def V(f):
            return sum((s.diff(I,x)*s.diff(f,y)+s.diff(I,y)*s.diff(f,x))/2
                       for x,y in zip(w,u))
        div=sum(I.diff(x,y) for x,y in zip(w,u))
        assert s.expand(div-(2*t if g==t*R else -6*a*R))==0
        direct=sum(I.diff(x,y)+I.diff(x)*I.diff(y)
            -h*(x*I.diff(x)+y*I.diff(y))/2 for x,y in zip(w,u))
        assert s.expand(div+V(I-h*R)-direct)==0
        if g == -a*R**2:
            for b,S in zip(j,pauli):
                W=(u*S*w)[0]
                assert s.expand(V(W)+2*a*R*W-b*R-(u*S*l+r*S*w)[0]/2)==0


def rows():
    n,R,h,a = s.symbols('n R h a',positive=True)
    p = 4+2*n
    short = (20+16*n+2*n*(2*n+1))/R-(22+8*n)*a*R+4*a*a*R**3
    long = -h*(p-2*a*R*R)
    f = R**p*s.exp(-a*R**2)
    assert s.simplify(s.diff(R**2*s.diff(f,R)*s.exp(-h*R),R)
                      - R*s.exp(-h*R)*f*(short+long)) == 0
    # Divide by sqrt(a) m_n. hR and aR^2 are independent gamma variates.
    shortrow = (20+16*n+2*n*(2*n+1))/(n+1)-(22+8*n)+4*(n+2)
    longrow = -3*p/(n+1)+6
    assert s.cancel(shortrow-6/(n+1)) == 0
    assert s.cancel(shortrow+longrow) == 0
    def delta(expr):
        return s.simplify(sum(fac*expr.subs(n,i) for i,fac in enumerate((1,-2,1))))
    assert delta(shortrow)==2
    assert delta(12/(n+1))==4
    assert delta(2*n*(2*n+1)/(n+1))==s.Rational(2,3)
    assert delta(2*(p-2)/s.factorial(n+1)/s.E) == -2/s.E
    # Exact adjacent shifts for the two NS source eigenvalues, before E integration.
    d2,q,B = s.symbols('d2 q B')
    G = (1-q*B)**(-1)
    assert s.cancel((G/(h-d2*B*G)).subs(d2,1-h*q)-1/(h-B)) == 0


if __name__ == '__main__':
    ramond()
    ns()
    lift()
    rows()
    print('PASS: displaced BRST seam, R Pfaffian, NS and exceptional contacts, '
          'all rows, moving edge and wrong-sign controls.')
