"""Check the inverse and width identities of equivalence.md (Python 3 and SymPy)."""
import sympy as s


def zero(q):
    assert s.simplify(q) == 0, q


def compatibility():
    t, x, k = s.symbols("t x k")
    a, R = s.Function("a")(t), s.Function("R")(t,x)
    H = a.diff(t)/a
    W = a*R.diff(t) - a.diff(t)*R
    E = R.diff(t,2) - R*a.diff(t,2)/a
    L = (R.diff(t,x) - H*R.diff(x))/a
    G = R.diff(x,2)/a**2 - H*R.diff(t) + (H**2+k/a**2)*R
    check = ((L/W).diff(x)-(a*G/W).diff(t)+a**2*(L**2-G*E)/W**2
             -H*a*E/W - H.diff(t)+k/a**2)
    zero(check)
    zero(W.diff(t)-a*E)
    zero(W.diff(x)-a*a*L)
    zero((R/a).diff(x,2)+k*R/a-H*W-a*G)
    # Reconstruction from two null contractions and the wave coefficient.
    n1,n2,tr = E+G+2*L,E+G-2*L,G-E
    zero((n1+n2-2*tr)/4-E)
    zero((n1+n2+2*tr)/4-G)
    zero((n1-n2)/4-L)


def width():
    T,X,H,A,B = s.symbols("T X H A B", positive=True)
    a = s.exp(H*T)
    R = (A/a + a*(B-A*(H*X)**2))/H
    # Obtain the radial connection from the metric.
    g = s.diag(-1,a*a)
    z = [T,X]
    def gamma(i,j,k):
        return sum(g.inv()[i,p]*(g[p,j].diff(z[k])+g[p,k].diff(z[j])
                               -g[j,k].diff(z[p]))/2 for p in range(2))
    Hess = s.Matrix(2,2,lambda i,j:R.diff(z[i],z[j])-sum(
        gamma(k,i,j)*R.diff(z[k]) for k in range(2)))
    for e in Hess+H**2*R*g:
        zero(e)
    zero((g.inv()*Hess).trace()+2*H**2*R)
    zero(-R.diff(T)**2 + (R.diff(X)/a)**2+H**2*R**2-4*A*B)
    Z = a*H*X
    zero(a*(R.diff(T)-R.diff(X)/a)/A - (B*a*a/A-(1-Z)**2))
    zero(a*H*R/A-(1-Z**2+B*a*a/A))
    # Independent check using the warped sectional curvatures.
    r,c = s.symbols("r c",positive=True)
    f = c-H**2*r**2
    q = 1-(r*f).diff(r)
    zero(q-1+c-3*H**2*r**2)
    zero(-q.diff(r)/(2*r)+3*H**2)
    zero(-f.diff(r,2)-4*f.diff(r)/r+2*(1-f)/r**2 -12*H**2-2*(1-c)/r**2)
    # Check full-curvature and monopole examples, arbitrarily close to the edge.
    for delta in [s.Rational(1,2),s.Rational(1,1000),s.Rational(1,10**9)]:
        for C in [0,s.Rational(1,2),1]:
            # a_f=10, H=1. Maxima of both upper-bound terms occur at the final edge.
            cA = 10/delta
            cB = C/(4*cA)
            assert (1-delta)**2-1 < cB*100/cA < delta**2


if __name__ == "__main__":
    compatibility()
    width()
    print("normalised Hessian, integrated-error identity, sharp width and stresses: OK")
