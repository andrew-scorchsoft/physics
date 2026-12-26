"""A low-momentum argument for the two planar branches.

Run python low_k.py with Python 3, NumPy, SymPy, finite_k.py and high_k.py
on the import path. No files are written. The exact checks are a symbolic
identity and a rational Bernstein certificate. Comparisons with the numerical
implementation in high_k.py are independent checks of transcription.

Statement and assumptions
-------------------------
Use the symmetric master equations W in high_k.reduced_matrix, in the
order scalar, electric, gravitational. Assume the necessary Robin matrix
R from finite_k.py, a flat-boundary source-free problem, and the two exact
backgrounds in pair.py. The proof takes these equations and endpoint
conditions as input. It does not derive the boundary conditions. The
active scalar reduction at k=0, which is checked separately by active.py,
is also used. All b derivatives below increase towards the horizon.

For each branch there is k0>0 such that for 0<k<k0 the form

    Q = psi(0)^* R psi(0) + integral [v |psi_b|^2 + psi^* W psi] db

is strictly positive on nonzero smooth test functions with regular boundary
traces and finite energy, bounded or decaying at the horizon. In particular
there is no growing ingoing mode there. Such a mode would decay as z tends
to infinity and would satisfy Q=omega^2 integral |psi|^2/v db. The proof
gives no numerical k0, no overlap with a finite grid, no frequency gap,
and no statement about other boundary conditions.

Square completion
-----------------
Use L=k^2, S=p^2 with p=phi_b>0, T=4/Z=t^2, l=Z_phi/Z, and

    D=L+b C q,  U=b-p_b/p,  P=b^2 S C/2-2b C_b+2C,
    M=(b v S)_b-b^2 v S-P_b.

Here D is the momentum denominator in high_k.py, not v S. All input
fields are smooth on [0,1], q,C,p,t>0, v/(1-b)>0 with a removable
horizon limit. The matrix Y/v has rows

    ( U,             -b k t p/(2D),   L p/(2D) )
    (-b k t p/(2D),   p l/2-b T/D,    k t/D    )
    ( L p/(2D),        k t/D,          C q/D   ).

For every fixed k>0 it gives Y(0)=-R and Y(1)=0. Integrate by parts to
obtain the sum of v |psi_b+(Y/v)psi|^2 and psi^* [W+Y_b-Y^2/v] psi.
It suffices to consider real fields. Introduce at fixed k

    x=psi_0/p,  y=k psi_1,  beta=L psi_2,  g=(beta-b t y)/D.

The derivative part is exactly

    v S (x_b+b x+g/2)^2
    + v/L   (y_b+p l y/2+t g-L b t S x/(2D))^2
    + v/L^2 (beta_b+C q beta/D+L t y/D+L^2 S x/(2D))^2.

The algebraic part is

    (M+E)x^2 + y^2/q + D g^2/q
    - 2 b t l p x y/q - b S [v-b C+L S v/(4D)] x g,

with E as in symbolic_identity(). The only negative term in E is
-L b^3 C S^2/(2D), bounded below by -L b^2 S^2/(2q). Since p_b>=0
and b^2 S<1 on both backgrounds, E>=0. The homogeneous scalar input is
S Wa - p(v p_b)_b = -P_b, Wa being the fixed-charge k=0 potential in
finite_k.profile. Thus S[Wa+(vU)_b-v U^2]=M.

Compactness argument
--------------------
Suppose for contradiction that k decreases to zero along a sequence with
Q<=0. Normalise integral n db=1 for n=x^2+y^2+D g^2. These are k-dependent
variables. No uniform bound on the original master fields is assumed.
After dropping E the algebraic density A is bounded in absolute value by
a fixed multiple of n, since D>=b C q and L/D<=1. Moreover A>=c n for
some c>0 on [0,b0] independent of k: M>0 uniformly by the Bernstein test,
and the two mixed coefficients in (x,y,sqrt(D)g) are O(b), O(sqrt(b)).
The derivative squares therefore have bounded integrals.

On each fixed [delta,1], delta>0, D is bounded above and below for small k.
Thus x,y,beta are bounded in L^2 and their derivatives are bounded in
L^2(v db) by the three squares. This implies strong L^2 compactness there:
on subintervals away from 1 use ordinary one-dimensional compactness.
Cauchy-Schwarz from an interior point gives the uniform bound
|u(b)|^2 <= const_delta (1+|log(1-b)|) near 1 because v~gamma(1-b).
It makes the horizon tails uniformly small in L^2. Take a common diagonal
subsequence. The expression for g gives strong convergence of g as well
on each such interval. Denote limits by the same letters.

The last two derivative brackets tend to zero in L^2(v db), so their
distributional limits on (0,1) vanish. The last first gives beta_b+beta/b=0.
But integral beta^2/b is finite: by the limiting norm bound (at most 1),
beta=b C q g+b t y and integral (y^2+b C q g^2) is finite. Thus beta=0.
Consequently g=-t y/(C q), and y_b+p l y/2+t g=0. Using t_b/t=-p l/2
and C_b=-T/q gives

    y=lambda t/C,    g=-lambda d,    d=-C_b/C^2.

The limiting algebraic density with E discarded becomes

    M x^2 + lambda B x + lambda^2 (d+b C d^2),
    B=b d [2 C (log T)_b + S(v-b C)].

The exact certificate below gives d+b C d^2-B^2/(4M)>1/10-3 b^8/5.
After completing the square its integral is therefore at least lambda^2/30,
and is strictly positive also when lambda=0 and x is nonzero.

Finally let N be the integral of the limiting n, with D replaced by b C q.
For any delta<b0 the original forms are bounded below by c times the mass
on [0,delta] plus the integral of A on [delta,1]. Pass to the limit first
at fixed delta, then let delta decrease to zero. This gives

    liminf Q >= c(1-N) + integral [limiting algebraic density] db > 0.

Indeed N<=1, and if N=1 the limiting fields cannot all vanish. This also
covers concentration at b of order k^2. The contradiction proves existence
of the asserted interval, without substituting k=0 in a singular Robin
condition or inferring positivity between a finite set of numerical samples.
"""
from math import comb
import numpy as np
import sympy as sp

from finite_k import a, b, base_C, base_f, den, profile, robin
from high_k import reduced_matrix


R = sp.Rational


def certificate(eps):
    """Clear denominators with den^8 C^4 and use only rational polynomials."""
    def poly(expr):
        return sp.Poly(expr, b, domain=sp.QQ)

    delta, X, f = map(poly, (den, b, base_f))

    def derivative(F, power):
        # Numerator of (F/delta^power)' at denominator delta^(power+1).
        return delta*F.diff()-power*delta.diff()*F

    # Numerators of C,S at denominator delta, of -C_b,vS,P at delta^2.
    c = poly(base_C)*delta+eps*f*X**3
    S = poly(4*a)+4*eps*delta*X**4
    w = -derivative(c, 1)
    vs = f*S
    P = X**2*S*c*R(1, 2)+2*X*w+2*c*delta
    M = derivative(X*vs, 2)-X**2*vs*delta-derivative(P, 2)
    # M here is delta^3 times the physical M. Bnum = delta^4 C^2 B.
    # T=q*(-C_b), (log q)_b=b S/4.
    Bnum = X*(2*c*(derivative(w, 2)+w*X*S*R(1, 4))+w*S*(f-X*c))
    target = R(1, 10)-R(3, 5)*X**8
    cleared = 4*M*(w*c**2*delta+X*c*w**2-target*c**4*delta)-Bnum**2
    for name, F in [('M', M), ('Schur', cleared)]:
        n = F.degree()
        coeff = [sum(F.nth(j)*R(comb(i, j), comb(n, j)) for j in range(i+1))
                 for i in range(n+1)]
        assert min(coeff) > 0
        print(eps, name, 'degree', n, 'minimum Bernstein coefficient', min(coeff))
    assert 4*a/(1-a/2)+4*eps < 1


def symbolic_identity():
    """Reproduce the regular JRR matrix symbolically and complete the square."""
    x, v, q, p, pb, pbb, C, t, l, lb, k, W0 = sp.symbols(
        'x v q p pb pbb C t l lb k W0', real=True)
    S, L, T, z = p*p, k*k, t*t, 1/q
    theta = x*C*q
    D = L+theta
    vb = x*S*v/4-x*x*C
    derivatives = ((x, 1), (v, vb), (q, x*S*q/4), (p, pb), (pb, pbb),
                   (C, -T/q), (t, -p*l*t/2), (l, lb))

    def db(expr):
        return sum(expr.diff(u)*du for u, du in derivatives)

    G = db(v*p)
    h = x*G-2*v*p
    WK = db(-v*p*l/2)+v*(p*l/2)**2
    Zeta = 2-x*x*S/2
    W = sp.zeros(3, 3)
    W[0, 0] = W0+z*L+p/(4*D**2)*(
        2*L*v*p*x*x*T-4*theta*D*h-v*p*theta**2*Zeta+4*v*p*L**2
        -2*theta*D*p*(2*v+x**3*C))
    W[0, 1] = W[1, 0] = -k*t/(4*D**2)*(
        -4*v*p*x*x*T-4*D*h+4*z*D*D*x*l+2*D*v*x*S*l
        -2*v*p*(theta*Zeta+2*theta+6*L))
    W[0, 2] = W[2, 0] = L/(4*D**2)*(
        -4*v*p*x*T-4*D*G+2*v*p*C*q*(2+x*x*S/2))
    W[1, 1] = (z*L+WK-2*v*x*p*l*T/D
               +T*(z*x*x*(L**2-theta**2)+2*v*T*x*x+v*L*(2+x*x*S/2))/D**2)
    W[2, 2] = (z*L+2*L*v*T/D**2+v*S*L**2/(2*D**2)
               +2*v*q*q*C*C/D**2-v*S/4+x*C*(1-2*L/D))
    W[1, 2] = W[2, 1] = -k*t/D**2*(
        2*v*x*T-theta*(2*v/x+z*x*theta)+v*x*L*S/2-D*v*p*l+z*x*L**2)

    U = x-pb/p
    Y = v*sp.Matrix([
        [U, -x*k*t*p/(2*D), L*p/(2*D)],
        [-x*k*t*p/(2*D), p*l/2-x*T/D, k*t/D],
        [L*p/(2*D), k*t/D, C*q/D],
    ])
    change = sp.Matrix([[p, 0, 0], [0, 1/k, 0], [0, x*t/L, D/L]])
    Wa = W0-x*x*db(v*S/x)/2
    M = S*Wa-p*db(v*pb)+db(x*v*S)-v*x*x*S
    E = S*(L/q+L*p/(8*D**2)*(
        -4*C*x**3*p*D+8*x*pb*v*D+x*x*L*p**3*v+2*x*x*p*v*T+2*L*p*v))
    cross = -x*S*(v-x*C+L*S*v/(4*D))/2
    expected = sp.Matrix([[M+E, -x*t*l*p/q, cross],
                          [-x*t*l*p/q, z, 0], [cross, 0, D*z]])
    error = change.T*(W+Y.applyfunc(db)-Y*Y/v)*change-expected
    assert all(sp.factor(term) == 0 for term in error)
    # Coefficients apart from x_b, y_b and beta_b in the three brackets.
    part = sp.diag(1/p, k, L)*(Y/v)*change+sp.diag(pb/p, 0, 0)
    target = sp.Matrix([[x, 0, R(1, 2)], [-L*x*t*S/(2*D), p*l/2, t],
                        [L**2*S/(2*D), t, C*q]])
    assert all(sp.factor(term) == 0 for term in part-target)
    print('Symbolic derivative brackets and algebraic completion verified.')
    return sp.lambdify((x, v, q, p, pb, C, t, l, lb, k, W0), W, 'numpy', cse=True)


def compare(fn, eps):
    """Numerical comparison against high_k.reduced_matrix, including b~k^2."""
    get = profile(eps)
    for k in (.01, .08, .3, 2.):
        # Resolve b of order k^2. Avoid reconstructing (vp)_b by
        # subtractive cancellation much deeper in the UV than this needs.
        cutoff = min(.001, k*k/10)
        x = np.unique(np.r_[np.geomspace(cutoff, .05, 50), np.linspace(.05, 1., 81)])
        data = get(x)
        C, p, q, Z, Zp, Zpp, _, Hpp, v, vb = data[:10]
        pb = (4*float(a)**2*x/(1-float(a)*x*x/2)**2+16*float(eps)*x**3)/(2*p)
        l = Zp/Z
        lb = p*(Zpp/Z-l*l)
        W0 = 2*v/x**2-vb/x+(1/q)*Hpp/x**2
        actual = reduced_matrix(x, k, data)
        test = fn(x, v, q, p, pb, C, 2/np.sqrt(Z), l, lb, k, W0).transpose(2, 0, 1)
        err = np.max(np.abs(actual-test)/(1+np.abs(actual)))
        assert err < 2e-7, err
        assert np.allclose(-robin(k), [[0, 0, np.sqrt(float(a))], [0, 0, 2/k],
                                      [np.sqrt(float(a)), 2/k, float(base_C.subs(b, 0))/k**2]])
        print(eps, 'k', k, 'max scaled matrix error', err)


if __name__ == '__main__':
    numerical_matrix = symbolic_identity()
    for branch in [0, R(1, 10)]:
        certificate(branch)
        compare(numerical_matrix, branch)
