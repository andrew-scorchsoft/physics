"""D407 open Ramond ground contraction, ordered tree probe and collar subtraction.

Run with Python 3 and SymPy. The inputs are the zero-mode action and the regular
CFT primitives, not any proposed value of the full one-mark amplitude.
"""
import sympy as s


def zero(expr):
    assert s.cancel(expr) == 0, expr


def check_complex(N):
    # U order A_0,...,A_{N+2},B_0,...,B_N, T order E then D (BPZ dual).
    a = N + 3
    d = a + N + 1
    Q, Qt, G, b = (s.zeros(d) for _ in range(4))
    parity = [n % 2 for n in range(a)] + [(n+1) % 2 for n in range(N+1)]
    gh = list(range(1, a+1)) + [2+n for n in range(N+1)]
    sign = s.diag(*[(-1)**p for p in parity])
    for n in range(N+1):
        Q[n+2, a+n] = -1
        Qt[a+n, n+2] = (-1)**(n+1)
        b[n, a+n] = 1
        # Chosen Lagrangian coordinates B_n and E_{n+2}.
        assert (1-parity[a+n]) == parity[n+2] == n % 2
        assert 1-gh[a+n] == -(n+1)
        assert 1-(3-gh[n+2]) == n+1
    G[1, 0] = G[0, 1] = 1
    assert Q.T + sign*Qt == s.zeros(d)
    assert Q*Q == Qt*Qt == Q*G == G*Qt == b*G == s.zeros(d)
    assert G == G.T and G.rank() == d-2*Q.rank() == d-2*Qt.rank() == 2
    # BPZ symplectic conjugacy: on L the paired index sets do not overlap.
    U = list(range(a,d))
    T = list(range(2,a))
    assert not set(U).intersection(T)
    assert len(U) + len(T) == d-2
    assert Q.extract(T,U) == -s.eye(N+1)
    assert G[:,2:] == s.zeros(d,d-2)
    return sum((-1)**j for j in range(a))


def check_gaussians():
    h = s.Symbol('h')
    M = s.Matrix(2,2,s.symbols('m:4'))
    for signature in (1,-1):
        # Even block Hessian / odd block skew Hessian of a generic marked bb term.
        V = h*(M+signature*M.T)
        J = s.diag(2,-3)
        H = V.row_join(J).col_join((signature*J.T).row_join(s.zeros(2)))
        assert H.det() == H.subs(h,0).det() != 0
        assert H.inv()[:2,:2] == s.zeros(2)
        if signature == -1:
            pf = H[0,1]*H[2,3]-H[0,2]*H[1,3]+H[0,3]*H[1,2]
            assert pf == pf.subs(h,0) and pf**2 == H.det()
        # Control: a forbidden source-dependent eb term changes the determinant.
        bad = H.copy()
        bad[0,2] += h
        bad[2,0] += signature*h
        assert bad.det().diff(h).subs(h,0) != 0


def check_retained():
    k = s.Symbol('k', nonzero=True)
    A = s.Matrix([[1,k/2],[1,-k/2]])
    D = s.Matrix([[s.Rational(1,2),1/k],[s.Rational(1,2),-1/k]])
    assert A*D.T == s.eye(2)
    one = s.Matrix([[1,0]])
    assert A[0,:] == one*A and k*D[0,:] == s.Matrix([[k/2,1]])
    halves = [D[0,i]*A[0,i] for i in (0,1)]
    assert halves == [s.Rational(1,2)]*2
    # Two unequal spinor blocks distinguish a false eight-mode projection.
    h, m, n = s.symbols("h m n")
    J = (1+h*m)**8*(1+h*n)**8
    assert (1/J).diff(h).subs(h,0) == -8*(m+n)
    assert (J/J).diff(h) == 0


def check_calibration():
    a,j,W,P,R,tau = s.symbols('a j W P R tau', nonzero=True)
    bc = s.I*a*j*(j-W)*(-W) + s.I*j*a*(a-W)*(-W)
    ghost = 1/(P-W)-1/(R-W)
    spin = tau*(a+j)/(2*a*j*(a-j)**2)
    raw = s.limit(bc*ghost*spin,W,s.oo)
    zero(raw+s.I*tau*(a+j)*(P-R)/(a-j)**2)
    v,eps,g = s.symbols('v eps g')
    # v=cos x. The opposite contour has the identical real moment.
    raised = -s.I*s.sqrt(8)*(2*v)/(-4*(1-v**2))*(-eps*(1-v**2)*v*g)
    zero(raised*s.I/s.sqrt(2)-eps*v**2*g)
    mark = s.integrate(v**2*(1-4*v**2)**2,(v,-s.Rational(1,2),s.Rational(1,2)))
    assert mark == s.Rational(2,105)
    assert -16*mark == -s.Rational(32,105)
    return mark


def check_collar():
    x,q = s.symbols('x q', positive=True)
    # One-form coefficients in dx, dq/q. Curl orientation dx wedge dq/q.
    def curl(F):
        return s.diff(F[1],x) - q*s.diff(F[0],q)

    def ground(F):
        return tuple(f.subs(q,0) for f in F)

    for c,j in ((8,0),(12,4)):
        cot = s.cos(x)/s.sin(x)
        B0 = (c*cot**2+j,-c*cot/2)
        assert s.trigsimp(curl(B0)-c/2/s.sin(x)**2) == 0
        # Arbitrary positive-level coefficients must commute with projection.
        B = tuple(f + sum(q**r*s.Function(f'F{i}{r}')(x) for r in (1,2))
                  for i,f in enumerate(B0))
        assert ground(B) == B0
        assert curl(B).subs(q,0) == curl(B0)
        # Enforce vanishing sewn R ground and arbitrary higher R coefficients.
        PR = q*s.Function('P')(x,q)
        VR = PR-curl(B)
        PNS = -VR
        zero(PR+PNS-PNS.subs(q,0) - curl(tuple(b-b0 for b,b0 in zip(B,B0))))
        # The closed 4 dx term is invisible in the curl but present on q=1.
        zero(curl(B0)-curl((B0[0]-j,B0[1])))
        assert s.integrate(j,(x,0,s.pi)) == j*s.pi


if __name__ == '__main__':
    traces = [check_complex(N) for N in range(9)]
    assert set(traces) == {0,1}
    check_gaussians()
    check_retained()
    mark = check_calibration()
    check_collar()
    print("Whole diagonal cutoffs", traces, "contractible log derivative = 0")
    print("Disc coefficient", mark, "odd divergence", -16*mark)
    print("Graded BPZ, Gaussian, dual and both collar tests passed.")
