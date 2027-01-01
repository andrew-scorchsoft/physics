"""Physical spinor-column and position tests, S/pi units unless stated."""
import sympy as s
from itertools import combinations
from math import comb

I = s.eye(16)
X = s.Matrix([[0, 1], [1, 0]])
Z = s.diag(1, -1)


def null(t):
    return s.Matrix([1+t*t, 2*t, 1-t*t])


def dot(p, k):
    return p.dot(s.diag(-1, 1, 1)*k)


def ref(p, a):
    n = null(a)
    return n/dot(p, n)


def cliff(p, barred=False):
    # Two real spatial gamma blocks in the 16-dimensional Weyl representation.
    e, x, z = p
    return s.kronecker_product(((-1 if barred else 1)*e)*s.eye(2)+x*X+z*Z, s.eye(8))


def momentum_group(size, start):
    return [(-1)**j * comb(size-1, j) * null(start+j) for j in range(size)]


def group_test(m, reps):
    labels = momentum_group(24, 1)
    H, B = labels[:16], labels[16:]
    A = momentum_group(m, 30)
    assert sum(labels, s.zeros(3, 1)) == sum(A, s.zeros(3, 1)) == s.zeros(3, 1)
    assert sum(H, s.zeros(3, 1)) != s.zeros(3, 1)
    U = s.Matrix.hstack(*(s.kronecker_product(s.Matrix([-i-1, 1]),s.eye(8)[:,i%8])
                            for i in range(16)))
    assert U.rank() == 16 and all(cliff(k)*U[:,i] == s.zeros(16, 1)
                                 for i,k in enumerate(H))
    def pair(p, k, rp, rk):
        return -4 - rp*dot(ref(p, -2), k) - rk*dot(ref(k, -2), p)
    raw = sum(pair(A[i], A[j], reps[i], reps[j]) for i,j in combinations(range(m),2))
    for p, r in zip(A, reps):
        lp = ref(p, -2)
        P = cliff(lp, True)*cliff(p)/2
        assert P.rank()==8 and P**2==P
        # Raw mixed discs, without subtracting a putative partner.
        V = s.Matrix.hstack(*(((-3-r*dot(lp,k))*I + r*P/2
                    - cliff(p,True)*cliff(ref(k,-2))/2)*U[:,i]
                               for i,k in enumerate(H)))
        raw += sum(pair(p,k,r,1) for k in B)
        raw += (U.inv()*V).trace()
        raw -= 5*r
    return raw, len(labels)*m+comb(m,2)

def measure():
    # Integrate the four densities in order, in the common central interval.
    x, L, u = s.symbols('x L u', positive=True)
    g = 1/x**2
    h = 1/(1+x**2)
    for trans, rows in [(1,[8*(g-h),g-h,g,-10*g+4*h]),
                        (0,[12*g-8*h,3*g/2-h,3*g/2-h,-15*g+10*h])]:
        assert s.cancel(sum(rows)+5*trans*h)==0
        dx = 2*L - 1/(2*L)
        dy = s.pi - 2*u
        pieces = [s.expand(r).coeff(g)*dx+s.cancel((r-s.expand(r).coeff(g)*g)/h)*dy
                  for r in rows]
        assert s.simplify(sum(pieces)+5*trans*dy)==0
        rho = s.Symbol('rho', nonnegative=True)
        # Independent central and NS-side data in D405/6 at rho=L/alpha².
        factor = (3-trans)*s.Rational(1,2)
        wall, curl, side = [rho*factor*v for v in (s.Rational(272,3),s.Rational(148,3),-140)]
        assert s.cancel(wall+curl+side)==0
        assert (wall+curl).subs(rho,1)!=0
        print('A.'+str(27+trans),pieces,'joint change',wall,curl,side)
    # Distribution sign in (1). Integrate i v f' for a test f, v(0)=0.
    t, a, b = s.symbols('t a b',real=True)
    v = a*t+b*s.sin(t)**3
    f = s.exp(-t*t)
    assert s.simplify(s.I*f*s.diff(v,t) + s.I*s.diff(f,t)*v
                      - s.I*s.diff(v*f,t)) == 0
    assert s.diff(v,t).subs(t,0)==a


def descent():
    # Replace each column separately with a general test wave in two frames.
    U = s.Matrix(16, 16, lambda i,j: (1 if i==j else (i+2 if j==i+1 else 0)))
    M = s.eye(16) + U.T
    u = s.Matrix(s.symbols("v:16"))
    for j in range(16):
        ref = U.copy()
        ref[:,j] = u
        probe = M*U
        probe[:,j] = M*u
        assert s.expand(probe.det(method='domain-ge')-M.det()*ref.det(method='domain-ge')) == 0
    # Fourteen-column wedge detects all 120 independent quadratic coefficients.
    pairs = list(combinations(range(16),2))
    detector = s.zeros(len(pairs))
    for row,(a,b) in enumerate(pairs):
        basis = [i for i in range(16) if i not in (a,b)]
        for col,tail in enumerate(pairs):
            if set(tail).isdisjoint(basis):
                order = basis+list(tail)
                detector[row,col] = (-1)**sum(x>y for x,y in combinations(order,2))
    assert detector.T*detector == s.eye(len(pairs))
    # Constant tail from coprime increments. Test the stronger and weaker recurrences.
    assert 9-8 == 1
    for d in (3,11):
        coeff = [(-1)**(d-j)*comb(d,j) for j in range(d+1)]
        for k in range(d):
            assert sum(b*(7+8*j)**k for j,b in enumerate(coeff)) == 0
        C = {n:23 for n in range(24,24+8*d)}
        for n in reversed(range(4,24)):
            C[n] = -sum(coeff[j]*C[n+8*j] for j in range(1,d+1))//coeff[0]
            assert C[n]==23
        full = lambda n: C[n]+16*n-4*comb(n,2)
        assert full(5)==full(4) and full(6)-full(5)==-4
    print('Cramer, exterior power and descent OK')


if __name__=='__main__':
    measure()
    descent()
    for m in (8,9):
        for reps in ([0]*m, [1]*m, [i%2 for i in range(m)]):
            raw, pairs = group_test(m,reps)
            assert raw + 4*pairs == 16*m
            print('group', reps,'S/pi',raw,'pairs added',pairs,'linear',(raw+4*pairs)/(128*m))
