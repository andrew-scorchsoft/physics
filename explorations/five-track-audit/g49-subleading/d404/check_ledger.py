"""Exact tests conditional on the specified integrands and map rules. Python 3.10+."""
import sympy as s


def zero(f):
    assert s.factor(s.cancel(f)) == 0, f


def spectator():
    alpha, q, z = s.symbols("alpha q z", positive=True)
    r = (4*alpha**2-q)/(4*alpha**2+q)
    y = 1-r**2
    w2 = lambda t: 2*alpha*(t-1)/(t+1)
    other = (r*z-1)/(z-r)
    zero(w2(z)*w2(other)+q)
    zero(1-r/other-y/(1-r*z))
    ratios = {}
    for sign, beta in [(1, y), (-1, -y/(1-y))]:
        Rs = sign*beta/((1-beta)*alpha**2)
        t = 1/(1-beta)
        u = 1-1/beta
        Rt = (1-t)**2/(alpha**2*(1-t)**2)
        Ru = sign/(alpha**2*(1-u))
        ratios[sign] = Rs, Rt, Ru
    (sp,tp,um),(sm,tm,up) = ratios[1],ratios[-1]
    zero(sm/um-1)
    zero(up/sp-1)
    zero(sm/um*tm/sp*up/tp-1)
    assert -2*s.log(-1) == -2*s.pi*s.I
    print("Six-endpoint product 1. Split principal logs give -2 pi i.")


def maps():
    I = s.I
    X = s.Matrix([[0, 1], [1, 0]])
    Y = s.Matrix([[0, -I], [I, 0]])
    Z = s.diag(1, -1)
    gamma = [s.kronecker_product(*([Z]*k + [a] + [s.eye(2)]*(4-k)))
             for k in range(5) for a in (X, Y)]
    slash = lambda v: sum((v[i]*gamma[i] for i in range(10)), s.zeros(32))
    p = s.Matrix([1,I]+[0]*8)
    l = p.conjugate()/2
    P, Lp = slash(p), slash(l)
    basis = [k for k in range(32) if k.bit_count() % 2 == 0]
    assert P*P == Lp*Lp == s.zeros(32)
    assert (P*Lp+Lp*P) == 2*s.eye(32)
    pole = (Lp*P).extract(basis, basis)
    assert pole.trace() == 16 and pole.rank() == 8
    proj = s.eye(10)-p*l.T-l*p.T
    assert proj.trace() == 8 and proj*p == s.zeros(10,1)
    lam = P.nullspace()[0]
    bare = [g*lam for g in gamma]
    good = [bare[j]-p[j]*Lp*lam for j in range(10)]
    for j in range(10):
        assert P*bare[j] == 2*p[j]*lam and P*good[j] == s.zeros(32,1)
    for v,n in ((bare,10),(good,8)):
        assert sum((g*w for g,w in zip(gamma,v)),s.zeros(32,1)) == n*lam
    a,b,m,n,h = s.symbols("a b m n h")
    zero(s.diff((a+b)*(m*a+n*b),a,b)-m-n)
    zero(s.diff((1+h)**-16,h).subs(h,0)+16)
    print("Polarisation and traces passed. Pole rank 8, trace 16.")
    return [s.pi/4*(2*s.eye(16)+M).trace() for M in (pole,s.zeros(16),s.zeros(16))]


def totals(theta):
    L, u = s.symbols("L u", positive=True)
    P = s.pi
    J = 2*L-P  # through constant order only
    N = J+P    # integral of csc²(u)
    # Input densities from RESIDUES, auxiliary and spectator disc tests,
    # and the one-phi wall subtraction in LEDGER. No target in inputs.
    transverse = (8*J, J, N, -10*N+4*P, theta[0], theta[2])
    second = (12*J+4*P, J+N/2, 3*N/2-P, -15*N+10*P, theta[1], theta[2])
    a = []
    for name, rows, pair in [("transverse", transverse, 2), ("A27", second, 0)]:
        total = s.expand(sum(rows))
        ratio = (s.Rational(pair,2)+total/P)/128
        opposite = s.expand(ratio-2*rows[0]/(128*P))
        a.append(ratio)
        print(name, "S =", total, "a1 =", ratio, "opposite wall only =", opposite)
        zero(total.diff(L))
        assert opposite.diff(L) != 0
    zero(a[0]-a[1])
    # Sensitivity, including undetermined common terms.
    zero(sum(second)-sum(transverse)-P)
    # PCO changes on a compact subinterval, assuming the reported transition rows.
    response = (-2,-s.Rational(1,4),-s.Rational(1,4),s.Rational(5,2),0)
    moment = s.integrate(4*s.cos(u)**4,(u,0,P))
    print("Sin²(2u) change:", [moment*d for d in response])
    zero(sum(response))
    axion = -16*(s.cos(u/2)**4+s.sin(u/2)**4)
    zero(s.trigsimp(s.expand_trig(axion+8*(1+s.cos(u)**2)),method="fu"))
    zero(s.integrate(axion,(u,0,P)) + 20*P - theta[2])
    # Delayed comparison only.
    n = s.symbols("n")
    benchmark = 3*s.Rational(1,256) - (n-4)*(n-5)/64
    coefficient = s.expand(benchmark+n*(n-1)/64).coeff(n,1)
    print("After assembling both results, benchmark =", coefficient)
    zero(a[0]-coefficient)


if __name__ == "__main__":
    spectator()
    totals(maps())
