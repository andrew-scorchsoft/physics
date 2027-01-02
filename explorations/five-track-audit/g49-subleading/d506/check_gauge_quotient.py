"""D506 real CP quotient determinant: exact truncated algebra, no physical measure inference."""
import sympy as S
from itertools import combinations

# General exact rational tests, including but not restricted to the measured relations.
for k in range(1,7):
    for seed in range(1,9):
        l=S.Matrix([(i+seed)%5 for i in range(k)])
        N=sum(l)
        one=S.ones(k,1)
        u=S.Rational(seed-4,7)
        v=S.Rational(seed%3,11)
        a,b=u+S.I*v,u-S.I*v
        s=a+b
        e=S.Rational(seed,13)
        c=s if seed%2 else s+S.Rational(2,17)
        h=2*e if seed%2 else e-S.Rational(1,19)
        ep=S.Rational(1,97)
        d=S.diag(*[1+ep*s*li for li in l])
        G=d-ep*c*one*l.T
        OD=1
        for i,j in combinations(range(k),2):
            m=1+ep*(a*l[i]+b*l[j])
            pair=S.Matrix([[S.re(m),-S.im(m)],[S.im(m),S.re(m)]])
            OD*=S.expand(m*S.conjugate(m))
            assert S.simplify(pair.det()-m*S.conjugate(m))==0
        F=d.row_join(ep*e*l).col_join((ep*c*l.T).row_join(S.Matrix([[1+ep*h*N]])))
        D=S.prod(d.diagonal())
        Dinv=d.inv()
        K=(s+e)*l-(c+h)*N*one
        assert F.det()==D*(1+ep*h*N-ep**2*c*e*(l.T*Dinv*l)[0])
        assert G.det()==D*(1-ep*c*(l.T*Dinv*one)[0])
        Z=F.inv()*S.ones(k+1,1)
        ZD,ZB=Z[:k,0],Z[k]
        assert G*(ZD-ZB*one)+ep*K*ZB==S.zeros(k,1)
        # True F3=0 graph: compare exact section shift from raw B=0.
        d3=1+ep*h*N
        J=d-ep**2*e*c*l*l.T/d3
        move=S.eye(k)-ep*c*ZD*l.T
        assert J*move==G
        assert F.det()==d3*J.det()
        assert G.det()==ZB*F.det()
        central=d3+ep*c*N-ep**2*c*(l.T*G.inv()*K)[0]
        assert F.det()==G.det()*central
        beta=-one.T/(k+1)
        Gbeta=G+ep*K*beta
        assert Gbeta.det()==G.det()*(1+ep*(beta*G.inv()*K)[0])
        if k==1 and seed%2:
            assert G==S.eye(1)
            assert K[0]==-e*N
            assert ZD[0]/ZB==1+ep*e*N

# Direct real coordinate assembly: Hermitian model i times it is u(k).
# Each basis offdiagonal uses real/imag parts, not an assumed complex multiplicity.
for k in (1,2,3,4):
    Q=S.eye(k)
    if k>=2:
        Q[:2,:2]=S.Matrix([[S.Rational(3,5),-S.Rational(4,5)],
                          [S.Rational(4,5), S.Rational(3,5)]])
    l=S.Matrix([i+1 for i in range(k)])
    M=Q*S.diag(*l)*Q.T
    N=S.trace(M)
    a,b=S.Rational(2,7)+S.I/13,S.Rational(2,7)-S.I/13
    c,e,h=S.Rational(4,11),S.Rational(1,17),S.Rational(3,19)
    ep=S.Rational(1,103)
    s=a+b
    E=[]
    def unit(i,j):
        out=S.zeros(k);out[i,j]=1;return out
    for i in range(k): E.append(unit(i,i))
    for i,j in combinations(range(k),2):
        E += [unit(i,j)+unit(j,i),S.I*(unit(i,j)-unit(j,i))]
    def coords(A):
        A=S.simplify(A)
        assert S.simplify(A-A.conjugate().T)==S.zeros(k)
        out=[A[i,i] for i in range(k)]
        for i,j in combinations(range(k),2):
            out += [S.re(A[i,j]),S.im(A[i,j])]
        return S.Matrix(out)
    L=lambda A:a*M*A+b*A*M-c*S.trace(M*A)*S.eye(k)
    direct=S.Matrix.hstack(*[coords(A+ep*L(A)) for A in E])
    assert S.trace((direct-S.eye(k*k))/ep)==(k*s-c)*N
    ds=[1+ep*s*x for x in l]
    target=S.prod(ds)*(1-ep*c*sum(x/d for x,d in zip(l,ds)))
    for i,j in combinations(range(k),2):
        z=1+ep*(a*l[i]+b*l[j])
        target*=S.expand(z*S.conjugate(z))
    assert S.simplify(direct.det()-target)==0

# Rank-one W support and measured equalities: remains nontrivial at higher k.
N,ep,a,e=S.symbols("N ep a e", nonzero=True, real=True)
s=c=2*a
for k in range(1,7):
    ds=[1+ep*s*N]+[S.Integer(1)]*(k-1)
    target=S.prod(ds)*(1-ep*c*N/ds[0])*(1+ep*a*N)**(2*(k-1))
    assert S.cancel(target-(1+ep*a*N)**(2*(k-1)))==0
    assert S.diff(target,ep).subs(ep,0)==(k*s-c)*N
print("PASS: 48 general exact spectral/centre/section fixtures, 4 direct unitary-real frames, rank-one higher-k determinant")

