import sympy as s,itertools
I=s.I

def bispinor(t,x,y,z,a,b):
    U=t+z;V=x-I*y;W=x+I*y;Z=t-z;mu=a+I*b;mut=a-I*b
    return s.Matrix([[0,mu,U,V],[-mu,0,W,Z],[-U,-W,0,mut],[-V,-Z,-mut,0]])
def pf(P):return s.expand(P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2])
def dual(P):return s.Matrix([[0,P[2,3],-P[1,3],P[1,2]],[-P[2,3],0,P[0,3],-P[0,2]],[P[1,3],-P[0,3],0,P[0,1]],[-P[1,2],P[0,2],-P[0,1],0]])
def factor(P):
    i,j=next((i,j) for i in range(4) for j in range(i+1,4) if P[i,j]);a=P[:,j];b=P[i,:].T/P[i,j]
    assert (P-a*b.T+b*a.T).applyfunc(s.simplify)==s.zeros(4)
    return a.row_join(b)

def check(t):
    e=2*t/(1-t*t);E=(1+t*t)/(1-t*t)
    P=[bispinor(*v) for v in [(e,e,0,0,0,0),(-e,e,0,0,0,0),(E,-e,0,0,1,0),(-E,-e,0,0,-1,0),(4,1,1,1,2,3),(-4,-1,-1,-1,-2,-3)]]
    assert all(pf(p)==0 for p in P);assert sum(P,s.zeros(4))==s.zeros(4)
    LL=[factor(p) for p in P[:5]];LL.append(LL[4]*s.diag(1,-1));
    # η last pair transforms with diag(1,-1) as well: qpair vanishes.
    LL[-1]=LL[-1]*s.diag(1,-1)*(-1) # enforce q_−=−q_+ under chosen forward η variables
    # For regular orientation, X coefficient of the two forward η variables is epsilon P_S ∧ (±P_L).
    def X(A):
        pp=sum((P[j] for j in A),s.zeros(4));qq=(LL[4] if 4 in A else s.zeros(4,2))+(LL[5] if 5 in A else s.zeros(4,2))
        h=dual(pp);u=sum(h[a,b]*(qq[a,0]*qq[b,1]-qq[a,1]*qq[b,0]) for a in range(4) for b in range(a+1,4))
        return s.simplify(u),pf(pp)
    # select all 6 regular channels with + on one side. singular channels treated separately in report.
    raw=s.S.Zero;target=s.S.Zero;remainder=s.S.Zero
    for i,j in itertools.combinations(range(4),2):
        K=P[i]+P[j];S=pf(K);N,D=X((i,j,4)); assert N==D-S
        raw+=N*N/D;target+=S*S/D;remainder+=D-2*S
    assert s.simplify(raw-target)==s.simplify(remainder)==0
    # contact: e_i^1 e_j^2 loop saturation requires i,j ∈ {4,5}, i != j, but s45=0
    assert pf(P[4]+P[5])==0
    # s-channel / t,u values from exact soft-kinematics
    ss=[pf(P[0]+P[j]) for j in [1,2,3]];assert sum(ss)==0
    print('t=',t,'soft invariants',ss,'raw==target',s.factor(raw),'cut-free remainder exactly',remainder)
for t in [s.Rational(1,3),s.Rational(1,7),s.Rational(1,30)]:check(t)
# exact symbolic rational threshold scaling with small t
v=s.symbols('t');e=2*v/(1-v*v);E=(1+v*v)/(1-v*v)
P=[bispinor(*z) for z in [(e,e,0,0,0,0),(-e,e,0,0,0,0),(E,-e,0,0,1,0)]]
ss=[s.factor(pf(P[0]+P[j])) for j in [1,2]];ss.append(-sum(ss));print('soft expansions',[s.series(a,v,0,4) for a in ss]);assert s.limit(sum(a*a for a in ss)/v**2,v,0).is_nonzero
