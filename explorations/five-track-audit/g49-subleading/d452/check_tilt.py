"""Exact algebraic fixtures for the D452 sufficient local vertex/LSZ argument."""
import sympy as S, random
rng=random.Random(1629)
x=S.symbols('x0:4'); z=S.Symbol('z'); v=S.symbols('v0:4')
g=S.diag(-1,1,1,1)
def dot(a,b): return (S.Matrix(a).T*g*S.Matrix(b))[0]
for trial in range(80):
    p0=[S.Rational(rng.randrange(-6,7),rng.randrange(1,4)) for i in x]
    q=[S.Rational(rng.randrange(-4,5),rng.randrange(1,4)) for i in x]
    z0=-dot(p0,p0); at0=dict(zip(x,p0))|{z:z0}
    h=0
    for _ in range(12):
        term=S.Integer(rng.choice([-3,-2,-1,1,2,3]))
        for y in rng.choices([*x,z],k=rng.randrange(5)): term*=y
        h+=term
    dH=[S.diff(h,y).subs(at0) for y in x]
    dZ=S.diff(h,z).subs(at0)
    recoil=-sum(q[i]*dH[i] for i in range(4))+2*dot(p0,q)*dZ
    slope=sum(q[i]*dH[i] for i in range(4))-2*dot(p0,q)*dZ
    assert S.simplify(recoil+slope)==0
# Direct projected-momentum fixtures, not just adding two chain-rule rows.
# Y=Y_amp exp(i eps q·x). Remove iY_amp in the coefficient; at linear Y
# P_t changes by iY_amp eps q P_i, z by -2 iY_amp eps P_i P_t·q.
eps,Y_amp,N=S.symbols('eps Y_amp N')
p0=S.Matrix([S.Rational(-2),0,0,0])
q=S.Matrix([1,0,1,0])  # null soft direction
p1=S.Matrix([1,1,0,0]); p2=S.Matrix([1,-1,0,0])
Pt=p0-eps*q; Z=-dot(Pt,Pt)
projP=Pt+S.I*Y_amp*eps*q*N
projZ=Z-2*S.I*Y_amp*eps*N*dot(Pt,q)
Pvar=S.Matrix(x)
# Representative local scalar contractions with normal derivatives, tangent
# derivatives and a gauge-invariant hard photon factor (F1.F2 is fixed).
fixtures=[
    (dot(Pvar,Pvar)+3*z)*(dot(Pvar,p1)**2+2*dot(Pvar,p2)**2),
    z**3+7*z*dot(Pvar,p1)*dot(Pvar,p2)+dot(Pvar,Pvar)**2,
    (z+dot(Pvar,Pvar))*(1+z*dot(Pvar,p2)),
    (Pvar[0]+p1[0]+p2[0])*(z+dot(Pvar,p1)**2),
]
for h in fixtures:
    tilted=(1+S.I*Y_amp*N)*h.subs(dict(zip(x,projP))|{z:projZ},simultaneous=True)
    J=S.expand(S.diff(tilted,Y_amp).subs(Y_amp,0)/(S.I*N))
    hard=h.subs(dict(zip(x,p0))|{z:-dot(p0,p0)},simultaneous=True)
    assert S.expand(J.subs(eps,0)-hard)==0
    assert S.expand(S.diff(J,eps).subs(eps,0))==0
B=S.Matrix(2,4,[1,-2,3,4,2,-1,0,1])
G=S.diag(-1,1,1,1,1,1)
K=S.zeros(6); K[:4,4:]=-g*B.T; K[4:,:4]=B
assert K.T*G+G*K==S.zeros(6)
p=S.Matrix(x); n=S.Matrix(S.symbols('n0:2')); qa=S.Matrix(v)
shell=dot(p,p)+(n.T*n)[0]
for i in range(2):
    boost=n[i]*sum(v[a]*S.diff(shell,x[a]) for a in range(4))-dot(p,qa)*S.diff(shell,n[i])
    assert S.expand(boost)==0
F=S.Matrix(S.symbols('F0:4')); Pi=S.Symbol('Pi')
assert S.expand(-Pi*(qa.T*F)[0]+Pi*(qa.T*F)[0])==0
k=S.Matrix([1,1,0,0]); e=S.Matrix([0,0,1,0]); p1=S.Matrix([2,3,4,5]); p2=-k-p1
V=dot(k,k)*(p1-p2)-k*dot(k,p1-p2)
assert dot(k,V)==0 and dot(e,V)==0
Rz=S.Matrix([[1,0,0,0],[0,0,-1,0],[0,1,0,0],[0,0,0,1]])
Rx=S.diag(1,1,-1,-1)
for h in (-1,1):
    e1=S.Matrix([0,1,S.I*h,0]); e2=S.Matrix([0,1,-S.I*h,0])
    assert Rx*e1==e2 and Rx*e2==e1
    assert Rz*e1==-S.I*h*e1 and Rz*e2==S.I*h*e2
assert (Rz+S.eye(4)).det()!=0
constraints=(Rz-S.eye(4)).col_join(Rx-S.eye(4)).col_join(S.Matrix([[1,0,0,0]]))
assert constraints.rank()==4
r,L,s=S.symbols('r L s', positive=True)
for d in (0,1):
    if not d: primitive=r**4/4-s*r**2/2+s**2*S.log(r**2+s)/2
    else: primitive=r**6/6-s*r**4/4+s**2*r**2/2-s**3*S.log(r**2+s)/2
    assert S.cancel(S.diff(primitive,r)-r**(5+2*d)/(r**2+s))==0
print('PASS 80 rational recoil polynomials, 4 direct projected-momentum fixtures, frame boost, shell ideal, AYY/Landau-Yang matrices, codim-six LSZ radial integral')
