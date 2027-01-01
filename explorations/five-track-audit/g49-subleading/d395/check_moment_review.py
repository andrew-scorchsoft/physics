"""Independent symbolic polarised finite cubature and moment review."""
import itertools as it
import sympy as s
Q=s.Rational
# Independent degree-four exact cubature on S^2: axes total mass 2/5,
# cube corners total mass 3/5. Different from author's Cartesian-moment method.
points=[]
for a in range(3):
    for sign in (-1,1):
        points.append((s.Matrix([sign if b==a else 0 for b in range(3)]),Q(1,15)))
for signs in it.product((-1,1),repeat=3):
    points.append((s.Matrix(signs)/s.sqrt(3),Q(3,40)))
def avg(fn):
    return s.simplify(sum(w*fn(v) for v,w in points))
def prod(seq): return s.prod(seq)
J=lambda uv:s.Matrix([uv[0]**2+uv[1]**2,s.I*(uv[0]**2-uv[1]**2),2*s.I*uv[0]*uv[1]])
br=lambda u,v:s.det(s.Matrix.hstack(u,v))
e1,e2=s.symbols('e1 e2')
ws=[]
for z in [2,3,-2]:
    lam=[s.Matrix(x) for x in [(1,0),(0,1),(1,1),(1,z)]]
    tilde=[s.Matrix(x) for x in [(-1,-1),(-1,-z),(1,0),(0,1)]]
    assert sum((x*y.T for x,y in zip(lam,tilde)),s.zeros(2))==s.zeros(2)
    V=list(map(J,tilde))
    for i,j in it.combinations(range(4),2):
        assert s.simplify(V[i].dot(V[j])-2*br(tilde[i],tilde[j])**2)==0
    P=[V[0].dot(V[j])*V[k].dot(V[l]) for j,k,l in [(1,2,3),(2,1,3),(3,1,2)]]
    leading=avg(lambda u:prod(v.dot(u) for v in V))
    assert s.simplify(leading-sum(P)/15)==0
    w=s.simplify(P[0]/sum(P))
    ws.append(w)
    def correction(orientation):
        val=0
        for i,j in it.combinations(range(4),2):
            ep=e2 if j<2 else e1 if i<2 else 0
            others=set(range(4))-{i,j}
            val+=2*ep*V[i].dot(V[j])*prod(V[k].dot(orientation) for k in others)
        return s.expand(val)
    coeff=s.simplify(avg(correction)/leading)
    assert s.simplify(coeff-10*(w*e2+2*(1-w)*e1))==0
assert len(set(ws))>1
a,b,d,c,ct=s.symbols('a b d c ct')
rho0=c+ct
rho1=ct
rho1alt=c+2*d+b+3*a+3*e2
F=2*d+Q(2,3)*(b+3*a)+Q(10,3)*(w*e2+2*(1-w)*e1)
D1=2*a+(2*b+6*e2)/7
D2=2*a+(2*b+10*(w*e2+2*(1-w)*e1))/9
I=s.expand(9*D2-Q(21,2)*D1)
assert s.simplify((3*F-6*rho1+3*rho0-I).subs(ct,rho1alt))==0
assert s.simplify(I.subs(e1,e2/2)+3*a+b-e2)==0
controls={a:0,b:-3,d:0,c:0,ct:0,e1:Q(1,2),e2:1}
assert tuple(s.simplify(x.subs(controls)) for x in (rho0,rho1,rho1alt,D1,D2,I,F))==(0,0,0,0,Q(4,9),4,Q(4,3))
A=s.Matrix([[2,Q(2,7),Q(6,7)],[2,Q(2,9),Q(10,9)]])
assert A.rank()==2 and A*s.Matrix([-1,4,1])==s.zeros(2,1)
print('Independent spherical cubature, moment and two-row null-space PASS; w =',ws)
