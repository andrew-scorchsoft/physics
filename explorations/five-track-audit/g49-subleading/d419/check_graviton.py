"""Actual tangent-normal mixing, linear gauge test and one-bulk coefficient checks."""
from itertools import combinations
import sympy as sp

# Use covariant h and lower both indices of the regular symmetric remainder.
eta = sp.diag(-1, *([1] * 9))
E = sp.eye(10)
pairs = [(i,j) for i in range(10) for j in range(i,10)]
indices = [(i,a) for i in range(4,10) for a in range(4)]
rows, constant = [], []
for j in range(1,10):
    for sign in (1,-1):
        q = E[:,0]+sign*E[:,j]
        for l in range(1,10):
            xi = E[:,l] if l != j else q
            assert (q.T*eta*xi)[0]==0
            h = eta*(q*xi.T+xi*q.T)*eta
            tr = -h[0,0]+sum(h[a,a] for a in range(1,4))
            ksq = -q[0]**2+sum(q[a]**2 for a in range(1,4))
            for i in range(4,10):
                assert q[i]*tr-2*sum(q[a]*h[a,i] for a in range(4)) == -2*ksq*xi[i]
            rows.append([q[a]*xi[b]+(q[b]*xi[a] if a!=b else 0) for a,b in pairs]
                        +[-xi[i]*q[a] for i,a in indices])
            constant.append(list(xi[4:,:]))
W = sp.Matrix(rows)
assert sp.Matrix(constant).rank()==6
assert W.rank()==78 and W.cols==79
assert W.nullspace()==[sp.Matrix([eta[a,b] for a,b in pairs]+[0]*24)]
print("Gauge check: all 6 constants and 24 first derivatives vanish. Only metric trace left.")
# Physical complex conversion fixture.
I=sp.I
p1,p2,p3,p4=[E[:,0]+E[:,1], E[:,0]-E[:,1], -E[:,0]+E[:,2], -E[:,0]-E[:,2]]
n=E[:,4]+I*E[:,5]
A=E[:,0]-E[:,4]
e=E[:,1]+I*E[:,3]
B=A*e.T-e*A.T
dot=lambda u,v:(u.T*eta*v)[0]
assert all(dot(p,p)==0 for p in (p1,p2,p3,p4,p4+n,e))
assert p1+p2+p3+p4==sp.zeros(10,1)
assert ((p4+n).T*eta*B).is_zero_matrix and p4.T*eta*B==e.T
assert [-2*dot(p,q) for p,q in ((p1,p2),(p2,p3),(p3,p1))]==[4,-2,-2]
F=lambda p,v:(p*v.T-v*p.T)*eta
v1,v2,v3=E[:,2]+I*E[:,3],E[:,2]-I*E[:,3],E[:,1]-I*E[:,3]
def t8(a,b,c,d):
    return 8*sp.trace(a*b*c*d+a*c*b*d+a*c*d*b)-2*(
        sp.trace(a*b)*sp.trace(c*d)+sp.trace(a*c)*sp.trace(b*d)+sp.trace(a*d)*sp.trace(b*c))
values=[t8(F(p1,v1),F(p2,v2),F(p3,v3),F(p4,e)),
        t8(F(p1,v2),F(p2,v1),F(p3,v3),F(p4,e))]
assert any(values)
print("Tangent two-form conversion, t8 fixtures", values)

# Ward solution, pole-only false positive and tilt-blind next order.
s,t,u,a,b=sp.symbols("s t u a b")
T=s+t+u
G=a*(s*s+t*t+u*u)+b*T*T
soft=lambda P:P.subs({t:0,u:0})
assert sp.solve([soft(G),soft(G.diff(t))],[a,b])=={a:0,b:0}
assert soft(G.subs(b,-a))==0 and soft(G.diff(u).subs(b,-a))==-2*a*s
assert G.subs(u,-s-t).expand().coeff(b)==0
assert soft((s*t*u).diff(t))==0 and (s*t*u).subs(u,-s-t)!=0
# Normalised RR Taylor factor in 1506.08802 (12), after duplication.
for m in range(2,13):
    L=sp.expand(T**m+sum((2**m-1)*v**m-(T-v)**m for v in (s,t,u)))
    assert soft(L)==(2**m-2)*s**m and soft(L.diff(t))==soft(L.diff(u))==0
    if m==2:
        assert L==2*(s*s+t*t+u*u)
# Four-open abelian sum of beta functions through fourth order in alpha'.
z=sp.Symbol("z")
def beta_pair(x,y):
    log=sum(sp.zeta(m)*z**m*(x**m+y**m-(x+y)**m)/m for m in range(2,5))
    return (1+log+z**4*sp.zeta(2)**2*x**2*y**2/2)/(x*y)
total=sp.cancel(sum(beta_pair(i,j) for i,j in combinations((s,t,-s-t),2)))
assert sp.expand(total+sp.pi**2*z**2/2+sp.pi**4*z**4*(s*s+t*t+(s+t)**2)/48)==0
assert sp.cancel((2*sp.pi**5/3)*(6/sp.pi))==4*sp.pi**4
print("Soft, tilt, disk ratios and absolute coefficient passed.")
# Independent double-divisor coefficient test and D390 row normalisations.
x,y,c=sp.symbols("x y c")
monomials=[x*x,x*y,y*y,x*c,y*c,c*c]
def six_rows(P):
    diag=P.subs(y,x).expand()
    jet=P.diff(y).subs(y,x).expand()
    return [diag.coeff(x,2),diag.coeff(x,1).coeff(c),diag.coeff(c,2),
            jet.coeff(x),jet.coeff(c),P.subs({x:1,y:0,c:1})]
assert sp.Matrix([six_rows(P) for P in monomials]).det()==1
m=[sp.gamma(n+2)/sp.gamma(n+sp.Rational(3,2)) for n in range(3)]
assert sp.simplify(3*(1/m[2]-2/m[1]+1/m[0]))==3*sp.sqrt(sp.pi)/16
print("Independent determinant and common half-order conversion passed.")
# Remove double poles first. Independent P and U before the simple-pole constraints.
A0,B0,C0,D0,E0,F0=sp.symbols('A0 B0 C0 D0 E0 F0')
P=y*(A0*y+B0*x+C0*c)
U=x*(D0*x+E0*y+F0*c)
rows=[]
for poly,hard in [(P.subs(x,0)+c*sp.diff(U,x).subs(x,0),y),
                  (U.subs(y,0)+c*sp.diff(P,y).subs(y,0),x)]:
    rows+=sp.Poly(poly,hard,c).coeffs()
assert abs(sp.Matrix(rows).jacobian([A0,B0,C0,D0,E0,F0]).det())==1

# Chirally projected Clifford traces in Hatefi (10-12). No scale or phase
# is read off the trace. Tangent indices b,c,a,d = 0,1,2,3, normal i = 4.
def trace(indices):
    mask=0
    sign=1
    for i in indices:
        sign*=(-1)**((mask>>(i+1)).bit_count())
        if i==0 and mask & 1:
            sign*=-1
        mask^=1<<i
    assert mask!=1023  # a chirality trace here would need all 10 directions
    return sign if mask==0 else 0
def rr(index,word):
    return trace([index,0,1,2,3]+word)
for i in range(10):
    assert all(rr(i,word)==0 for word in ([4,2,3],[4],[0,2,4],[0,4,3],
                                            [1,4,3],[0,1,4],[1,2,4],[0],[1],[2]))
assert rr(4,[0,1,2,4,3])==-rr(3,[0,1,2])!=0
print("Independent simple-pole test and RR trace signs passed.")
