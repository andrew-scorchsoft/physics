"""Interpolation and exact leading/half-order controls. Abstract measures only."""
import sympy as s
from mpmath import mp as p
p.dps=80
q=s.symbols('q')
for A,B in [(1,2),(2,9)]:
    for m in range(2,11):
        nodes=[A+s.Rational(j,m-1)*(B-A) for j in range(m)]
        P=s.cancel((1-s.chebyshevt(m,1-2*A/(q+A)))*(q+A)**m/(2*A*m*m))
        assert s.degree(P,q)==m-1 and s.LC(s.Poly(P,q))==1
        c=[P.subs(q,-a)/s.prod(t-a for t in nodes if a!=t) for a in nodes]
        assert sum(c)==1 and sum(map(abs,c)) < 2*B*(8*p.e*B/(B-A))**(m-1)/(A*m*m)
        assert s.cancel(sum(w/(q+a) for w,a in zip(c,nodes))-P/s.prod(q+a for a in nodes))==0
        for x in [0,s.Rational(1,3),1,9,m*m,1000]:
            val=sum(w/(x+a) for w,a in zip(c,nodes))
            assert 0<=val<=s.Rational(1,A*m*m)
for m in (2,4,8,16,32,64):
    W=p.mpf(1)/4
    d=W/(m*m)
    nodes=[d+(W-d)*p.sin(p.pi*j/(2*m))**2 for j in range(m+1)]
    weights=[p.fprod(t/(t-w) for t in nodes if t!=w) for w in nodes]
    norm=sum(map(abs,weights))
    assert abs(norm-p.cosh(2*m*p.atanh(p.mpf(1)/m)))<p.mpf('1e-65')
    atoms=[(k,sg*2*l/w) for w,l in zip(nodes,weights) for k,sg in [(w,1),(w/2,-1)]]
    assert abs(sum(b for u,b in atoms))<p.mpf('1e-65')
    assert sum(abs(b) for u,b in atoms)<=4*m*m*norm/W
    assert abs(sum(u*abs(b) for u,b in atoms)-3*norm)<p.mpf('1e-65')
    errs=[abs(1-sum(u*b/(1+u*(a-1)) for u,b in atoms)) for a in [0,1,2,3]]
    assert max(errs)<3*norm*p.power(.5,m+1)/.5
    print(m,'TV',float(sum(abs(b) for u,b in atoms)),'maximum test error',float(max(errs)))
h,t,c=s.symbols('h t c',positive=True)
N=h**(-s.Rational(1,2))
K=lambda z:1/(z*z+t*t)
F=s.cancel((1+c*h)*4*N**2*(K(N)-K(2*N))/3)
assert s.simplify(s.diff(F,h).subs(h,0)-c+5*t**2/4)==0
G=c*h**3*(K(h)-K(1))
assert s.limit(G/h,h,0)==0 and s.limit(G.subs(t,0)/h,h,0)==c
print('PASS residues, constructive norm, energy and protected bounds, separate IR and UV controls')
