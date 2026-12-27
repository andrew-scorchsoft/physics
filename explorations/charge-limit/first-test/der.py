import sympy as s, pickle
t,x,y,p=s.symbols('t x y p'); q,m2=s.symbols('q m2')
A,B,E,h,f=[s.Function(n)(y) for n in 'ABEhf']
X=[t,x,y,p]; g=s.diag(-A*s.exp(-2*x),B,1,E); gi=g.inv()
G=[[[sum(gi[a,d]*(g[d,b].diff(X[c])+g[d,c].diff(X[b])-g[b,c].diff(X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
def Ric(b,c):
    return s.simplify(sum(G[a][b][c].diff(X[a])-G[a][b][a].diff(X[c])+sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a] for d in range(4)) for a in range(4)))
At=[h*s.exp(-x),s.S(0),s.S(0),s.S(0)]
F=s.Matrix(4,4,lambda a,b:At[b].diff(X[a])-At[a].diff(X[b]))
Fu=gi*F*gi  # F^{ab} (symmetric gi)
F2=s.simplify(sum(F[a,b]*Fu[a,b] for a in range(4) for b in range(4)))
A2=gi[0,0]*At[0]**2
def eq(a,b):
    T=2*(sum(F[a,c]*F[b,d]*gi[c,d] for c in range(4) for d in range(4))-g[a,b]*F2/4)
    dd=(f.diff(X[a])*f.diff(X[b])+q**2*f**2*At[a]*At[b])
    return s.simplify(Ric(a,b)+3*g[a,b]-T-4*dd-2*m2*f**2*g[a,b])
sg=s.exp(-x)*s.sqrt(A*B*E)
mx=s.simplify(sum((sg*Fu[a,0]).diff(X[a]) for a in range(4))/sg-2*q**2*f**2*gi[0,0]*At[0])
sc=s.simplify(sum((sg*gi[a,a]*f.diff(X[a])).diff(X[a]) for a in range(4))/sg-q**2*A2*f-m2*f)
eqs=[eq(0,0),eq(1,1),eq(3,3),mx,sc]; con=[eq(1,2),eq(2,2)]
dd=[u.diff(y,2) for u in (A,B,E,h,f)]
sol=s.solve([s.simplify(e.subs(x,0)) for e in eqs],dd,dict=True)[0]
S=s.symbols('a b e H F_ a1 b1 e1 H1 F1'); 
rep=[(u.diff(y),S[i+5]) for i,u in enumerate((A,B,E,h,f))]+[(u,S[i]) for i,u in enumerate((A,B,E,h,f))]
rh=[s.simplify(sol[d].subs(rep)) for d in dd]
cons=[s.simplify(c.subs(x,0).subs({d:sol[d] for d in dd}).doit().subs(rep)) for c in con]
for r in rh: print(r)
print('con',cons)
open('rhs.py','w').write('from math import *\ndef rhs(a,b,e,H,F_,a1,b1,e1,H1,F1,q,m2):\n    return ('+','.join(map(str,rh))+')\ndef con(a,b,e,H,F_,a1,b1,e1,H1,F1,q,m2):\n    return ('+','.join(map(str,cons))+')\n')
