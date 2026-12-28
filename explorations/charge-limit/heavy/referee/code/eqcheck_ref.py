# paper eqs -> static round ansatz ds2=-e^{2a}dt2+dl2+R2 dOm2, A=A dt, phi real
import sympy as sp
t,l,th,ph=X=sp.symbols('t l theta phi'); q,m2=sp.symbols('q m2')
a,R,A,f=[sp.Function(n)(l) for n in ('a','R','A','f')]
g=sp.diag(-sp.exp(2*a),1,R**2,R**2*sp.sin(th)**2); gi=g.inv()
G=[[[sum(gi[i,s]*(g[s,j].diff(X[k])+g[s,k].diff(X[j])-g[j,k].diff(X[s])) for s in range(4))/2 for k in range(4)] for j in range(4)] for i in range(4)]
def Ric(j,k): return sum(G[i][j][k].diff(X[i])-G[i][j][i].diff(X[k])+sum(G[i][i][s]*G[s][j][k]-G[i][k][s]*G[s][j][i] for s in range(4)) for i in range(4))
Av=[A,0,0,0]; F=sp.Matrix(4,4,lambda i,j: sp.diff(Av[j],X[i])-sp.diff(Av[i],X[j]))
F2=sum(F[i,j]*F[i,j]*gi[i,i]*gi[j,j] for i in range(4) for j in range(4))
D=[-sp.I*q*A*f, f.diff(l),0,0]; Dc=[sp.I*q*A*f,f.diff(l),0,0]
E=[sp.simplify(Ric(i,i)+3*g[i,i]-2*(sum(F[i,c]*F[i,c]*gi[c,c] for c in range(4))-g[i,i]*F2/4)-4*sp.expand(D[i]*Dc[i])-2*m2*g[i,i]*f**2) for i in range(4)]
b,Ef,a1=sp.symbols('b E a1')
# my system
Ap=Ef*sp.exp(a)
app=3+Ef**2+4*q**2*b**2*f**2-2*m2*f**2-a1**2-2*a1*R.diff(l)/R
Rpp=a1*R.diff(l)-2*R*(f.diff(l)**2+q**2*b**2*f**2)
sub=lambda e: sp.simplify(e.subs(a.diff(l,2),app).subs(R.diff(l,2),Rpp).subs(A.diff(l),Ap).subs(a.diff(l),a1).subs(A,b*sp.exp(a)))
r=[sub(e) for e in E]
print('tt',r[0]); print('ll',sp.simplify(r[1])); print('thth',sp.simplify(r[2]))
print('ll + 2thth/R^2 combination', sp.simplify(r[1]*R**2-2*r[2]), ' <- constraint is common factor?')
