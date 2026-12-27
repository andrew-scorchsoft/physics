# ds2=-a(x)^2 e^{2s}dt2 + b^2 ds2 + dx2 + c^2 dphi2 ; A = e^s H dt. R+6-F^2+P(mu), mu=qA_t/sqrt(-gtt)
import sympy as sp
t,s,x,ph=X=sp.symbols('t s x phi',real=True)
a,b,c,H=[sp.Function(n)(x) for n in 'abcH']; P,R_,n,q=sp.symbols('P R_ n q')  # P,R_: 16piG pressure and energy density
g=sp.diag(-a**2*sp.exp(2*s),b**2,1,c**2); gi=g.inv(); r4=range(4)
G=[[[sum(gi[i,d]*(g[d,j].diff(X[k])+g[d,k].diff(X[j])-g[j,k].diff(X[d])) for d in r4)/2 for k in r4] for j in r4] for i in r4]
Rm=lambda i,j,k,l: G[i][j][l].diff(X[k])-G[i][j][k].diff(X[l])+sum(G[i][k][e]*G[e][j][l]-G[i][l][e]*G[e][j][k] for e in r4)
Rie=[[[[sp.simplify(Rm(i,j,k,l)) for l in r4] for k in r4] for j in r4] for i in r4]
Ric=sp.Matrix(4,4,lambda i,j:sum(Rie[k][i][k][j] for k in r4))
A=[sp.exp(s)*H,0,0,0]; F=sp.Matrix(4,4,lambda i,j:sp.diff(A[j],X[i])-sp.diff(A[i],X[j]))
F2=sum(F[i,j]**2*gi[i,i]*gi[j,j] for i in r4 for j in r4)
u=[-a*sp.exp(s),0,0,0]
E=sp.Matrix(4,4,lambda i,j: sp.simplify(Ric[i,j]+3*g[i,j]-2*(sum(F[i,k]*F[j,k]*gi[k,k] for k in r4)-g[i,j]*F2/4)-sp.Rational(1,2)*((R_+P)*u[i]*u[j]+g[i,j]*(R_-P)/2)))
sg=a*b*c*sp.exp(s)
FU=sp.Matrix(4,4,lambda i,j:F[i,j]*gi[i,i]*gi[j,j])
# dL/dA_t: d_i(4 sg F^{i t}) = - sg*dP/dA_t ... sign: L=-F^2 sg => EL: d_i(-4 sg F^{it}) = sg n q/(a e^s)
Mx=sp.simplify(sum((-4*sg*FU[i,0]).diff(X[i]) for i in r4)-sg*n*q/(a*sp.exp(s)))
print([(i,j) for i in r4 for j in r4 if E[i,j]!=0])
f2=sp.symbols('a2 b2 c2 H2'); fs=[a,b,c,H]; D2=dict(zip([f.diff(x,2) for f in fs],f2))
sol=sp.solve([E[0,0].subs(D2),E[1,1].subs(D2),E[3,3].subs(D2),Mx.subs(D2)],f2,dict=True)[0]
for k in f2: print(k,'=',sp.simplify(sol[k]))
xx=E[2,2]; Gxx=sp.simplify((E[2,2]).subs(D2).subs(sol)); print('xx:',Gxx); print('sx:',E[1,2])
# constraint preservation: d(sx)/dx should vanish using eqs. with dP=n dmu, R_=n mu-P
S=E[1,2]; dS=S.diff(x).subs(D2).subs(sol); 
sb={a.diff(x):sp.solve(S,a.diff(x))[0]}
print('d sx on-shell, n mu=R_+P:',sp.simplify((dS.subs(R_,n*q*H/a-P)).subs(sb)))
K=0
for i in r4:
 for j in r4:
  for k in r4:
   for l in r4:
    if Rie[i][j][k][l]!=0: K+=(g[i,i]*Rie[i][j][k][l])**2*gi[i,i]*gi[j,j]*gi[k,k]*gi[l,l]
print('K=',sp.simplify(K).subs(D2)); print('F2=',sp.simplify(F2))
