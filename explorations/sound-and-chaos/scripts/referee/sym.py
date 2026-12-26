# independent symbolic checks: (a) operator from Einstein+scalar eqs, (b) e.Le, (c) STU family
import sympy as s
b,t,eps,n=s.symbols('b t eps n',positive=True)
# metric -F/S^2 dt^2+dR^2/F+R^2dx_n^2, R=1/b ; verify G_tR and static eqs for n=2,3 by brute force
def einstein(N):
    R=s.Symbol('R',positive=True); F=s.Function('F')(t,R); S=s.Function('S')(t,R)
    x=[t,R]+list(s.symbols('x1:%d'%(N+1))); D=N+2
    g=s.diag(-F/S**2,1/F,*[R**2]*N); gi=g.inv()
    G=[[[sum(gi[i,l]*(s.diff(g[l,j],x[k])+s.diff(g[l,k],x[j])-s.diff(g[j,k],x[l])) for l in range(D))/2 for k in range(D)] for j in range(D)] for i in range(D)]
    def Ric(j,k): return sum(s.diff(G[i][j][k],x[i])-s.diff(G[i][j][i],x[k])+sum(G[i][i][l]*G[l][j][k]-G[i][k][l]*G[l][j][i] for l in range(D)) for i in range(D))
    print('n',N,'R_tR/( -(n/2) F_t/(R F)) =',s.simplify(Ric(0,1)/(-s.Rational(N,2)*s.diff(F,t)/(R*F))))
    # null comb: R_RR + R_tt S^2/F^2 -> n S_R/S /R sign
    print('   (R_tt S^2/F^2+R_RR) at static:',s.simplify((Ric(0,0)*S**2/F**2+Ric(1,1)).subs(s.diff(F,t),0).subs(s.diff(S,t),0).doit()))
    # xx component static
    print('   R_xx:',s.simplify(Ric(2,2)))
for N in (2,3): einstein(N)
# e.Le identity: single scalar, X_phi = q b^(n+2)(b r phi_b)_b/..., Hess X e^2 via d/db
u,C,q,f,K=[s.Function(z)(b) for z in 'u C q f K'.split()]; Q=s.Symbol('Q',positive=True)
rules={q.diff(b):u*q/b,f.diff(b):-C*b**n/q,C.diff(b):-Q**2*b**(n-2)*K/q}
def red(e):
    for _ in range(4): e=e.doit().subs(rules)
    return e
def D(e): return red(s.diff(e,b))
e=s.sqrt(2*n*u); r=q*f/b**(n+1)
A=D(b*r*e/b)                       # X_phi/(q b^(n+2)), X_phi at fixed b
Xphi=A*q*b**(n+2)
# d/db X_phi(phi(b),b)= X_phiphi phi_b + partial_b ; X=U+Q^2 b^(2n)K/2, partial_b X_phi = 2n/b*Q^2 b^(2n)K_phi/2
Xpp_phib=D(Xphi)-n*Q**2*b**(2*n-1)*(K.diff(b)*b/e)
Le=-D(b*r*D(e))+Xpp_phib*b/(q*b**(n+2)) - D(r*e*e)/n*e   # Hess*e = X_pp phi_b b
w=Q**2*b**(n-1)*K/(q*C)
lhs=s.simplify(red(e*Le)); rhs=-n*D(C*(n-1+u+w))
print('e.Le identity residual (needs static Einstein eqs):',s.simplify(red(lhs-rhs)))
print('scalar eq consistency: X_b check'); 
X=n*q*b**(n+2)*D(r)
print(s.simplify(red(D(X)-Xphi*e/b-n*Q**2*b**(2*n-1)*K)))
