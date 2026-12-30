import sympy as sp
a1,a2,a3,f1,f2,t,u,e2,e3,x=sp.symbols('a1 a2 a3 f1 f2 t u e2 e3 x')
A=[a1,a2,a3]; Ric=lambda i:(lambda a,b,c:(a*a-b*b-c*c+6*b*c)/(a*b*c))(A[i],A[(i+1)%3],A[(i+2)%3])
# R_i = S/3 - X_i/2, X_i=(f_i/a_i)^2, S=sum X  (from a=1/12,b=1/144; see coords11d for the numerical check of Ricci)
R=[Ric(i) for i in range(3)]; S=2*sum(R); X=[2*(S/3-r) for r in R]; F=[sp.together(X[i]*A[i]**2) for i in range(3)]
h=sp.numer(sp.together((F[2]-F[0]-F[1])**2-4*F[0]*F[1])); h=sp.factor(h); print('condition has',len(sp.factor_list(h)[1]),'factors',[q[1] for q in sp.factor_list(h)[1]], 'degrees',[sp.Poly(q[0],a1,a2,a3).total_degree() for q in sp.factor_list(h)[1]])
from sympy.polys.polyfuncs import symmetrize
core=[q[0] for q in sp.factor_list(h)[1] if sp.Poly(q[0],a1,a2,a3).total_degree()>2][0]
s=symmetrize(core,[a1,a2,a3],formal=True); E=s[0]; assert s[1]==0
sy=[q[0] for q in s[2]]; E=sp.expand(E.subs({sy[0]:1,sy[1]:e2,sy[2]:e3})); print('Sigma(e1=1)=',sp.factor(E))
claim=sp.expand((5-22*e2)**2*(4*(1728*t**2+80*t+1)*e2-(1620*t**2+76*t+1)))
mine=sp.expand(E.subs(e3,t*(5-22*e2))); print('ratio to 9 Sigma of paper:',sp.factor(mine/claim)); print('at e2=5/22:',sp.factor(E.subs(e2,sp.Rational(5,22))))
tt=-(u-26)/(27*(u-48)); E2=sp.factor((1620*tt**2+76*tt+1)/(4*(1728*tt**2+80*tt+1))); E3=sp.factor(tt*(5-22*E2)); print('e2',E2,' e3',E3)
print('disc',sp.factor(sp.discriminant(x**3-x**2+E2*x-E3,x)))
print('sum f^2/A^2 =',sp.simplify(sp.together(S-2*(8*(a1*a2+a2*a3+a3*a1)-(a1+a2+a3)**2)/(a1*a2*a3))),'(0 means paper formula 2(8e2-1)/e3 holds)')
