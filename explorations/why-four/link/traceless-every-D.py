"""First-order check in D=n+2, flat ball, any source: is A - n(n+1)/(2R^2) V_D matched to the conformal boost energy?
A linear, rotation-invariant functional sees only the l=0 part of the source, so spherical symmetry is enough."""
import sympy as sp
n,R,u,U,k,t,r,e,m=sp.symbols('n R u U k t r e m',positive=True); th=sp.symbols('th')
# 1. change of R^2 zeta when p moves up at unit rate, q fixed: dt0=1/2,dR=-1/2 ; evaluated on p's cone t=u-R,r=u
t0,S=sp.symbols('t0 S')
zt=(S**2-(t-t0)**2-r**2)/(2*S); zr=-(t-t0)*r/S
def d(f): return (sp.diff(f,t0)/2-sp.diff(f,S)/2).subs({t0:0,S:R}).subs({t:u-R,r:u})
Dt,Dr=[sp.simplify(d(S**2*z)) for z in (zt,zr)]
# l=(1,1), k=(1,-1)/2 : zeta = a l + b k -> a+b/2=Dt, a-b/2=Dr
al=sp.expand((Dt+Dr)/2); bk=sp.expand(Dt-Dr); print('d(R^2 zeta)= (',sp.factor(al),') l + (',bk,') k')
# 2. matching T_ll part with T_ll=u^m, u'' eq: rho''=(8piG/n) u T_ll ; divide everything by 8 pi G
rho=u**(m+3)/(n*(m+2)*(m+3))
geo=R**2*sp.Rational(1,2)*n*(n-1)*(n-2)*R**(n+m+1)/((n+m+1)*n*(m+2)*(m+3)) \
   -n*(n+1)/2*n*R**(n+m+3)/((n+m+3)*n*(m+2)*(m+3)) + n*R**n*R**(m+3)/(n*(m+2)*(m+3))
c=sp.Poly(al,u); en=sum(co*R**(n+m+p+1)/(n+m+p+1) for (p,),co in c.terms())   # int u^n al T_ll
print('T_ll part, geometry + energy =',sp.simplify(sp.together((geo+en)/R**(n+m+3))))
# T_lk part: geometry  R^2 int u^n T_lk ; energy bk int u^n T_lk
print('T_lk part =',sp.simplify(R**2+bk))
