"""n12(p1), n12(p2) lie in Q(s2) with [Q(s2):Q]=8; compute the characteristic polynomial exactly."""
import sympy as sp
s,x=sp.symbols('s x'); t=sp.Symbol('t')
p=sp.Poly(2584*s**8-19752*s**7+8689*s**6-459612*s**5+3496182*s**4-459612*s**3+8689*s**2-19752*s+2584,s)
a=t/s; b=1/s; c=1
def q(a,b,c):
    q1=2*a/(3*b*c)*(b**2-5*a**2+c**2-6*b*c+12*a*(b+c))
    q3=(5*(a**4+b**4)-(12*a**2+12*b**2+2*a*b)*a*b-6*(2*a**3+2*b**3-(a+b)*a*b)*c-6*a*b*c**2+12*(a+b)*c**3-5*c**4)/(3*a*b*c)
    return q1,q3
e1=a+b+1;e2=a*b+a+b;e3=a*b
S=-(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2/9-sp.Rational(4,9)*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2
R=sp.Poly(sp.rem(sp.expand(sp.numer(sp.together(S))),t**2-1+6*s-s**2,t),t)
A,B=sp.Poly(R.coeff_monomial(t),s),sp.Poly(R.coeff_monomial(1),s)
inv=lambda P: sp.Poly(sp.invert(P.rem(p),p),s)
T=(-B*inv(A)).rem(p)                               # t as element of Q(s2)
q1,q3=q(a,b,c); r=sp.together((b*c/a+a*b/c*(1+q3/q1))**-1*(a*b/c*(1+q3/q1)+0) if False else (b*c/a*q1+a*b/c*(q1+q3))/(a*c/b*q3+a*b/c*(q1+q3)))
num,den=sp.fraction(r)
def ev(e):
    P=sp.Poly(sp.expand(e),t,s); out=sp.Poly(0,s); pw={0:sp.Poly(1,s)}
    for k in range(1,P.degree(t)+1): pw[k]=(pw[k-1]*T).rem(p)
    for (i,j),co in P.terms(): out=(out+pw[i]*sp.Poly(co*s**j,s)).rem(p)
    return out
N=(ev(num)*inv(ev(den))).rem(p)
M=sp.zeros(8,8)
for j in range(8):
    col=(N*sp.Poly(s**j,s)).rem(p)
    for i in range(8): M[i,j]=col.coeff_monomial(s**i)
cp=sp.factor_list(M.charpoly(x).as_expr()); print('n12 not constant in Q(s2):',N.degree()>0); print('charpoly factors:',cp)
for P,_ in cp[1]: print([z for z in sp.Poly(P,x).nroots(20) if abs(sp.im(z))<1e-15])
