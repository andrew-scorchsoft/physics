"""Part 1 exact checks. Run: python3 part1.py"""
from sympy import *
a,b,c,y,z,m,s,t=symbols('a b c y z m s t')
e1=a+b+c;e2=a*b+b*c+c*a;e3=a*b*c
Ric=lambda p,q,r:(p**2-q**2-r**2+6*q*r)/e3
R=[Ric(a,b,c),Ric(b,c,a),Ric(c,a,b)]; SR=sum(R)
x2=[factor(2*(Rational(2,3)*SR-r)) for r in R]            # x_i^2 = (beta_i/a_i)^2
N=lambda p,q,r:-5*p**2+q**2+r**2+12*p*(q+r)-6*q*r
assert simplify(x2[0]-2*N(a,b,c)/(3*e3))==0
bet=[A**2*q for A,q in zip((a,b,c),x2)]                    # beta_i^2
# paper's f1^2,f2^2,f1f2 (R^4 absorbed)
f1=2*a/(3*b*c)*(b**2-5*a**2+c**2-6*b*c+12*a*(b+c)); f2=2*b/(3*a*c)*(a**2-5*b**2+c**2-6*a*c+12*b*(a+c))
f12=(5*(a**4+b**4)-(12*a**2+12*b**2+2*a*b)*a*b-6*(2*a**3+2*b**3-(a+b)*a*b)*c-6*a*b*c**2+12*(a+b)*c**3-5*c**4)/(3*a*b*c)
print('paper q1,q2,q3 = beta1^2,beta2^2,beta1 beta2:',[simplify(v) for v in (f1-bet[0],f2-bet[1],f12-(bet[2]-bet[0]-bet[1])/2)])
Sig=-Rational(1,9)*(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2-Rational(4,9)*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2
print('(q3^2-q1q2)/Sigma =',factor(cancel(together(f12**2-f1*f2)/Sig)))
# parametrisation
Y=(m**2-4*m+103)/(3*(m**2+128)); Z=(m-14)*(7*m**2-88*m+346)/(162*(m-8)*(m**2+128))
SY=expand(9*Sig.subs({}) ) if False else -(1-4*y)*(5-22*y)**2-4*(19-80*y)*(5-22*y)*z+108*(64*y-15)*z**2
print('Sigma(y(m),z(m)) =',simplify(SY.subs({y:Y,z:Z})),'; check SY=9Sigma|e1=1:',expand(SY.subs({y:e2,z:e3})-9*Sig).subs(c,1-a-b).expand())
Dm=factor((Y**2-4*Y**3-4*Z+18*Y*Z-27*Z**2)); print('cubic discriminant',Dm)
print('scalar curvature*2 = S =',factor(2*(8*Y-1)/Z))
# product beta1 beta2 beta3 squared
sym=lambda expr: factor(expr)
pr=expand(N(a,b,c)*N(b,c,a)*N(c,a,b))
from sympy.polys.polyfuncs import symmetrize
q,_ ,mp=symmetrize(pr,[a,b,c],formal=True); assert _==0
E1,E2,E3=[k for k,_ in mp]
prm=factor(q.subs({E1:1,E2:Y,E3:Z})); print('N1N2N3(m) =',prm)
# extremality R_1=0
u=1/s**2+1-6/s   # a1^2 with a3=1,a2=1/s
q1=symbols('q1')
Sp=Poly(expand(numer(together((9*Sig).subs({b:1/s,c:1})))),a)
ev=sum(co*(u**(k//2)) for (k,),co in Sp.terms() if k%2==0); od=sum(co*(u**((k-1)//2)) for (k,),co in Sp.terms() if k%2)
el=factor(together(ev**2-u*od**2)); print('eliminant',el)
Pp=-2584*(1+s**8)-19752*s*(1+s**6)+8689*s**2*(1+s**4)-459612*s**3*(1+s**2)+3496182*s**4
print('printed P real roots',[N_ for N_ in Poly(Pp,s).nroots() if abs(im(N_))<1e-9])
