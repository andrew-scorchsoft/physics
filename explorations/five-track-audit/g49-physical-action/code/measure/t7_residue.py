"""k=2 iterated (JK, v=(1,1)) residue of SWY's own deformed integrand; compare with (a+3)/2, a=(e1-m)(e2-m)/(e1 e2)."""
from sympy import *
t1,t2=symbols('t1 t2')
def z2(e1,e2,m):
    e=e1+e2
    P=lambda x:x*(e+x)*(e1-m+x)*(m-e2+x); Q=lambda x:(e1+x)*(e2+x)*(x-m)*(x+m-e)
    pref=e/(m*(m-e))*((e*(e1-m)*(m-e2))/Q(0))
    I=prod(cancel(P(s*(t1-t2))/Q(s*(t1-t2))) for s in(1,-1))*prod((t-m)*(e-m-t)/(t*(e-t)) for t in(t1,t2))
    tot=0
    # anchor t1=0 then poles t2=-e1,-e2,m,m-e... all with t2=t1-E_alpha ; plus t2=0 (vanishes)
    r1=cancel(I*t1).subs(t1,0)
    for E in(e1,e2,-m,m-e,0):
        tot+=residue(together(r1),t2,-E)
    return simplify(pref*tot)     # times k! (S_2) / k! ; overall sign convention fixed by m->0
for v in[(Rational(1),Rational(3),Rational(1,7)),(Rational(2),Rational(5),Rational(23,2)),(Rational(1),Rational(3),Rational(1)+Rational(1,10**6)),(Rational(1),Rational(3),Rational(1,10**6))]:
    e1,e2,m=v;a=(e1-m)*(e2-m)/(e1*e2)
    print(v,' residue =',z2(*v),' (a+3)/2 =',(a+3)/2, float((a+3)/2))
