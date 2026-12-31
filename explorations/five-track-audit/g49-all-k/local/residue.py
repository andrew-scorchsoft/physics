"""SWY (Zk3) for k=2 with generic m, eps1, eps2 : JK residues with v=(1,1)."""
import sympy as sp
e1,e2,m,t1,t2=sp.symbols('e1 e2 m t1 t2'); e=e1+e2
P=lambda x:x*(e+x)*(e1-m+x)*(m-e2+x); Q=lambda x:(e1+x)*(e2+x)*(x-m)*(x+m-e)
F=lambda t:(t-m)*(m-e+t)/(t*(t-e))
Pp=sp.diff(P(t1),t1).subs(t1,0)
def full(sub):
    S=lambda x:sp.sympify(x).subs(sub)
    x=S(P(t1-t2)*P(t2-t1)/Q(t1-t2)/Q(t2-t1)*F(t1)*F(t2))
    # t1=0 anchor then t2=-Ea ; x2 for S_2
    r1=sp.cancel(sp.cancel(x*t1).subs(t1,0))
    tot=0
    for Ea in (e1,e2,-m,m-e): 
        p=S(-Ea); tot+=sp.cancel(r1*(t2-p)).subs(t2,p)
    return sp.nsimplify(S(e/(m*(m-e))*Pp/Q(0))*tot)   # /2! *2!
pred=lambda s:(2+m*(m-e)/(2*e1*e2)).subs(s)
pred1=1
for s in ({e1:3,e2:5,m:sp.Rational(1,7)},{e1:3,e2:5,m:2},{e1:1,e2:1,m:1},{e1:3,e2:5,m:sp.Rational(1,10**6)},{e1:2,e2:7,m:-11}):
    print(s,'JK/(2 pi i)^2/2! =',full(s),' centred prediction 2+m(m-e)/(2e1e2)=',pred(s))
