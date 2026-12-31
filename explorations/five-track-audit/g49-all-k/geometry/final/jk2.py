# k=2 regulated residue (SWY C.24-type formula), exact sympy, poles = Young diagrams
import sympy as sp
e1,e2,m,t=sp.symbols('e1 e2 m t'); e=e1+e2
P=lambda x:x*(e+x)*(e1-m+x)*(m-e2+x)
Q=lambda x:(e1+x)*(e2+x)*(x-m)*(x+m-e)
Pp0=e*(e1-m)*(m-e2)
f=lambda t:(t-m)*(m-e+t)/(t*(t-e))
t1,t2=sp.symbols('t1 t2')
F=(e/(m*(m-e)))*(Pp0/Q(0))*P(t1-t2)*P(t2-t1)/(Q(t1-t2)*Q(t2-t1))*f(t1)*f(t2)
# k! x residue at t1=0 then t2=-e1 or -e2 ; divide by k!
R1=sp.simplify(sp.cancel(sp.together(F*t1)).subs(t1,0))
tot=0
for p in (-e1,-e2):
    tot+=sp.limit(sp.cancel(sp.together(R1*(t2-p))),t2,p)
tot=sp.factor(sp.simplify(tot)); print(tot)
print('minus claim:',sp.simplify(tot-(2+m*(m-e)/(2*e1*e2))), sp.simplify(tot+(2+m*(m-e)/(2*e1*e2))))
# k=1
F1=(e/(m*(m-e)))*f(t); print('k1',sp.simplify(sp.limit(F1*t,t,0)))
