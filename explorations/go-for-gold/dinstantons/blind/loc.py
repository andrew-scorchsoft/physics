# fixed-point sum for the paper's integral (Zk3) [U(1) instanton chi_y-like sum], with CM factor stripped
import sympy as sp
from sympy.utilities.iterables import partitions
e1,e2,m,q=sp.symbols('e1 e2 m q'); e=e1+e2
def tangent(Y): # weights of T Hilb^k at Young diagram Y (rows)
    Yt=[sum(1 for r in Y if r>j) for j in range(Y[0])]; w=[]
    for i,r in enumerate(Y):
        for j in range(r):
            a=r-j-1; l=Yt[j]-i-1
            w+= [e1*(l+1)-e2*a, -e1*l+e2*(a+1)]
    return w
def Z(k):
    s=0
    for p in partitions(k):
        Y=sorted([a for a,c in p.items() for _ in range(c)],reverse=True)
        t=1
        for x in tangent(Y): t*= (x-m)/x
        s+=t
    return sp.factor(sp.together(s))
K=4; z={k:Z(k) for k in range(1,K+1)}
cm=(e1-m)*(e2-m)/(e1*e2); assert sp.simplify(z[1]-cm)==0
ser=sp.series(sp.log(1+sum(sp.Symbol('z%d'%k)*q**k for k in z)),q,0,K+1).removeO()
# check against residue integrand of (Zk3) at k=2
for k in z:
    rel=sp.factor(z[k]/cm)
    conn=sp.factor(sp.simplify(ser.coeff(q,k).subs({sp.Symbol('z%d'%j):z[j] for j in z})/cm))
    print("k",k,"Z_rel(m->0)=",sp.simplify(rel.subs(m,0)),"| Z_rel(m->e1)=",sp.simplify(sp.limit(rel,m,e1)),"| connected/CM (exact, all eps,m)=",conn)
    if k<=2: print("   Z_rel=",rel, "| at eps1=eps2=eps,m=mu eps:",sp.factor(rel.subs({e2:e1,m:q*e1})))
# direct residues of paper's integrand for k=2 
t1,t2=sp.symbols('t1 t2'); P=lambda x:x*(e+x)*(e1-m+x)*(m-e2+x); Q=lambda x:(e1+x)*(e2+x)*(x-m)*(x+m-e)
f=lambda t:(t-m)*(e-m-t)/(t*(e-t))
I=(P(t1-t2)*P(t2-t1))/(Q(t1-t2)*Q(t2-t1))*f(t1)*f(t2)*(-m*0+1)
I=sp.together(I); Pp=sp.diff(P(t1),t1).subs(t1,0)
tot=0
r1=sp.factor(sp.cancel(I*t1).subs(t1,0))
for E in (-e1,-e2): tot+=sp.factor(sp.cancel(r1*(t2-E)).subs(t2,E))
val=sp.factor(sp.simplify(e/(m*(m-e))*Pp/Q(0)*tot)); print("paper k=2 residue sum:",val," ratio to Z_rel:",sp.simplify(val/(z[2]/cm)), " m->0:",sp.simplify(val.subs(m,0)))
