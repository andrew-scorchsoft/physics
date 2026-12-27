"""SL(10,C), V=(2,1)5: two elements of Sub with the same V and V' but different E => N=0 for ALL representations. Exact rationals."""
from fractions import Fraction as Fr
from collections import Counter
from itertools import combinations
def el(t,s,which):
    z1=s**2; z2=Fr(1)/s**3
    if which==1: X=[z1*t**2,z1,z1/t**2,z2*t,z2/t]; a=t**3
    else: X=[z1*t**4,z1,z1/t**4,z2*t**3,z2/t**3]; a=t
    return a,-a,X
def V(a,X): return Counter([a*x for x in X]+[x/a for x in X])
def E(a,b,X):
    I=[1/x for x in X]; f=lambda X:sum(1/x for x in X)+sum(x*y for x,y in combinations(X,2))
    return (a+1/a-b-1/b)*(f(X)-f(I))
g1=el(Fr(2),Fr(3),1); g2=el(Fr(2),Fr(3),2)
for g in (g1,g2):
    p=1
    for x in g[2]: p*=x
    print("det",p)
print("V equal",V(g1[0],g1[2])==V(g2[0],g2[2]),"V' equal",V(g1[1],[1/x for x in g1[2]])==V(g2[1],[1/x for x in g2[2]]))
print("E",E(*g1),E(*g2),"equal?",E(*g1)==E(*g2))
