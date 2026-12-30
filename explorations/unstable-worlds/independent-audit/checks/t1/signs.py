"""Exact sign certificates from trialq.json by (i) Moebius/Bernstein coefficient positivity in Fractions, (ii) sympy Sturm."""
import json,sys
from fractions import Fraction as Fr
from math import comb
import sympy as sp
def moeb(p,lo,hi):
    """coeffs of (1+t)^n p((lo+hi t)/(1+t)): all one strict sign => no zero on [lo,hi]"""
    n=len(p)-1; A=[Fr(1)]; r=[Fr(0)]*(n+1)
    def mul(a,b):
        o=[Fr(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b): o[i+j]+=x*y
        return o
    for k,c in enumerate(p):
        t=[Fr(1)]
        for _ in range(k): t=mul(t,[lo,hi])
        for _ in range(n-k): t=mul(t,[Fr(1),Fr(1)])
        for i,x in enumerate(t): r[i]+=c*x
    return r
def sign(p,lo,hi,depth=0):
    r=moeb(p,lo,hi)
    if all(x>0 for x in r): return 1,1
    if all(x<0 for x in r): return -1,1
    if depth>12: return 0,0
    mid=(lo+hi)/2; a=sign(p,lo,mid,depth+1); b=sign(p,mid,hi,depth+1)
    return (a[0] if a[0]==b[0] else 0),a[1]+b[1]
IV={'boomerang':(Fr(2),Fr(68645,10000)),'triangle':(Fr(2913,100),Fr(68))}
assert (18-Fr(68645,10000))**2<124 and (Fr(2913,100)-18)**2<124  # intervals contain the true closed ones
x=sp.symbols('x')
def certify(name,n,d,mu):
    n=[Fr(c) for c in n];d=[Fr(c) for c in d]
    L=max(len(n),len(d));n+= [Fr(0)]*(L-len(n));d+=[Fr(0)]*(L-len(d))
    t=[a+mu*b for a,b in zip(n,d)]; lo,hi=IV[name]
    out=[]
    for lab,p in (('N+%s D'%mu,t),('D',d)):
        while p[-1]==0: p=p[:-1]
        s,k=sign(p,lo,hi)
        P=sp.Poly([sp.Rational(c.numerator,c.denominator) for c in reversed(p)],x)
        cr=P.count_roots(sp.Rational(lo.numerator,lo.denominator),sp.Rational(hi.numerator,hi.denominator))
        out.append((lab,'sign',s,'pieces',k,'Sturm roots',cr))
    return out
if __name__=='__main__':
    T=json.load(open('b1/trialq.json'))
    for name,mus in (('triangle',(Fr(41,10),Fr(413,100),Fr(4133,1000),Fr(4134,1000))),('boomerang',(Fr(42,10),Fr(4208,1000),Fr(421,100)))):
        for mu in mus: print(name,[str(z) for z in IV[name]],certify(name,*T[name],mu))
