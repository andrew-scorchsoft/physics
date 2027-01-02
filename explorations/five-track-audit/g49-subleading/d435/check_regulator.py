"""Exact arithmetic only; no certification of corrected H1 assumptions."""
import sympy as s
a,b,m,x=s.symbols('a b m x'); e=a+b
P=x*(x+e)*(x+a-m)*(x+m-b); Q=(x+a)*(x+b)*(x-m)*(x+m-e)
f=(x-m)*(e-m-x)/(x*(e-x)); c=(a-m)*(b-m)/(a*b)
T=s.diff(P,x).subs(x,0)/Q.subs(x,0)
def residue(v):
    return s.factor(T*(P/Q).subs(x,v)*P.subs(x,-v)/s.diff(Q,x).subs(x,-v)*f.subs(x,-v))
A,B=residue(a),residue(b)
assert s.factor(A+B-s.Rational(3,2)-c/2)==0
assert s.factor(-(a-m)*(m-b)/(a*b)-c)==0
assert s.factor(A.subs(m,0)-1)==0 and s.factor(B.subs(m,0)-1)==0
for p,q,far in [(2,0,False),(1,1,False),(0,2,False),(0,1,False),(0,2,True)]:
    n=p+q-1; base=-14*n if far else -8*n-6*q
    d=6*n if far else 4*n+2*q
    assert base+s.Rational(3,2)*d<0
print('PASS fixed-point residues and conditional rank-two shell deletion exponents')
