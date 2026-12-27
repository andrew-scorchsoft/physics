"""Directed rounding certificate for absolute-weight growth bounds. Python 3."""
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR
from math import factorial
C=getcontext()
C.prec=32
C.rounding=ROUND_CEILING
p=D('3.141592653589793238462643383280')
pm=D('3.141592653589793238462643383279')
coeff={
'K5':('1 -11.162625 34.121125 -54.2645 47.01 -16.704',79403,80000),
'K7':('1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331',2148991,1792000)}
def exp_neg(z):
    return z.copy_negate().exp().next_plus()
def bound(label,e,s,n=512):
    e,s=D(e),D(s)
    a,num,den=coeff[label]; a=list(map(D,a.split()))
    m=len(a); scale=D(den)/num
    B=max(map(abs,a))*scale
    W=D(0)
    for i in range(8*n):
        C.rounding=ROUND_FLOOR
        x=D(i)/n; v=pm*x**4/24
        h=[(((1-e)*v)**j if j else D(1))/factorial(j) for j in range(m)]
        z=(2-e)*v/2
        C.rounding=ROUND_CEILING
        y=D(i+1)/n; w=p*y**4/24
        H=[(((1-e)*w)**j if j else D(1))/factorial(j) for j in range(m)]
        P=D(0)
        for k in range(m):
            q=max(sum(sign*c*(H[j] if sign*c>0 else h[j]) for j,c in enumerate(a[k:])) for sign in (1,-1))
            P+=(e*w)**k/factorial(k)*q**2
        A=min(B,scale*exp_neg(z)*P.sqrt().next_plus())
        W+=(x+y)/(2*n)*exp_neg(s*x)*(p/2*(s*y+D('.75'))).sqrt().next_plus()*A
    # for x >= 8, return to integral sqrt(t^2-x^2) <= t
    W+=B*exp_neg(8*s)*((8*s)**2+3*8*s+3)/s**2
    return 4*p*W/s**2
if __name__=='__main__':
    for label,values in [('K5',['2.00','2.04','2.13','2.39']),('K7',['1.88','1.91','1.99','2.22'])]:
        for e,s in zip(['0.01','0.03','0.1','0.3'],values):
            upper=bound(label,e,s,256)
            print(label,e,s,upper)
            if upper >= 1:
                raise ArithmeticError("test failed")
