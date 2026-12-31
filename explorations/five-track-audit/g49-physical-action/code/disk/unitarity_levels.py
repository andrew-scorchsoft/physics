"""Residues of the ordered D5/D9 amplitude in the D5-D5 channel, s=n (a'=1), t=n(c-1)/2, c=cos(theta).
4=conj(1),3=conj(2): singlet amplitude 2A_a+A_b, triplet amplitude A_b.  M=-2g^2 A, so M=+g^2.../(m^2-s) needs
Res_{s=n}A to have non-negative Gegenbauer C^{3/2}_l (SO(5)) coefficients.  sigma as in amplitude_D5D9.py"""
from sympy import *
x,c,q,t=symbols('x c q t')
NM=9
# F(x) series: K=(pi/2) sum ((1/2)_n/n!)^2 x^n
k=sum((binomial(2*n,n)/Integer(4)**n)**2*x**n for n in range(NM+2))
Fs=series(k**-2,x,0,NM+1).removeO()
def coef(expr_t,n,extra):   # x^n coefficient of extra*(1-x)^{expr_t}
    p=sum(binomial(expr_t,j).expand(func=True)*(-x)**j for j in range(n+1))
    return expand(sum(Poly(extra,x).coeff_monomial(x**j)*(-1)**(n-j)*ff(expr_t,n-j)/factorial(n-j) for j in range(n+1)))
def geg(p):
    out={};p=Poly(p,c)
    while not p.is_zero:
        l=p.degree();G=Poly(gegenbauer(l,Rational(3,2),c),c);r=p.LC()/G.LC();out[l]=r;p=p-r*G
    return out
for sg in (1,-1):
    print("sigma=%+d"%sg)
    for n in range(1,NM):
        tt=Rational(n,2)*(c-1);u=-n-tt
        Fp=diff(Fs,x)
        # integral x^{-n'-...}: A_a: coefficient of x^{n} in uF(1-x)^-t  + x^{n-1} in sg F'(1-x)^-t ; residue sign -1
        Ra=-(u*coef(-tt,n,Fs)+sg*coef(-tt,n-1,Fp)); Rb=-(u*coef(-tt-1,n-1,Fs)-sg*coef(-tt,n-1,Fp))
        S=geg(expand(2*Ra+Rb));T=geg(expand(Rb))
        bad=[('S',l,float(v)) for l,v in S.items() if v<0]+[('T',l,float(v)) for l,v in T.items() if v<0]
        print(" n=%d singlet spins %s triplet spins %s negative: %s"%(n,sorted(S),sorted(T),bad))
