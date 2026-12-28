"""Scalar (electric) modes in any D = n+2, tested on monomials P=r^s, P'=r^t: every integral is then a rational function of s,t,l,n.  R=1.
Same starting formula as referee-2-algebra.py.  Prints Q-K minus a proposed closed form (0 = proved for all power series), seconds."""
import sympy as sp
s,t,l,n=sp.symbols('s t l n'); L=l+n/2-1; LL=L*(L+1); la=l*(l+n-1); q=sp.Rational; F=sp.factor
I=lambda m:1/(m+1); Ib=lambda m:(I(m)-I(m+2))/2                 # int_0^1 r^m, int beta r^m
def ten(s):  # coefficients of r^(s-n/2-2) in the orthonormal components (nn, nA, AB tracefree) of the TT tensor from r^s
    e=s-n/2-2; b=((e+n)+1)/la; tf=((e+n+1)*b-q(1)/n)*n/((n-1)*(la-n))   # K_nA=r b r^e ; angular divergence
    return (sp.Integer(1),b,tf)
ip=lambda s,t:(lambda a,b:a[0]*b[0]*(1+1/n)+2*la*a[1]*b[1]+(n-1)/n*la*(la-n)*a[2]*b[2])(ten(s),ten(t))   # times r^(s+t-4)
D=lambda s:LL-s*(s-1)                                               # D r^s = D(s) r^(s-2)
N=F(sp.limit(sp.cancel(ip(s,s)/s**4),s,sp.oo)); print('N =',N)
print('N check: weight-one density is N DP DP + total derivative:',F(sp.cancel((ip(s,t)-N*D(s)*D(t)).subs(t,3-s))))
# K data
QK=ip(s,t)*Ib(s+t-4)/2-1/(2*l*(l-1)); K=N*D(s)*D(t)*Ib(s+t-4)/2
conj=(n-1)/2*N*(s-L-1)*(t-L-1)*I(s+t-2)
print('K data, any n: Q-K-(n-1)/(2R) N int (P\'-(L+1)P/r)^2 =',F(sp.cancel(sp.together(QK-K-conj))))
# h data
hh=(ip(s,t-2)*D(t)+ip(s-2,t)*D(s))/2                             # h.(-lap)h, times r^(s+t-6)
an=ten(s); at=ten(t); e=lambda s:s-n/2-2
edge=ip(s,t)/16-(1+2*la*an[1]*at[1])/8+(e(s)/2+(n+2)/2)*(e(t)/2+(n+2)/2)/(2*(la-n))
Qh=hh*Ib(s+t-6)/8-(n+1)*ip(s,t)*I(s+t-4)/16+edge
Kh=N*D(s)*D(t)/8*(((s-2)*(t-2)+LL)*Ib(s+t-6))
d=F(sp.cancel(sp.together(Qh-Kh))); print('h data, any n: Q-K =',d)
print('   at n=2:',F(d.subs(n,2)),'  n=3:',F(d.subs(n,3)),'  n=4:',F(d.subs(n,4)))
