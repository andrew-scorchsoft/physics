"""Exact open-channel level split of H and of the order-A edge term (S=1).  Polynomials in Y=X/2pi times p^n, p=e^{-X/2}."""
import numpy as np, sympy as sp
from fractions import Fraction
Y,h=sp.symbols('Y h');NL=7
CO=(sp.Rational(53,4),-154,-sp.Rational(27,4),-sp.Rational(11,2))
def level_polys():
    p=sp.symbols('p');t3=1+2*sum(p**(k*k) for k in range(1,4));t4=t3.subs(p,-p)
    t2_4=16*p*sum(p**(k*(k+1)) for k in range(3))**4
    E=1-24*sum(sp.divisor_sigma(k,1)*p**(2*k) for k in range(1,4))
    Ep=-(Y**2*E-6*Y/sp.pi)
    e=Y**2*t4**4/16*(CO[0]*Y**4*t3**4*t2_4+CO[1]*Y**4*t4**8/256+CO[2]*Y**2*(t3**4+t2_4)/2*Ep+CO[3]*Ep**2)
    P=sp.Poly(sp.expand(e),p);return [sp.expand(P.coeff_monomial(p**n)) for n in range(NL)]
LP=level_polys();LF=[sp.lambdify(Y,l,'numpy') for l in LP];C=(2*np.pi)**11/2
def Hlev(X,n):return C*LF[n](X/2/np.pi)*np.exp(-n*X/2)
if __name__=='__main__':
    from gform import g_form
    import mpmath as m
    for n in range(4):print('level',n,LP[n])
    for X in (3.,6.,10.,20.):print(X,'sum of',NL,'levels',sum(Hlev(X,n) for n in range(NL)),'exact',float(C*float(g_form(m.mpf(X)))),'levels 0,1,2:',[float('%.5g'%Hlev(X,n)) for n in range(3)])
