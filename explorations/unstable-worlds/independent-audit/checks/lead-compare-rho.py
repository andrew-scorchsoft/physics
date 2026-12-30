# Is B1's blind characteristic polynomial the same function as Gravity 36's rho_s? Exact, for s=1 and s=4.45/4.
import ast,json,os,re
from fractions import Fraction
from flint import fmpq,fmpq_poly
here=os.path.dirname(os.path.abspath(__file__)); ref=os.path.join(here,'..','..','checks','referee-1-flag8.py')
src=open(ref).read(); i=src.index('NUM={'); j=src.index('}',i); 
NUM=eval(src[i+4:j+1],{'Fraction':Fraction,'F':Fraction,'fr':Fraction})
q=lambda s:fmpq(*[int(t) for t in str(s).split('/')]) if '/' in str(s) else fmpq(int(s))
P=[fmpq_poly([q(c) for c in p]) for p in json.load(open(os.path.join(here,'b1','P.json')))['charpoly_coefficients_low_first_then_common_denominator']]
co,den=P[:12]+[P[12]],P[12]
a,b=fmpq_poly([256,4]),fmpq_poly([-2,1])            # u=a/b
def hom(p,n):                                        # b^n p(a/b)
    s=fmpq_poly([0])
    for k in range(p.degree()+1): s+=p[k]*a**k*b**(n-k)
    return s
for s,v in NUM.items():
    num,d=v; s=Fraction(s); print('bound m^2L^2 = -',s)
    n=fmpq_poly([q(c) for c in reversed(num)]) if isinstance(num,(list,tuple)) else None
    U=hom(n,31); V=hom(fmpq_poly([-48,1])**7*fmpq_poly([928,-16,1])**12,31)*q(d)
    lam=-fmpq(s.numerator,s.denominator)      # stored keys are the bound itself, 4 and 4.45; val=fmpq_poly([0])
    for c in reversed(co): val=val*lam+c             # den*prod(lam-x_i)
    # rho=prod(s+x/4)=4^-12 prod(x-lam)=4^-12 prod(lam-x) (12 factors, s=-lam/4)
    print('  identical as functions on the whole curve:', val*V==U*den*fmpq(4)**12)
