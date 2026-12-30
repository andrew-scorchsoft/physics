# Is B1's blind curve the same as Gravity 36's? Both scale so e1=1.
import sympy as sp
u,m=sp.symbols('u m')
e2u=(u**2-8*u+720)/(4*(u**2+512)); e3u=(u-26)*(u**2-88*u+2800)/(54*(u-48)*(u**2+512))
e2m=(m**2-4*m+103)/(3*(m**2+128)); e3m=(m-14)*(7*m**2-88*m+346)/(162*(m-8)*(m**2+128))
# t=e3/(5-22 e2) is one-to-one on the curve, so it fixes the map
tu=sp.factor(sp.cancel(e3u/(5-22*e2u))); tm=sp.factor(sp.cancel(e3m/(5-22*e2m))); print('t(u)=',tu,' t(m)=',tm)
um=sp.solve(sp.numer(sp.together(tu-tm)),u); print('u(m)=',[sp.factor(x) for x in um])
for x in um:
    print('e2 match',sp.simplify(e2u.subs(u,x)-e2m)==0,' e3 match',sp.simplify(e3u.subs(u,x)-e3m)==0)
    f=sp.lambdify(m,x); print({k:float(f(v)) if v!=2 else x.subs(m,2) if sp.denom(sp.together(x)).subs(m,2)!=0 else 'infinity' for k,v in dict(m2=2,mbm=2.39850378,end1=float(18-2*sp.sqrt(31)),end2=float(18+2*sp.sqrt(31)),worst=49.14134794,m68=68).items()})
print('G36 pieces: [8,',float(36-4*sp.sqrt(31)),'] and [',float(36+4*sp.sqrt(31)),', infinity]')
