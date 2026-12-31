"""D367: does D370's massless D3 scalar loop, V = c (h r^2 - 3 r), move any row of the light integral?
Row n: leading weight r^(2n+2) e^(-a r^2) dr with r=|W|, and Z = h r ~ Gamma(3,1).
Built from the SWY measure here, not copied from D370.  Also: size of each half on its own."""
import sympy as sp
r,h,a=sp.symbols('r h a',positive=True)
def row(V,n):
    # d^6chi ~ h^2 dh, d^4w ~ r dr, eight lambda/mu ~ r^4, 2n sources ~ r^(2n)
    w=h**2*r*r**4*r**(2*n)
    f=lambda x: sp.integrate(sp.integrate(sp.expand(x*w)*sp.exp(-h*r),(h,0,sp.oo),conds='none')*sp.exp(-a*r**2),(r,0,sp.oo),conds='none')
    return sp.simplify(f(V)/f(sp.Integer(1)))
for n in range(4):
    t1,t2=row(h*r**2,n),row(-3*r,n)
    print('n =',n,' h r^2:',t1,'  -3r:',t2,'  sum:',sp.simplify(t1+t2)); assert sp.simplify(t1+t2)==0 and t1!=0
print('PASS: zero in every row; each half alone is not')
