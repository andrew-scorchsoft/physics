import sympy as s
from itertools import product
y,a,r,l=s.symbols('y a r l', positive=True)
f=s.exp(-a*y)*y**(-r)
lhs=s.simplify((y*y*(s.diff(f,y,2)-a*a*f)-l*f)/f)
assert s.simplify(lhs-(2*a*r*y+r*(r+1)-l))==0
assert s.simplify(8*s.pi**5/(852480*s.pi)-s.pi**4/106560)==0
for p in [2,3,5,7]:
    lines=[frozenset({(t,t*m%p) for t in range(p)}) for m in range(p)]
    lines.append(frozenset({(0,t) for t in range(p)}))
    for r,q in product(product(range(p),repeat=2),repeat=2):
        rank=0 if r==q==(0,0) else 2 if (r[0]*q[1]-r[1]*q[0])%p else 1
        assert sum(r in L and q in L for L in lines)==[p+1,1,0][rank]
u,c,d,p=s.symbols('u c d p',positive=True)
g=c*d/(c+d)
D=(c+d)*(u+g)
w=u/D**2/(u+g)
# measure du dc dd scales as p³
assert s.simplify(p**3*w.subs({u:p*u,c:p*c,d:p*d},simultaneous=True)/w)==1/p
print('Independent Fourier and rank/mass-measure checks pass.')
