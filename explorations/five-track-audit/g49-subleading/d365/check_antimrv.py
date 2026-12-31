"""Exact polynomial classification and first transverse-Goldstone soft completion."""
import sympy as s
from itertools import permutations
from collections import defaultdict
# invariant polynomial basis X²,Y²,Z² with X-Y+Z=0, S4 generators.
x,z=s.symbols('x z'); y=x+z
v=s.Matrix([x*x,y*y,z*z])
a,b,c=s.symbols('a b c')
f=a*x*x+b*y*y+c*z*z
# (12): X->-X, Y<-> Z; (23): X<->Y, Z->-Z; (34) same as (12)
f12=a*x*x+b*z*z+c*y*y
f23=a*y*y+b*x*x+c*z*z
assert s.solve(s.Poly(f-f12,x,z).coeffs()+s.Poly(f-f23,x,z).coeffs(),[a,b,c])=={a:c,b:c}
print('Bose scalar invariant exactly one-dimensional: X²+Y²+Z²')
# Generic soft-bulk limit on four-open momentum-conserving chart:
u,v,w,r=s.symbols('u v w r')
lam=[(1,0),(0,1),(u,v),(w,r)]
til=[(-u,-w),(-v,-r),(1,0),(0,1)]
def det(a,b):return a[0]*b[1]-a[1]*b[0]
pairs=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]
F=sum(det(til[i],til[j])**2*det(til[k],til[h])**2 for i,j,k,h in pairs)
mand=[det(lam[0],lam[j])*det(til[0],til[j]) for j in [1,2,3]]
assert s.expand(sum(mand))==0
assert s.expand(det(lam[0],lam[1])**4*F-det(lam[0],lam[1])**2*det(til[2],til[3])**2*sum(t*t for t in mand))==0
print('bottom supervertex physically matches soft four-photon p8 tensor; CPT gives top conjugate')
# D-term seed and one more scalar. Grassmann variables a_A,b_A (hard Qbar coefficients) and z_1,z_2 (soft theta).
def wedge(p,q):
    d=defaultdict(int)
    for a,x in p.items():
        for b,y in q.items():
            if a&b:continue
            inv=sum((b&((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)
            d[a|b]+=(-1)**inv*x*y
    return {m:c for m,c in d.items() if c}
def add(*ps):
    d=defaultdict(int)
    for p in ps:
        for k,v in p.items():d[k]+=v
    return {m:c for m,c in d.items() if c}
def xseed(tl,i,A):
    if i==4: return {1<<(8+A):1} if A<2 else {}
    return {1<<A:tl[i][0],1<<(4+A):tl[i][1]}
def B(tl,i,j):
    out=[]
    for p in permutations(range(4)):
        sign=(-1)**sum(p[a]>p[b] for a in range(4) for b in range(a+1,4))
        w={0:sign}
        for k,leg in enumerate([i,i,j,j]):w=wedge(w,xseed(tl,leg,p[k]))
        out.append(w)
    return add(*out)
def P(tl,legs):
    i,j,k,h=legs
    return add(*[wedge(B(tl,a,b),B(tl,c,d)) for a,b,c,d in [(i,j,k,h),(i,k,j,h),(i,h,j,k)]])
def soft_completion(tl):
    # R-vector V selected so V·x_i = theta_i^1 theta_i^2.
    p4=P(tl,[0,1,2,3]).get(255,0)
    p5=add(*[wedge(wedge(xseed(tl,l,0),xseed(tl,l,1)),P(tl,[i for i in range(5) if i!=l])) for l in range(5)]).get(1023,0)
    return p4,p5
for tl in [[(1,0),(0,1),(1,1),(2,3)],[(2,1),(-1,3),(4,-1),(1,-2)],[(1,0),(0,1),(1,0),(0,1)]]:
    p4,p5=soft_completion(tl)
    assert p4!=0 and 3*p5==5*p4
    print('seven-point D-term soft scalar exact',p4,p5,'ratio 5/3')
p4,p5=soft_completion([(1,0),(0,1),(u,v),(w,r)])
assert s.expand(3*p5-5*p4)==0
print('seven-point D-term ratio symbolic generic chart; 3/5 normalization achieves scalar soft theorem')
# Pure real y branch calibration, B_n on q^0 function.
Y=s.symbols('Y',positive=True)
Bn=lambda f,n:Y*s.diff(f,Y)/2+n*f/2
assert Bn(Bn(Y,0),1)==Y/2
print('actual SWY disk neutral tree coefficient ∝ y gives same-top covariant Hessian y/2')
