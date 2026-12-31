# Exact independent bosonized spin-charge classification and spectral frame check.
from fractions import Fraction as F
from itertools import product
import sympy as s
import mpmath as mp

# SO6 spin weights (2*weight) with chirality from number of minuses parity.
L6 = [v for v in product((-1,1), repeat=3) if v.count(-1)%2 == 0]
M6 = [tuple(-x for x in v) for v in L6]
D2 = [(1,-1),(-1,1)]
def dot(a,b): return F(sum(x*y for x,y in zip(a,b)),4)
def sumvec(*ws): return tuple(map(sum,zip(*ws)))

def fourR():
    counts={}
    for l1,l2,m1,m2 in product(L6,L6,M6,M6):
        if sumvec(l1,l2,m1,m2)!=(0,0,0):continue
        assert sorted((m1,m2)) == sorted((tuple(-v for v in l1),tuple(-v for v in l2)))
        for d1,d2 in product(D2,repeat=2):
            if sumvec(d1,d2)!=(0,0):continue
            a=dot(l1,l2)+dot(d1,d2)-F(1,4)
            b=dot(l2,m1)-F(1,4)
            assert a in (-1,0) and b in (-1,0) and (a,b)!=(0,0)
            counts[a,b]=counts.get((a,b),0)+1
    return counts

def twoWtwoR():
    counts={}
    vectors=[tuple((2*sign if j==a else 0) for j in range(3)) for a in range(3) for sign in (-1,1)]
    for l1,l2,p in product(L6,L6,vectors):
        if sumvec(l1,l2,p)!=(0,0,0):continue
        assert l1!=l2 and dot(l1,l2)==-F(1,4)
        assert dot(l1,p)==dot(l2,p)==-F(1,2)
        for d1,d2,w,wb in product(D2,repeat=4):
            if sumvec(d1,d2,w,wb)!=(0,0):continue
            a=dot(l1,l2)+dot(d1,d2)-F(1,4)
            b=dot(l2,p)+dot(d2,w)
            assert a in (-1,0) and b in (-1,0) and (a,b)!=(0,0)
            counts[a,b]=counts.get((a,b),0)+1
    return counts

print('Four R charge-neutral kernels:',fourR())
print('Two W two R charge-neutral kernels:',twoWtwoR())

# General two-angle free BCFT dimensions and ND PCO OPE tests.
e1,e2,h,L,b=s.symbols('e1 e2 h L b',real=True)
nu=[s.Rational(1,2)+e1,s.Rational(1,2)+e2]
ws=[s.Rational(1,2),-s.Rational(1,2)]
bos=s.expand(sum(v*(1-v)/2 for v in nu))
rr=s.simplify(bos+(e1*e1+e2*e2)/2+s.Rational(3,8)+s.Rational(3,8)-1+h)
ns=s.simplify(bos+sum((a+v)**2/2 for a,v in zip(ws,(e1,e2)))+s.Rational(1,2)-1+h)
assert rr==h
assert ns==h+(e1-e2)/2
for v,e in zip(nu,(e1,e2)):
    assert s.simplify(v-1-e+s.Rational(3,2))==1
    assert s.simplify(-v+e+s.Rational(3,2))==1
print('NS L0', ns, 'R L0', rr, 'ND PCO exponent +1 for both components')

# Flux-normalized chart versus D315 projected source chart.
C=s.symbols('C')
old=s.Matrix([C,-C,-C,-C,C,-C,C,-C]); new=s.Matrix([0,0,-C,-C,C/2,-C,C/2,-C]);
P=s.Matrix([[1,1,0,0,0,0,0,0],[1,0,1,-1,-1,-1,-1,0],[0,0,1,-1,0,-1,0,1]])
assert P*old==s.zeros(3,1)==P*new
T=s.Matrix([[s.symbols('j3'),s.symbols('j1')-s.I*s.symbols('j2')],[s.symbols('j1')+s.I*s.symbols('j2'),-s.symbols('j3')]])
assert s.trace(T)==0
l=m=-C/2; u=v0=x=y=0
kernel=s.Matrix([l+m,-l-m,u+y,u+x,l-x,v0+y,m-v0,v0+x]); assert kernel==new-old
print('Flux chart and perturbative chart P coordinates:',P*new,'frame change=',list(kernel))
# Physical threshold J_angle=arctan(b)/pi and no quadratic dependence.
assert s.series(s.atan(b)/s.pi,b,0,4).removeO()==b/s.pi-b**3/(3*s.pi)

# Mixed photon current exact conformal integral t>0; x=t/(1+t).
t,x,q,alpha=s.symbols('t x q alpha', positive=True)
assert s.simplify((1/t-1/(t+1)).subs(t,x/(1-x))*s.diff(x/(1-x),x)-1/x)==0
z=q/alpha**2/(1+q/(4*alpha**2))**2
# Evaluate finite SWY subtraction exactly: cutoff in native q, not just x.
ker=s.simplify(s.diff(z,q)/z-1/q); assert s.simplify(ker+2/(q+4*alpha**2))==0
f=s.simplify(-2*s.log((1+4*alpha**2)/(4*alpha**2))-s.log(z.subs(q,1)))
assert s.simplify(f-2*s.log(alpha))==0
for a in (1.5,2.5,7.0):
    integ=mp.quad(lambda q: -2/(q+4*a*a),[0,1])-mp.log(1/(a*a)/(1+1/(4*a*a))**2)
    assert abs(integ-2*mp.log(a)) < 1e-12
print('Exact q-plumbing finite pure-pole remainder:',f)
print('All checks passed; physical loop density and joined-source equivalence not tested.')
