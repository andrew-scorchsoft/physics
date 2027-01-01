"""Exact local four-spin-current contour and two PCO projection.
No amplitude quadrature: rational H/phi lattice, cocycle, Wick powers.
The momentum k below is the nonzero complex component coupling to psi_1^(-s);
it is null, not the invariant k.k.
"""
from fractions import Fraction as F
from itertools import product, permutations
import sympy as sp

n = ((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
zero = F(0)
def unit(i,s=1,phi=0):
    return tuple(F(s if j==i else phi if j==5 else 0) for j in range(6))
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def dot(a,b):
    return sum(a[i]*b[i] for i in range(5))-a[5]*b[5]
def wt(q):
    return (sum(x*x for x in q[:5])-q[5]*(q[5]+2))/2
# Cocycles in a triangular bosonization convention. Sign reversed relative
# to the conjugate convention used by D397 TOP-REVIEW; this agrees with
# the explicit live D390 referee convention.
M = tuple(tuple(-int(i>j) if i<5 else (-1,1,-1,1,-1,0)[j]
                for j in range(6)) for i in range(6))
def bil(a,b):
    return sum(a[i]*M[i][j]*b[j] for i in range(6) for j in range(6))
def spin(signs):
    return tuple(F(x,2) for x in (*signs,-1))
# Verify mutual locality before using the convention: these 36 generators
# suffice for the NS fields and positive-chirality Ramond currents here.
gens=[(unit(i,s,p),0) for i in range(5) for s in (-1,1) for p in (-1,1)]
gens += [(spin(s),1) for s in product((-1,1),repeat=5)
         if s.count(-1)%2==0]
for (a,fa),(b,fb) in product(gens,repeat=2):
    assert (bil(a,b)-bil(b,a)+dot(a,b)-fa*fb)%2 == 0
print('mutual locality:', len(gens)**2,'exact exchanges')

def parity(order):
    return (-1)**sum(a>b for i,a in enumerate(order) for b in order[i+1:])
alpha,k=sp.symbols('alpha k',positive=True)
phase_factor=lambda x: {F(0):1,F(1,2):sp.I,F(1):-1,F(3,2):-sp.I}[x%2]

for s in (1,-1):
    theta=[spin((s,s,*u)) for u in n]
    vtop=unit(1,-s,-1); vbot=unit(1,s,-1)
    assert wt(vtop)==wt(vbot)==1
    # No step creates a descendant: each fused exponential has h=1.
    for order in permutations(range(4)):
        q=vtop; phase=zero
        for i in order:
            t=theta[i]
            assert wt(t)==1 and dot(t,q)==-1
            phase+=bil(t,q); q=add(t,q)
            assert wt(q)==1
        assert q==(2*s,s,0,0,0,-3)
        # Ground physical bottom photon is annihilated by these charges.
        assert all(dot(t,vbot)==0 for t in theta)
        for step in range(2):
            # Include all ten matter PCO helicities. The ∂X with opposite
            # charge only has a singular OPE with exp(ikX) in channel
            # i=0, sg=-s. All other powers are positive even before ghosts.
            nonpositive=[]
            for i,sg in product(range(5),(-1,1)):
                p=unit(i,sg,1)
                wick=-1 if (i,sg)==(0,-s) else 0
                exponent=dot(p,q)+wick
                if exponent<=0:
                    nonpositive.append((i,sg,exponent))
            assert nonpositive==[(0,-s,0)]
            # SWY X ghost terms: c∂ξ killed on fixed-c vertex, or has
            # b contraction for ηb branches; one derivative costs at most 1.
            # e^(2phi) powers begin at -2*q[5], so strictly positive.
            assert -2*q[5]-1-1>0
            p=unit(0,-s,1); phase+=bil(p,q); q=add(p,q); assert wt(q)==1
        assert q==vbot
        assert phase_factor(phase)==-sp.I*parity(order)
        # −1/2 e^phi G^m with G^m=i sqrt(2/alpha') psi dX;
        # boundary (not undoubled bulk) dX e^(ikX) contraction −i alpha' k/u.
        pc= -sp.I*sp.sqrt(2/alpha)/2*(-sp.I*alpha*k)
        result=sp.simplify(phase_factor(phase)*pc**2*parity(order))
        assert result==-sp.I*alpha*k**2/2
    print('s=%+d: 24 ordered four-current residues, 2 unique matter X0s, all ghost terms excluded; normalized factor %s'%(s,result))
# The descended current identity is derived analytically from [Q_B,b_-1]
# and [b_-1,X]=dξ, with a boundary endpoint (not zero on an open path).
# Test powers for its local matter/ghost terms: e^phi G j: 0,1;
# exp(2phi) j: +1, one derivative: 0; c∂ξ j: regular.
for s,u in product((1,-1),n):
    t=spin((s,s,*u))
    assert {dot(unit(i,sg,1),t) for i,sg in product(range(5),(-1,1))}=={0,1}
    assert -2*t[5]==1
print('separated PCO vs local bare θ: only powers 0,1; derivative ghost constant allowed')

# Independent stronger route: picture raise after the first and third bare
# charge actions. Test every ordered 4-tuple of 8 charges, including inactive
# tangent sign and repeated normal labels, rather than just the canonical 24.
for s in (1,-1):
    live=longitudinal=0
    for sequence in product(product((1,-1),range(4)),repeat=4):
        q=unit(1,-s,-1)
        phase=zero
        survives=True
        for step,(t_sign,A) in enumerate(sequence):
            t=spin((t_sign,t_sign,*n[A]))
            pole=dot(t,q)
            assert pole>=-1 # no derivative descendants in this interleaving
            if pole!=-1:
                survives=False; break
            phase+=bil(t,q);q=add(t,q)
            if step in (0,2):
                possible=[]
                for i,sg in product(range(5),(-1,1)):
                    p=unit(i,sg,1)
                    power=dot(p,q)+(-1 if (i,sg)==(0,-s) else 0)
                    if power<=0:possible.append((i,sg,power))
                assert -2*q[5]-1-1>0 # ghost powers positive; all photons fixed-c
                if not possible:
                    survives=False; break
                assert possible==[(0,-s,0)]
                p=unit(0,-s,1)
                phase+=bil(p,q);q=add(p,q)
        expect=all(t==s for t,A in sequence[:3]) and len(set(A for t,A in sequence))==4
        assert survives==expect, (s,sequence,q,survives,expect)
        if survives:
            if sequence[-1][0]==s:
                live+=1
                assert q==unit(1,s,-1)
                assert phase_factor(phase)==-sp.I*parity([A for t,A in sequence])
            else:
                longitudinal+=1
                assert q==unit(0,-s,-1)
    assert live==longitudinal==24
    print('interleaved s=%+d: all 4096 ordered chains; 24 transverse, 24 longitudinal, other 4048 zero'%s)
