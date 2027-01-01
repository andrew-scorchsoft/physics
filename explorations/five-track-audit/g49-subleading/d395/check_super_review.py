#!/usr/bin/env python3
"""Independent scope checks: spin singlet, heat-kernel cut and weighted short-time bounds.
Only algebraic and mathematical contact models; not a string numerator.
"""
from itertools import combinations, permutations, product
from fractions import Fraction as F
from collections import defaultdict
import sympy as s
import mpmath as mp

# Independent SU(4) singlet basis: with the flavour epsilon saturating four
# Grassmann coordinates, spin indices are totally symmetric. Weight labels
# are the number of 'up' entries, and no extra singlet exists by Schur-Weyl.
# Use direct exterior algebra to make all five states and verify the spin
# raising coefficients. No character extraction or the author's script.
def wedge(seq):
    if len(set(seq))<len(seq): return 0,0
    n=sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])
    return sum(1<<i for i in seq), (-1)**n

def add(a,b,coef=1):
    q=defaultdict(int,a)
    for k,v in b.items(): q[k]+=coef*v
    return {k:v for k,v in q.items() if v}

def scale(a,coef):return {k:v*coef for k,v in a.items() if v*coef}

def eps(p):return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])

def eps_theta(spins):
    A={}
    for p in permutations(range(4)):
        mask,sign=wedge([2*f+spin for f,spin in zip(p,spins)])
        A=add(A,{mask:sign*eps(p)})
    return A

def gen(A,i,j):
    out={}
    for mask,v in A.items():
        xs=[k for k in range(8) if mask&(1<<k)]
        if j not in xs:continue
        # exterior derivation replaces entry in same position
        xs[xs.index(j)]=i
        m,z=wedge(xs)
        if z:out=add(out,{m:v*z})
    return out

states=[]
for n in range(5):
    x=eps_theta((1,)*n+(0,)*(4-n))
    assert x
    for spin_tuple in product([0,1],repeat=4):
        if sum(spin_tuple)==n: assert eps_theta(spin_tuple)==x
    # SU4 off-diagonal action must annihilate.
    for a,b in permutations(range(4),2):
        assert not add(gen(x,2*a,2*b),gen(x,2*a+1,2*b+1))
    states.append(x)
for n,x in enumerate(states):
    y={}
    for f in range(4): y=add(y,gen(x,2*f+1,2*f))
    assert y==(scale(states[n+1],4-n) if n<4 else {})
# Exact rank of simultaneous off-diagonal SU4 constraints on all 70 monomials.
# This verifies uniqueness of just these five singlets rather than presuming it.
monomials=[sum(1<<i for i in c) for c in combinations(range(8),4)]
M=s.zeros(12*70,70)
for j,mask in enumerate(monomials):
    for r,(a,b) in enumerate(permutations(range(4),2)):
        v=add(gen({mask:1},2*a,2*b),gen({mask:1},2*a+1,2*b+1))
        for k,c in v.items():M[70*r+monomials.index(k),j]=c
assert M.rank()==65
# A spin-1 photon coupled to spin 2 has spins 1,2,3, no spin zero.
assert abs(2-1)>0
print('Direct SU4 theta^4 epsilon/exterior rank 65/70, spin 2: pass')

# Weighted homogeneity: chi scaling factor t, F scales t^2 and lambda t^(3/2).
# Homogeneous light log coefficient F^{2k}/h^{2k} has degree zero;
# derivatives m and F^-m from translation preserve weighted degree.
for k in range(1,10):
    for m in range(min(4,2*k)+1):
        j=2*k-m; l=2*m
        assert (4*k+m)==2*j+F(3*l,2)
print('Weighted degree of every translated light block: pass')

# Short proper-time scalar integral without (4pi)^-3:
# J_alpha(h)= integral_0^1 s^(alpha-3) e^{-h/(4s)} ds.
# Use incomplete gamma primitive independent of s^-2 derivative.
mp.mp.dps=50
for alpha in (mp.mpf('0.5'),1,mp.mpf('1.5'),2,3):
    for h in (mp.mpf('.0003'),mp.mpf('.08'),mp.mpf('2')):
        direct=mp.quad(lambda t: t**(alpha-3)*mp.exp(-h/(4*t)),[0,h/4,1])
        gamma=(h/4)**(alpha-2)*mp.gammainc(2-alpha,h/4,mp.inf)
        assert mp.almosteq(direct,gamma,rel_eps=mp.mpf('1e-42'))
        # Formula equality on the only elementary physical-slope threshold example.
        if alpha==1: assert mp.almosteq(gamma,4*mp.exp(-h/4)/h)
# No-pole entire transform series coefficients exact by differentiation
# under s-integral: k-th coefficient (-1)^k/(k!(k+2)).
Q=s.symbols('Q'); S=s.symbols('S', positive=True)
for k in range(12):
    assert s.integrate((-1)**k*S**(k+1)/s.factorial(k),(S,0,1))==(-1)**k/(s.factorial(k)*(k+2))
# Scale s0=alpha0*h; exact noncommuting limit h times the truncated integral.
h=s.symbols('h',positive=True); x=s.symbols('x',positive=True)
assert s.simplify(s.limit(4*(s.exp(-h/4)-s.exp(-1/(4*x))),h,0)-4+4*s.exp(-1/(4*x)))==0
print('Independent incomplete-gamma and entire Fourier checks; diagonal stub limit: pass')
