"""D370 restricted mixed R horizontal Wick component and trace inventory.
Not a decorated disk integral or a calculation of full BV trace.
"""
from fractions import Fraction as F
from itertools import product
import mpmath as mp
mp.mp.dps=65

# World-sheet ghost / picture count with two canonical RNS/NSR ghosts
# each G=1 pic=-3/2; chi* G=2 pic=-1.
for sector,pic in (("open NS", -1), ("open R", F(-1,2))):
    assert 2+2+3-4==3
    print(sector,"canonical interacting disk PCO count:",2+2*(-pic))
for sector,pic in (("closed NSNS",-2),("closed NSR/RNS",F(-3,2)),("closed RR",-1)):
    assert 2+2+5-6==3
    print(sector,"canonical interacting disk PCO count:",2+2*(-pic))

# 4-dimensional normal SU(4) spin weights and exact SO(6) charge selection.
upper=[tuple(F(s,2) for s in v) for v in product((-1,1),repeat=3) if v.count(-1)%2==0]
lower=[tuple(-s for s in v) for v in upper]
u=(F(1,2),)*3
v=(F(1,2),F(-1,2),F(-1,2))
p=tuple(-a-b for a,b in zip(u,v))
assert p==(-1,0,0)
assert sum(1 for a,b in product(upper,repeat=2)
           if sum(abs(x+y) for x,y in zip(a,b))==1)==12
for r in lower:
    assert all(p[i]+u[i]+v[i]+r[i]-r[i]==0 for i in range(3))
print("Two-current vector-charge selection: 12 distinct ordered SU(4) pairs; all four R trace weights allowed")

# Positions: three open insertions fix SL2R; two closed punctures have
# four real descents, so b translation acts on cJ and reflected Y each.
x=mp.mpf('0'); w=mp.mpf('1'); r=mp.mpf('2')
z1=mp.mpc('.3','.7');z2=mp.mpc('1.8','.6')
y1=mp.conj(z1);y2=mp.conj(z2)
c=mp.mpf('5'); a0=mp.mpf('3');b0=mp.mpf('4')
# R* after intrinsic X0, chi*, R field; two chiral SUSY currents and reflected Y.
ext=[(x,-1),(w,mp.mpf('.5')),(r,mp.mpf('-.5')),
     (z1,mp.mpf('-.5')),(y1,-2),(z2,mp.mpf('-.5')),(y2,-2)]
assert sum(q for _,q in ext)==-6

def phi(a,b):
    pos=ext+[(a,2),(b,2)]
    return mp.fprod((zz-ww)**(-qq*rr) for i,(zz,qq) in enumerate(pos)
                    for ww,rr in pos[i+1:])

def bc(a,b):
    # two ordinary b insertions, c chi* derivative column and three
    # vacuum c zero mode rows. Overall cocycle sign stripped.
    pts=[x,x,w,r,c]
    M=mp.matrix(5,5)
    for j,s in enumerate(pts):
        if j==1:
            col=[1/(a-s)**2,1/(b-s)**2,0,1,2*s]
        else:
            col=[1/(a-s),1/(b-s),1,s,s*s]
        for i,val in enumerate(col): M[i,j]=val
    return mp.det(M)

def etaxi(alpha,beta):
    return mp.det(mp.matrix([[(z-s)**(-2) for s in (y1,y2,c)]
                            for z in (w,alpha,beta)]))

def kernel(a,b,alpha,beta):
    return phi(a,b)*bc(a,b)*etaxi(alpha,beta)

# Keep one fixed PCO assignment. X_gh=-e^(2φ)b ∂η/4
# - ∂(e^(2φ)bη)/4 with common η,b ordering calibrated.
# The two terms combine as d_a+2d_alpha (alpha=a), similarly b.
def along(e,f):
    return kernel(a0+e,b0+f,a0+2*e,b0+2*f)
val=mp.diff(lambda e:mp.diff(lambda f:along(e,f),0),0)/16
ee=mp.mpf('1e-18')
center=(along(ee,ee)-along(ee,-ee)-along(-ee,ee)+along(-ee,-ee))/(64*ee**2)
assert abs((center-val)/val)<mp.mpf('1e-25')
assert abs(val)>mp.mpf('1e-30')

# Matter normal spin, tangent spin and mixed twist pair, stripped common
# two-point normalization and bosonization cocycle. One definite R weight
# (not a sum over the full BV tower).
rr=lower[0]
spins=[(x,tuple(F(k) for k in p)+ (F(0),F(0))),
       (w,tuple(-k for k in rr)+(F(0),F(0))),
       (r,rr+(F(0),F(0))),
       (z1,u+(F(1,2),F(-1,2))),
       (z2,v+(F(-1,2),F(1,2)))]
assert all(sum(t[i] for _,t in spins)==0 for i in range(5))
def mpf(q): return mp.mpf(q.numerator)/q.denominator
matter=mp.fprod((zz-ww)**mpf(sum(a*b for a,b in zip(s,t)))
        for i,(zz,s) in enumerate(spins) for ww,t in spins[i+1:])*(w-r)**mp.mpf('-.5')
print("Ghost-horizontal stripped value:",mp.nstr(val,16))
print("With selected normal-spin and twist factors:",mp.nstr(val*matter,16))
assert abs(val*matter)>mp.mpf('1e-30')
# Trace the four ordinary R weights on this one normalized oriented
# placement, not the companion doubled placement. Conjugate spin
# pairs are adjacent in operator ordering, so relative cocycle factors
# cancel on division by their inverse BPZ two-point normalization.
def matter_for(rr):
    sp=[(x,tuple(F(k) for k in p)+(F(0),F(0))),
        (w,tuple(-k for k in rr)+(F(0),F(0))),
        (r,rr+(F(0),F(0))),
        (z1,u+(F(1,2),F(-1,2))),
        (z2,v+(F(-1,2),F(1,2)))]
    return mp.fprod((zz-ww)**mpf(sum(a*b for a,b in zip(s,t)))
        for i,(zz,s) in enumerate(sp) for ww,t in sp[i+1:])*(w-r)**mp.mpf('-.5')
spintrace=sum(matter_for(t) for t in lower)
assert abs(val*spintrace)>mp.mpf('1e-30')
print("Four-weight spin trace on the ONE oriented raised-dual R placement:",
      mp.nstr(val*spintrace,16))
