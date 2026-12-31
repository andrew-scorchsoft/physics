"""D362: an exact single-forward six-point p8 linear D-term and its scalar soft failure.
Not a physical shift-symmetric counterterm.
"""
from itertools import combinations
import sympy as s
from collections import defaultdict
from functools import lru_cache
def wedge(a,b): return a*b.T-b*a.T
def pf(p): return p[0,1]*p[2,3]-p[0,2]*p[1,3]+p[0,3]*p[1,2]
E=s.eye(4);I=s.I
# Four projected massless zero-mode photons, generic complex 4D directions.
l1=[E[:,0],E[:,2]];l2=[E[:,1],E[:,3]]
l3=[E[:,0]+E[:,1],-(E[:,2]+E[:,3])/2]
l4=[E[:,0]-E[:,1],-(E[:,2]-E[:,3])/2]
ls=[l1,l2,l3,l4]; pp=[wedge(*l) for l in ls]
assert sum(pp,s.zeros(4))==s.zeros(4) and all(pf(p)==0 for p in pp)
# Pij is scalar wavefunction bilinear, top_i+top_j-A_i B_j-B_i A_j+ C_i C_j/2
# multiply by 2 to keep integers.
def sign(a,b):return -1 if sum((a>>(j+1)).bit_count() for j in range(32) if (b>>j)&1)%2 else 1
def mul(a,b):
    out=defaultdict(int)
    for i,x in a.items():
      for j,y in b.items():
        if not i&j:out[i|j]+=sign(i,j)*x*y
    return {k:v for k,v in out.items() if v}
def bil(i,j):
    sh=4*i;th=4*j
    r={15<<sh:2,15<<th:2,(3<<sh)|(12<<th):-2,(12<<sh)|(3<<th):-2}
    # C=(a d-b c), pairs disjoint ordered i<j
    for a,x in [(9,1),(6,-1)]:
      for b,y in [(9,1),(6,-1)]:r[(a<<sh)|(b<<th)]=x*y
    return r

def match(lst):
    if not lst:yield [];return
    i,*rest=lst
    for j in rest:
      for tail in match([k for k in rest if k!=j]):yield [(i,j)]+tail
pairs0=list(match(list(range(6))));assert len(pairs0)==15
P=defaultdict(int)
for M in pairs0:
    z={0:1}
    for i,j in M:z=mul(z,bil(i,j))
    for k,v in z.items():P[k]+=v
P={k:v for k,v in P.items() if v};print('P polynomial monomials',len(P))
# Check individual scalar-pair bilinear annihilated by R raising (Cartan and lowering follow as singlet of compact rep).
for m in [(3,3),(12,12),(9,9)]: pass
R11={3:1,3<<4:1}; R22={12:1,12<<4:1};R12={9:1,6:-1,9<<4:1,6<<4:-1}
assert not mul(bil(0,1),R11) and not mul(bil(0,1),R22) and not mul(bil(0,1),R12)
# Each leg ordered R1's two littlegroup variables then R2. ̅Q derivative coefficient v=(λ2,-λ1) in each R.
D=s.zeros(8,16)
for i,(a,b) in enumerate(ls):
  for r in range(2):D[r*4:r*4+4,i*4+2*r]=b;D[r*4:r*4+4,i*4+2*r+1]=-a
@lru_cache(None)
def det8(mask):
    cols=[j for j in range(16) if mask>>j&1]
    return D[:,cols].det()
# Extract coefficient with all 8 derivatives on external legs, hence t⁸=p⁴ if λ_ext∝t,
# followed by full forward η^4 trace. η6=iη5.
coef=0;n=0
for k,v in P.items():
    a=k&65535;b=k>>16
    if a.bit_count()!=8:continue
    fmask=0;fac=1
    for j in range(8):
      if not b>>j&1:continue
      J=((j//8)*4+j%4)
      if fmask>>J&1:fac=0;break
      if (fmask>>(J+1)).bit_count()%2:fac=-fac
      if (j//4)%2:fac*=I
      fmask|=1<<J
    if fmask!=15 or not fac:continue
    d=det8(a)
    if d:
        coef+=v*fac*d;n+=1
print('candidate t^8 single-forward D-term trace coefficient (unnormalised P×8)',coef,'terms',n)
assert coef==1890
# One external soft scalar: five nonzero rational 4D null momenta summed to zero,
# leg 6 at zero. This is a necessary vanishing test for any standalone enhanced-soft contact.
u1,u2=E[:,0],E[:,1];v3,v4=E[:,2],E[:,3];v5=v3+v4
uls=[u1,u2,u1+u2,u1-u2,u1+2*u2,s.zeros(4,1)]
vls=[-v3-v4-v5,-v3+v4-2*v5,v3,v4,v5,s.zeros(4,1)]
lssoft=list(zip(uls,vls)); ppsoft=[wedge(*ll) for ll in lssoft]
assert sum(ppsoft,s.zeros(4))==s.zeros(4)
Ls=s.zeros(8,24); Ds=s.zeros(8,24)
for i,(a,b) in enumerate(lssoft):
  for r in range(2):
    Ls[r*4:r*4+4,i*4+2*r]=a;Ls[r*4:r*4+4,i*4+2*r+1]=b
    Ds[r*4:r*4+4,i*4+2*r]=b;Ds[r*4:r*4+4,i*4+2*r+1]=-a
@lru_cache(None)
def minors(mask,which):
    M=Ls if which==0 else Ds
    cols=[j for j in range(24) if mask>>j&1]
    return M[:,cols].det()
def comp(top):
    target=sum(15<<(4*i) for i in top)
    ans=0
    for k,v in P.items():
        keep=[j for j in range(24) if (k&target)>>j&1]
        for cand in combinations(keep,4):
            m=sum(1<<j for j in cand); der=k^m; delta=target^m
            Dm=minors(der,1);Lm=minors(delta,0)
            if Dm and Lm: ans+=v*Dm*Lm*sign(der,m)*sign(delta,m)
    return ans
# All-scalar mixed top-bottom component; leg 6 is bottom and soft.
soft=comp([0,1,2])
print('standalone scalar contact at leg6 soft',soft)
assert soft==58968
# Explicit smooth soft path with spinor soft parameter h (momentum O(h²)).
h=s.symbols('h');sv=v3+2*v4;su=u1+u2
uls_path=uls.copy();vls_path=vls.copy()
vls_path[0]-=h*h*sv;vls_path[1]-=h*h*sv
uls_path[5]=h*su;vls_path[5]=h*sv
path=[wedge(a,b) for a,b in zip(uls_path,vls_path)]
assert sum(path,s.zeros(4)).applyfunc(s.expand)==s.zeros(4)
assert all(s.expand(pf(p))==0 for p in path)
assert all(p.subs(h,0)==p0 for p,p0 in zip(path,ppsoft))
print('soft kinematics embeds into exact on-shell conserving path')
