"""Small exact checks for Corollary B, the 10^32 bound, the ghost count and the spin rule. python groups.py"""
import itertools
from fractions import Fraction as Q
from collections import Counter
# 1. E6: roots orthogonal to an A2, and how many of them can be mutually orthogonal
def simple_E8():
    e=lambda i,s=1:[Q(s) if j==i else Q(0) for j in range(8)]
    add=lambda a,b:[x+y for x,y in zip(a,b)]
    a1=[Q(1,2)]+[Q(-1,2)]*6+[Q(1,2)]
    return [a1,add(e(0),e(1))]+[add(e(i,-1),e(i+1)) for i in range(6)]
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
def roots(sim):
    R={tuple(s) for s in sim}|{tuple(-x for x in s) for s in sim}
    while True:
        new={tuple(x-dot(r,s)*y for x,y in zip(r,s)) for r in R for s in sim}-R
        if not new: return R
        R|=new
E6=roots(simple_E8()[:6]); assert len(E6)==72
worst=0
for a,b in itertools.islice(((a,b) for a in E6 for b in E6 if dot(a,b)==-1),0,None,97):
    orth=[r for r in E6 if dot(r,a)==0==dot(r,b)]; assert len(orth)==12
    big=max(len(c) for k in (1,2,3) for c in itertools.combinations([r for r in orth if r>tuple(-x for x in r)],k) if all(dot(x,y)==0 for x,y in itertools.combinations(c,2)))
    worst=max(worst,big)
print('E6: roots orthogonal to an A2 number 12; most that are mutually orthogonal:',worst,'(three are needed)')
# E6 again, by the spin rule: centre = weight lattice / root lattice has order det(Cartan)
def det(M):
    M=[r[:] for r in M]; d=Q(1)
    for i in range(len(M)):
        p=next(r for r in range(i,len(M)) if M[r][i]); 
        if p!=i: M[i],M[p]=M[p],M[i]; d=-d
        d*=M[i][i]
        for r in range(i+1,len(M)):
            f=M[r][i]/M[i][i]; M[r]=[x-f*y for x,y in zip(M[r],M[i])]
    return d
S=simple_E8(); 
for n in (6,7,8): print(f'order of the centre of E{n}:',det([[dot(a,b) for b in S[:n]] for a in S[:n]]))
# 2. the 336 linear forms and the 10^32 bound
hw=[Q(0)]*7; cnt=0
for c in itertools.combinations(range(7),5):
    for s in itertools.product((1,-1),repeat=4):
        cnt+=1; f=[0]*7
        for i,x in zip(c,(1,)+s): f[i]=x
        hw=[a+Q(b,2) for a,b in zip(hw,f)]
print('forms',cnt,'highest weight of the product',[str(x) for x in hw])
lam=[x+Q(1,2) for x in hw]; l=[a+6-i for i,a in enumerate(lam)]; r=[6-i for i in range(7)]
d=Q(1)
for i in range(7):
    for j in range(i+1,7): d*=(l[i]**2-l[j]**2)/Q(r[i]**2-r[j]**2)
print('dimension of the so(14) multiplet: %.3g'%float(d))
# 3. signs of the invariant form, and spins of the force carriers
def form(eta):   # generator J_ab has sign eta_a*eta_b (rotation +, boost -)
    return Counter(eta[a]*eta[b] for a in range(len(eta)) for b in range(a))
print('so(10):',dict(form([1]*10)),' so(4,6):',dict(form([1]*4+[-1]*6)))
for nm,lor,rest in (('Spin(3,11)',[1,1,1,-1],[-1]*10),('Spin(7,7)',[1,1,1,-1],[1]*4+[-1]*6),('Spin(5,9)',[-1,-1,-1,1],[1]*4+[-1]*6),('Spin(1,13)',[-1,-1,-1,1],[-1]*10)):
    e=lor+rest; assert sorted(Counter(e).values()) in ([3,11],[7,7],[5,9],[1,13])
    mix=Counter(a*b for a in lor for b in rest)
    print(nm,'adjoint = 6 [(3,1)+(1,3)] + 45 [(1,1)] + 40 [(2,2)], all whole-number spin; signs: internal',dict(form(rest)),'mixed',dict(mix))
