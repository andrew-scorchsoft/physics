"""Is SU(3) needed for claim 1?  Order D^4F^4.  Seeds: all 12 supercharges acting on six scalars with ANY kept labels
(neutral under the two SU(3) charges that Z1 respects), not only SU(3) singlets."""
import sys;sys.path.insert(0,sys.argv[1])
import n3, ff, random
from n3 import *
random.seed(2)
PP=ff.P
def G(k,A,T):return gam(k,T,om(k,A))%PP
for lab in(1,2,3,4):
    T,S=drop(lab);Pl=[l for l in L6 if l not in S];seeds=[];singl=0
    for m in product(range(3),repeat=3):          # label carried by each M scalar
        for q in product(range(3),repeat=3):      # label missing from each P scalar
            F=[sorted([S[i] for i in range(3) if m[i]==A]+[Pl[i] for i in range(3) if q[i]!=A]) for A in range(3)]
            if all(len(f)==3 for f in F):seeds.append(F)
    ks=[kin(6) for _ in range(len(seeds)+20)];rows=[]
    f=lambda k:[G(k,F[0],T[0])*G(k,F[1],T[1])%PP*G(k,F[2],T[2])%PP for F in seeds]
    for k in ks:rows.append(list(odd(f,k))+list(odd(zvals,k)))
    M=np.array(rows,dtype=object);n=len(seeds)
    r=rank(M[:,:n]);tot=rank(M);rel=null(M) 
    # which combinations of (a20,a21,a00^2) odd parts are removable: project null space on last 3
    V=np.array([v[n:] for v in rel],dtype=object);R=[r_ for r_ in rref(V)[0] if any(r_)]
    print('label',lab,'neutral seeds',n,'odd parts in Z1: rank',r,'; with N=4 odd part',tot,'; removable (a20,a21,a00^2):',[[str(rat(x)) for x in v] for v in R],flush=True)
print('--- same, but the rule is imposed on Z1 with the three kept labels permuted in all six ways')
for lab in(1,2,4):
    T,S=drop(lab);Pl=[l for l in L6 if l not in S];seeds=[]
    for m in product(range(3),repeat=3):
        for q in product(range(3),repeat=3):
            F=[sorted([S[i] for i in range(3) if m[i]==A]+[Pl[i] for i in range(3) if q[i]!=A]) for A in range(3)]
            if all(len(f)==3 for f in F):seeds.append(F)
    ks=[kin(6) for _ in range(30)];rows=[]
    for k in ks:
        z=list(odd(zvals,k))
        for p in permutations(range(3)):
            f=lambda k:[G(k,F[0],T[p[0]])*G(k,F[1],T[p[1]])%PP*G(k,F[2],T[p[2]])%PP for F in seeds]
            rows.append(list(odd(f,k))+z)
    M=np.array(rows,dtype=object);n=len(seeds);rel=null(M);V=np.array([v[n:] for v in rel],dtype=object)
    R=[r_ for r_ in rref(V)[0] if any(r_)] if len(rel) else []
    print('label',lab,'odd rank',rank(M[:,:n]),'together',rank(M),'removable:',[[str(rat(x)) for x in v] for v in R],flush=True)
