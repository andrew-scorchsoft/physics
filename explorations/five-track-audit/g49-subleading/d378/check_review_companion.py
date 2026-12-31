"""Independent DHS sign check: I.2 constraints on all characteristic labelings."""
from itertools import product, combinations, permutations
from math import prod

odd = [q for q in product(range(2), repeat=4) if (q[0]*q[2]+q[1]*q[3]) % 2]
def pairing(a,b):
    return 1-2*(sum(a[i]*b[i+2]-b[i]*a[i+2] for i in range(2))%2)
T = [t for t in combinations(range(6),3) if 0 in t]
fixtures = [(0,1,4,2,5,8),(0,3,8,2,9,11)]
def V(indices,u):
    return prod(u[i]-u[j] for i,j in combinations(sorted(indices),2))
def th(t,u):
    t = set(t)
    if 0 not in t:
        t = set(range(6))-t
    return (1 if 1 in t else -1)*V(t,u)*V(set(range(6))-t,u)
# I.2 is a necessary constraint on the source's characteristic labeling.
surv = []
for perm in permutations(odd):
    ds = [tuple(sum(perm[i][k] for i in t)%2 for k in range(4)) for t in T]
    if all(sum(pairing(v,d)*th(t,u) for t,d in zip(T,ds))==0
           for v in perm for u in fixtures):
        surv.append(perm)
assert len(surv)==72
assert set((pairing(p[0],p[1]),pairing(p[1],p[2]),pairing(p[2],p[0])) for p in surv)=={(1,-1,1)}
for u in fixtures:
    for t in T:
        b = tuple(set(range(6))-set(t))
        for i,j,k in (t,t[1:]+t[:1],t[2:]+t[:2]):
            x,y,z=u[i],u[j],u[k]
            printed_corrected=(x-y)**4*(y-z)*(z-x)*V(b,u)**2*prod(
                (x-u[l])*(y-u[l])*(z-u[l])**2 for l in b)
            raw=prod(th((i,j,l),u) for l in set(range(6))-{i,j})
            assert all(pairing(perm[i],perm[j])*raw == -printed_corrected for perm in surv)
print("72 I.2-compatible labelings; overall minus confirmed in every signed term, 10 partitions and 2 fixtures.")
