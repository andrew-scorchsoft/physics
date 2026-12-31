"""D379: polynomial candidates in generic p10 cuts on the specified slice."""
from itertools import combinations, product
from pathlib import Path
import sys
from check_boundary import candidates
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'d375'))
from check_soft8 import metric, legs, exterior, amplitude, Lsoft, Dsoft, complete, variable

weights = (2,2,2,2,4,0)
hits=set()
for n in range(2,6):
    for part in combinations(weights,n):
        o=part.count(2)+2
        spec=tuple(w for w in part if w!=2)
        for d in [o+1,o+2]:
            for a,b,h in candidates(o,spec,d):
                hits.add((o,spec,d,h))
assert hits=={(6,(),8,12),(6,(4,),8,16),(6,(0,),8,12),(4,(),6,8)}

def pairings(pool):
    if not pool:
        yield []
        return
    a=pool[0]
    for b in pool[1:]:
        for tail in pairings([x for x in pool if x not in (a,b)]):
            yield [(a,b)]+tail

initial={}
for pairs in pairings(list(legs)):
    for terms in product(*(metric(*pair) for pair in pairs)):
        mask,c=exterior(sum(terms,[]))
        initial[mask]=initial.get(mask,0)+c
target=((0,1,2),)*2+((1,2,5),)*2
wanted=sum(variable(i,r) for r,triple in enumerate(target) for i in triple)
answer=amplitude(Lsoft,complete(Lsoft,Dsoft),initial)[wanted]
assert answer==20357120000
print('Open candidates',hits,'six-open scalar soft',answer)
# R U^2 times a symmetric pair invariant would survive at a soft brane.
L=[(0,0),(1,0),(0,1)]
D=[(0,0),(1,0),(0,1)]
def det(i,j): return i[0]*j[1]-i[1]*j[0]
z=sum(det(L[i],L[j])*det(D[i],D[j]) for i,j in combinations(range(3),2))
assert z*det(D[1],D[2])**2==1
