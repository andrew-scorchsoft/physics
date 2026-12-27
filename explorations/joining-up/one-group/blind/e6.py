"""E6(C) without the integer-spin rule: V27=(2,1)[6bar]+(1,1)[L2 6], 6=3_y3+2_y2+1_y1 (all hypercharge choices).
Order-7 test: (l2-r2)F5 in span of I5I2+I5'I2', I5I2'+I5'I2 (E6 has odd invariants only in degrees 5,9)."""
from core import *
from flint import nmod_mat
p=2147483629; rng=np.random.default_rng(2); NP=12
X=rng.integers(1,p-1,size=(NP,6)).astype(object); Xs=X[:,[1,0,2,3,4,5]].copy(); Xs[:,2:]=-Xs[:,2:]
def pw(ws,k,X=X): 
    A=(X@np.array(ws,dtype=object).T)%p; r=np.ones(A.shape,dtype=object)
    for _ in range(k): r=r*A%p
    return r.sum(1)%p
T=(pw(lor(1,0,FAM)+lor(0,1,neg(FAM)),7))%p
hit=[]
# weights scaled by 6 of y: allow y3,y2 in range (units 1/6)
for y3 in range(-24,25):
  for y2 in range(-24,25):
    six=sm(3,1,y3)+sm(1,2,y2)+sm(1,1,-3*y3-2*y2)
    l2=[tuple(a+b for a,b in zip(six[i],six[j])) for i in range(6) for j in range(i+1,6)]
    V=lor(1,0,neg(six))+lor(0,0,l2)
    I2,I5,J2,J5=pw(V,2),pw(V,5),pw(V,2,Xs),pw(V,5,Xs)
    rows=[(I5*I2+J5*J2)%p,(I5*J2+J5*I2)%p]
    # order 5: A5(I5+I5')=0 imposed only as allowed nullity
    fl=[int(x) for r in rows for x in r]
    if nmod_mat(2,NP,fl,p).rank()==nmod_mat(3,NP,fl+[int(x) for x in T],p).rank(): hit.append((y3,y2))
print("order-7 solutions (y3,y2):",hit)
