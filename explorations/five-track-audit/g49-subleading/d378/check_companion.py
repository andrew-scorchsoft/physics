from itertools import permutations
import sympy as s
u,v,w,z=s.symbols("Bia Bib Bja Bjb")
def multiply(P,Q):
    out={}
    for a,ca in P.items():
        for b,cb in Q.items():
            if a&b:continue
            sign=(-1)**sum(1 for i in range(8) for j in range(i) if a>>i&1 and b>>j&1)
            out[a|b]=out.get(a|b,0)+sign*ca*cb
    return {k:s.expand(v) for k,v in out.items() if v!=0}
def X(r,i):
    return {1<<r:u if i==1 else w,1<<(r+4):v if i==1 else z}
P={}
for inds in permutations(range(4)):
    sg=(-1)**sum(inds[i]>inds[j] for i in range(4) for j in range(i+1,4))
    term={0:sg}
    for r,i in zip(inds,(1,1,2,2)):term=multiply(term,X(r,i))
    for k,c in term.items():P[k]=s.expand(P.get(k,0)+c)
assert s.expand(P[15]-24*u*u*w*w)==0
# b0 a1 a2 a3, sign negative relative to canonical a1 a2 a3 b0.
assert s.expand(-P[30]-12*u*w*(u*z+v*w))==0
# a0 a1 b2 b3
assert s.expand(P[1+2+64+128]-4*(u*u*z*z+4*u*v*w*z+v*v*w*w))==0
print("g40=24, g31=12; m2 paired coefficient exact.")
