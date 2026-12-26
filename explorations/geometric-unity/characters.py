from collections import Counter
from itertools import product
def mul(a,b):
    c=Counter()
    for k,v in a.items():
        for l,w in b.items(): c[tuple(x+y for x,y in zip(k,l))]+=v*w
    return Counter({k:v for k,v in c.items() if v})
def decomp(ch,nr):
    # ch: weights; first nr entries are 2*j_z for su(2)s -> peel irreps (dims), remaining as labels
    ch=Counter(ch); out=Counter()
    while True:
        ch=Counter({k:v for k,v in ch.items() if v})
        if not ch: return out
        top=max(ch,key=lambda k:(sum(k[:nr]),k)); m=ch[top]
        out[tuple(x+1 for x in top[:nr])+top[nr:]]+=m
        for w in product(*[range(-x,x+1,2) for x in top[:nr]]): ch[w+top[nr:]]-=m
# A: soldered Lorentz. Vector of so(1,3): weights (a,b)=(±1,±1) in units of 2j. Fibre=Sym^2.
V=[(1,1),(1,-1),(-1,1),(-1,-1)]
S2=[tuple(x+y for x,y in zip(V[i],V[j])) for i in range(4) for j in range(i,4)]
def spinor(ws):  # half weights, take one of each ± pair
    pos=[];pool=list(ws)
    while pool:
        w=pool.pop(); pool.remove(tuple(-x for x in w)); pos.append(w)
    c=Counter({(0,)*len(ws[0]):1})
    for w in pos: c=mul(c,Counter({w:1}) + Counter({tuple(-x for x in w):1}) if any(w) else Counter({w:2}))
    return Counter({tuple(x//2 for x in k):v for k,v in c.items()}), pos
sp,_=spinor(S2); print("fibre spinor of Spin(6,4) under soldered Lorentz:",dict(decomp(sp,2)))
base=Counter({(1,0):1,(-1,0):1,(0,1):1,(0,-1):1})
tot=mul(base,sp); print("times Dirac spinor:",dict(decomp(tot,2)))
print("vector-spinor contains (2,1):",decomp(mul(Counter(V)+Counter(S2),tot),2).get((2,1),0),"  dims check",sum(tot.values()))
# B: usual Lorentz x SO(10) split. weights: (2jL,2jR, 5 so(10) weights doubled)
def so10vec(): 
    return Counter({(0,0)+tuple(s if i==j else 0 for j in range(5)):1 for i in range(5) for s in(2,-2)})
vec=Counter({v+(0,)*5:1 for v in V})+so10vec()
sixteen=Counter({(0,0)+s:1 for s in product((1,-1),repeat=5) if s.count(-1)%2==0})
bar=Counter({(0,0)+s:1 for s in product((1,-1),repeat=5) if s.count(-1)%2==1})
L=Counter({(1,0)+(0,)*5:1,(-1,0)+(0,)*5:1}); R=Counter({(0,1)+(0,)*5:1,(0,-1)+(0,)*5:1})
Sp=mul(L,sixteen)+mul(R,bar); Sm=mul(L,bar)+mul(R,sixteen)
VS=mul(vec,Sp)
def part(ch,h):  # so(10) char of Lorentz irrep h=(2jL,2jR) by highest weight extraction
    d=Counter()
    for k,v in ch.items():
        l,r=k[:2]
        d[k]+=v
    f=lambda l,r:Counter({k[2:]:v for k,v in ch.items() if k[:2]==(l,r)})
    a,b=h; x=f(a,b); 
    x.subtract(f(a+2,b)); x.subtract(f(a,b+2)); x.update(f(a+2,b+2)); return x
s16=Counter({k[2:]:1 for k in sixteen}); s16b=Counter({k[2:]:1 for k in bar})
for name,ch in (("V x S+",VS),("832 = V x S+ - S-",Counter({k:VS[k]-Sm[k] for k in VS}))):
    x=part(ch,(1,0)); y=Counter({tuple(-i for i in k):v for k,v in x.items()})
    D=Counter({k:x[k]-y[k] for k in set(x)|set(y)})
    hw=(3,1,1,1,1); hwb=(3,1,1,1,-1)
    n144b=D[hw]; n144=D[hwb]
    # multiplicity of 16 weight in 144-type: 144bar/144 = 10x16 minus 16bar
    ten=Counter({tuple(s if i==j else 0 for j in range(5)):1 for i in range(5) for s in(2,-2)})
    t=mul(ten,s16); t.subtract(s16b)  # irrep with hw (3,1,1,1,1)
    E=Counter(D); E.subtract(Counter({k:n144b*v for k,v in t.items()})); tb=Counter({tuple(-i for i in k):v for k,v in t.items()}); E.subtract(Counter({k:-n144b*v for k,v in tb.items()}))
    print(name,"spin-1/2 net: 144-type",n144b,"; families of 16:",E[(1,1,1,1,1)],"; remainder zero:",all(abs(v)==abs(E[(1,1,1,1,1)]) for k,v in E.items() if v))
    x=part(ch,(2,1)); print("   spin-3/2 field (3,2):",sum(x.values()),"states; 16bar weight mult",x[(1,1,1,1,-1)],"16:",x[(1,1,1,1,1)])
