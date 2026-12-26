"""PGammaL(2,8) on chains ({p,q},r,s) of distinct points of P^1(8): count orbits; and check it preserves the game rule."""
import itertools
def mul(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1
        if a&8:a^=11
        b>>=1
    return r
sq={mul(a,a):a for a in range(8)}; inv={a:b for a in range(1,8) for b in range(1,8) if mul(a,b)==1}
P=[(1,i) for i in range(8)]+[(0,1)]
def norm(v): c=v[0] or v[1]; return (mul(v[0],inv[c]),mul(v[1],inv[c]))
G=set()
for a,b,c,d in itertools.product(range(8),repeat=4):
    if mul(a,d)^mul(b,c)==0: continue
    for f in range(3):
        g=[]
        for u in P:
            x,y=u
            for _ in range(f): x,y=mul(x,x),mul(y,y)
            g.append(P.index(norm((mul(a,x)^mul(b,y),mul(c,x)^mul(d,y)))))
        G.add(tuple(g))
    # sqrt of the product after g = sqrt(det)*sqrt(u1u2) + linear
    for x,y in P: 
        X,Y=mul(a,x)^mul(b,y),mul(c,x)^mul(d,y)
        assert sq[mul(X,Y)]==mul(sq[mul(a,d)^mul(b,c)],sq[mul(x,y)])^mul(sq[mul(a,c)],x)^mul(sq[mul(b,d)],y)
key=lambda t:(frozenset(t[:2]),t[2],t[3])
allc={key(t) for t in itertools.permutations(range(9),4)}; orb={key((g[8],g[7],g[6],g[5])) for g in G}
print("group order",len(G),"chains",len(allc),"orbit of the one used",len(orb))
