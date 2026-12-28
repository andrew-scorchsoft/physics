import itertools
Q=list(itertools.product([0,1],repeat=2))
strats=list(itertools.product(range(4),repeat=4))
best=0
for fa in strats:
    for fb in strats:
        w=0
        for xi,x in enumerate(Q):
            for yi,y in enumerate(Q):
                a=fa[xi];b=fb[yi]
                ok=all(((a>>i)&1)^((b>>i)&1)==(x[i]&y[i]) for i in range(2))
                w+=ok
        best=max(best,w)
print("CHSH x2 classical value",best,"/16; product",9,"/16")
