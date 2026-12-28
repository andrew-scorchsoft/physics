import itertools, numpy as np
ins=list(itertools.product([0,1],repeat=2)); outs=ins
strats=list(itertools.product(range(4),repeat=4))
W=np.zeros((256,256))
for ia,fa in enumerate(strats):
    for ib,fb in enumerate(strats):
        w=0
        for xi,x in enumerate(ins):
            for yi,y in enumerate(ins):
                a=outs[fa[xi]]; b=outs[fb[yi]]
                w+=all((a[t]^b[t])==(x[t]&y[t]) for t in range(2))
        W[ia,ib]=w/16
print(W.max())
