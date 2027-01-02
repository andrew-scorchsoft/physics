from eng import *
YN={i:n for i,n in enumerate(EV) if n[0]=='y'}
def cone(p,t=0):
    r=defaultdict(int)
    for (e,o),c in p.items():
        ys=[YN[i] for i in e if i in YN]; rest=tuple(i for i in e if i not in YN)
        r[(t,rest,tuple(sorted(n[1] for n in ys)),tuple(sorted(n[2] for n in ys)),o)]+=c
    return {k:v for k,v in r.items() if v}
free=lambda p,t=0:{(t,)+k:v for k,v in p.items()}
