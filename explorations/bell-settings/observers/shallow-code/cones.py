import itertools, random
def fwd(S, layers, n):
    S=set(S)
    for L in layers:
        for (a,b) in L:
            if a in S or b in S: S|={a,b}
    return S
def bwd(S, layers, n):
    S=set(S)
    for L in reversed(layers):
        for (a,b) in L:
            if a in S or b in S: S|={a,b}
    return S
def analyse(layers,n,Ip):
    I=bwd(fwd(bwd(fwd(Ip,layers,n),layers,n),layers,n),layers,n)
    Ic=set(range(n))-I
    NfI=fwd(I,layers,n); NfIc=fwd(Ic,layers,n)
    e=NfI&NfIc; intr=NfI-e
    estar=fwd(bwd(e,layers,n),layers,n)
    Z=fwd(Ip,layers,n)
    return I,e,intr,estar,Z
if __name__=="__main__":
    random.seed(1)
    n=10
    best=None
    for trial in range(20000):
        layers=[]
        for d in range(2):
            perm=list(range(n)); 
            off=d%2
            L=[(i,i+1) for i in range(off,n-1,2) if random.random()<0.6]
            layers.append(L)
        for k in (2,3):
            for Ip in itertools.combinations(range(n),k):
                I,e,intr,estar,Z=analyse(layers,n,set(Ip))
                if len(e)>=2 and len(I)<n-1 and not (Z&estar):
                    sc=(len(e),-len(I))
                    if best is None or sc>best[0]:
                        best=(sc,layers,Ip,I,e,intr,estar,Z)
    print(best)
