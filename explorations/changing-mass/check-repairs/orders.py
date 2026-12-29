"""Check of the rank fact WITHOUT Gallai: classes of 'left of' choices forced on one another (Gamma classes).
Claim: if a permutation of N>=5 has no interval of size 3..N-1, then the forced classes are one class touching every
point (or none), plus one single-pair class for each pair of unrelated twins. Also the expected number of intervals."""
import itertools, random, math
def intervals(s):
    n=len(s); out=[]
    for a in range(n):
        lo=hi=s[a]
        for b in range(a+1,n):
            lo=min(lo,s[b]); hi=max(hi,s[b])
            if hi-lo==b-a: out.append(b-a+1)
    return out
def classes(s):
    n=len(s); adj=[[False]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            if s[i]>s[j]: adj[i][j]=adj[j][i]=True
    E=[(i,j) for i in range(n) for j in range(i+1,n) if adj[i][j]]
    par={e:e for e in E}
    def f(e):
        while par[e]!=e: par[e]=par[par[e]]; e=par[e]
        return e
    k=lambda a,b:(a,b) if a<b else (b,a)
    for a in range(n):
        nb=[b for b in range(n) if adj[a][b]]
        for x in range(len(nb)):
            for y in range(x):
                if not adj[nb[x]][nb[y]]: par[f(k(a,nb[x]))]=f(k(a,nb[y]))
    C={}
    for e in E: C.setdefault(f(e),[]).append(e)
    return list(C.values())
def ok(s):
    n=len(s); big=0; tw=0
    for c in classes(s):
        V={v for e in c for v in e}
        if len(V)==2:
            i,j=sorted(V)
            if not(j==i+1 and abs(s[i]-s[j])==1): return False
            tw+=1
        elif len(V)==n: big+=1
        else: return False
    return big<=1
for n in (5,6,7,8):
    t=g=0
    for s in itertools.permutations(range(n)):
        if any(3<=k<=n-1 for k in intervals(s)): continue
        t+=1; g+=ok(s)
    print(f"N={n}: orders with no interval of size 3..N-1: {t}; claim holds on {g}")
random.seed(1)
for n in (20,60):
    t=g=0
    for _ in range(400 if n==20 else 60):
        s=list(range(n)); random.shuffle(s)
        if any(3<=k<=n-1 for k in intervals(s)): continue
        t+=1; g+=ok(s)
    print(f"N={n}, random: {t} without such intervals; claim holds on {g}")
for n in (10,30,100,1000):
    e=sum((n-k+1)**2/math.comb(n,k) for k in range(3,n))
    print(f"N={n}: expected number of intervals of size 3..N-1 = {e:.4f}; times N = {e*n:.2f} (tends to 10)")
