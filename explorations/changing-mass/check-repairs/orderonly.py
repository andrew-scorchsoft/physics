"""Check of the order-only factor Q' (repair 3). A is held fixed and has a pair of twins, so some cells are bad.
Everything the rule uses is read from the order: relations between A points, and between a B point and A.
The mean of Q' over B should be G_r(p,q), with p and q placed inside strips that they share with good points."""
import itertools, random, math, sys
random.seed(5)
rhoB=4.0
A=[(.15,.35),(.40,.90),(.47,.80),(.62,.20),(.85,.55)]           # pattern 2 5 4 1 3: the 5 and the 4 are twins
rel=lambda a,b: 1 if a[0]<b[0] and a[1]<b[1] else (-1 if a[0]>b[0] and a[1]>b[1] else 0)
n=len(A)
order=[[rel(a,b) for b in A] for a in A]
# every way of giving A ranks (u from pi, v from sg) that reproduces the order
P=list(itertools.permutations(range(n))); real=[]
for pi in P:
    if any(order[i][j]==1 and pi[i]>pi[j] for i in range(n) for j in range(n)): continue
    for sg in P:
        if all(rel((pi[i],sg[i]),(pi[j],sg[j]))==order[i][j] for i in range(n) for j in range(i)): real.append((pi,sg))
def cells(rk):
    pi,sg=rk; T={}
    for a in range(n+1):
        for b in range(n+1):
            z=(a-.5,b-.5); T.setdefault(tuple(rel(z,(pi[i],sg[i])) for i in range(n)),set()).add((a,b))
    return T
half=[r for r in real if r<=(r[1],r[0])]                          # one of each flipped pair, chosen blindly
# line the choices up: flip a member if that agrees better with the first one
def agree(r,s): return sum(x==y for x,y in zip(r[0]+r[1],s[0]+s[1]))
half=[r if agree(r,half[0])>=agree((r[1],r[0]),half[0]) else (r[1],r[0]) for r in half]
maps=[cells(r) for r in half]
good={}
for t in maps[0]:
    if all(t in m and len(m[t])==1 for m in maps) and len({next(iter(m[t])) for m in maps})==1: good[t]=next(iter(maps[0][t]))
print(f"{len(real)} rankings of A, {len(half)} after removing flips; good cells {len(good)} of {(n+1)**2}")
r={c:random.choice([0,1,4,9,12]) for c in good.values()}
goodcells=set(good.values())
def chain(pts):                                                   # pts = (urank,vrank,label): chain sum
    pts=sorted(pts); w=[]; tot=1.
    for i,(a,b,l) in enumerate(pts):
        x=-l/(2*rhoB)*(1+sum(w[j] for j in range(i) if pts[j][1]<b)); w.append(x); tot+=x
    return tot/2
memo={}
def Qp(cs):
    us=tuple(sorted(c[0] for c in cs)); vs=tuple(sorted(c[1] for c in cs)); k=(us,vs)
    if k in memo: return memo[k]
    s=c=0; m=len(us)
    for q in itertools.permutations(range(m)):
        if all((us[i],vs[q[i]]) in goodcells for i in range(m)):
            s+=chain([(i,q[i],r[(us[i],vs[q[i]])]) for i in range(m)]); c+=1
    memo[k]=s/c; return memo[k]
# the listed cells may be the true ones or their mirror image; find which, only to compute the target
def truecell(z): return (sum(a[0]<z[0] for a in A),sum(a[1]<z[1] for a in A))
z=(.3,.6); 
def lab(zz,flip):
    c=truecell(zz); c=(c[1],c[0]) if flip else c
    return r.get(c,0)
def typ(z): return tuple(rel(z,a) for a in A)
flip=None
for f in (False,True):
    if all((lambda c:(c[1],c[0]) if f else c)(truecell(z))==good[typ(z)] for z in [(random.random(),random.random()) for _ in range(500)] if typ(z) in good): flip=f
print("listed cells are the true ones" if flip is False else "listed cells are the mirror image" if flip else "MISMATCH")
def G(p,q,M=600):
    U,V=q[0]-p[0],q[1]-p[1]; h=U*V/M/M; prev=[.5]*(M+1)
    for i in range(M):
        cur=[.5]; u=p[0]+(i+.5)*U/M
        for j in range(M):
            e=lab((u,p[1]+(j+.5)*V/M),flip)*h/8
            cur.append(((cur[j]+prev[j+1])*(1-e)-prev[j]*(1+e))/(1+e))
        prev=cur
    return prev[M]
for p,q in (((.0,.0),(1.,1.)),((.07,.1),(.93,.97)),((.2,.25),(.7,.93))):
    area=(q[0]-p[0])*(q[1]-p[1]); s=s2=0; S=40000; fall=0
    for _ in range(S):
        m=0; x=random.expovariate(1)
        while x<rhoB*area: m+=1; x+=random.expovariate(1)
        B=[(random.uniform(p[0],q[0]),random.uniform(p[1],q[1])) for _ in range(m)]
        g=[(b,good[typ(b)]) for b in B if typ(b) in good]
        if len(g)<=7: x=Qp([c for _,c in g])
        else: x=chain([(b[0],b[1],r[c]) for b,c in g]); fall+=1     # same mean; saves time
        s+=x; s2+=x*x
    print(f"p={p} q={q}: mean of Q' {s/S:.5f} +- {math.sqrt((s2/S-(s/S)**2)/S):.5f}   target G_r {G(p,q):.5f}   (large webs done by plain sum: {fall/S:.1%})")
