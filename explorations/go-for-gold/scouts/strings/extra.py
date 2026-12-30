src=open('co0_scan.py').read().split("print('distinct")[0]
exec(src)
def kof(S,N): return next(k for k in range(1,N+1) if N%k==0 and all(x in S for x in range(0,N,k)))
print('Phi1 multiplicities seen',Counter(dict(c).get(1,0) for c in cls))
for c in cls:
    if dict(c).get(1,0)==3: print('m1=3',c)
# fraction missing for 24-class
def show(N,L,R):
    S={(x+y)%N for x in L for y in R};print(N,'missing',sorted(set(range(N))-S),'k',kof(S,N))
u=lambda q,N:{i*N//q for i in range(q) if gcd(i,q)==1}
show(8,u(8,8)|u(4,8)|{0},{0})
show(24,u(24,24)|u(12,24)|{0},{0,4,20})
# how large could k be? chains of cyclotomic factors linked by prime-power ratios, right plane Phi_M^2, left degree 20
def pp(n):
    ps=[p for p in range(2,n+1) if n%p==0 and all(p%r for r in range(2,p))];return len(ps)==1
def linked(a,b): 
    a,b=max(a,b),min(a,b);return a%b==0 and a>b and pp(a//b)
idx=[n for n in range(1,67) if phi(n)<=20]
import itertools
res=set()
for M_ in(3,4,6):
  for r in range(1,4):
    for s in itertools.combinations([n for n in idx if n!=M_],r):
        if sum(phi(x) for x in s)>20: continue
        # connected with M_, rest filled by repeats of any of s or M_
        comp={M_};ch=True
        while ch:
            ch=False
            for x in s:
                if x not in comp and any(linked(x,y) for y in comp): comp.add(x);ch=True
        if len(comp)<r+1: continue
        N=1
        for x in comp:N=lcm(N,x)
        L={0}
        for x in s: L|=u(x,N)
        rem=20-sum(phi(x) for x in s)
        fill=any(rem==sum(c*phi(x) for c,x in zip(cs,list(s)+[M_])) and cs[-1]==0 for cs in itertools.product(range(0,11),repeat=r+1)) if r<3 else rem==0 or any(rem%phi(x)==0 for x in s)
        if not fill: continue
        S={(x+y)%N for x in L for y in(0,N//M_,-N//M_)}
        res.add((kof(S,N),N,M_,s))
print('char-poly level only (existence and root states NOT checked):',sorted(res,reverse=True)[:12])
