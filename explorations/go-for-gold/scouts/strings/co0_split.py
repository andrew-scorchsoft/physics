import re
src=open('co0_scan.py').read().split("print('distinct")[0].replace('400000','120000')
exec(src)
def kof(S,N): return next(k for k in range(1,N+1) if N%k==0 and all(x in S for x in range(0,N,k)))
out=[]
for c in cls:
    D=dict(c);N=1
    for q,_ in c: N=lcm(N,q)
    for M_ in (5,8,10,12):
        if D.get(M_,0)>=2:
            e=D[M_]
            for u in range(1,M_//2+1):
                if gcd(u,M_)>1: continue
                L={0}
                for q,m in c:
                    for i in range(q):
                        if gcd(i,q)==1 and not(q==M_ and i in(u,M_-u) and m==2): L.add(i*N//q)
                S={(x+y)%N for x in L for y in(0,u*N//M_,-u*N//M_)}
                out.append((kof(S,N),N,len(S),M_,u,c))
for o in sorted(out,reverse=True)[:25]: print(o)
