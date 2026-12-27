from slnc import *
import itertools,time,sys
s=sm(1,1,0)
P=[('Q',sm(3,2,1)),('u',sm(-3,1,-4)),('d',sm(-3,1,2)),('L',sm(1,2,-3)),('e',sm(1,1,6))]
D=int(sys.argv[1]); t0=time.time(); res=[]
for S in itertools.product((0,1),repeat=5):
    if S[0]==1: continue   # overall conjugation
    for p in range(0,4):
        for q in range(0,4):
            X=sum((P[i][1] for i in range(5) if not S[i]),[])+p*s; Y=neg(sum((P[i][1] for i in range(5) if S[i]),[]))+q*s
            V=lor(1,0,X)+(lor(0,1,Y) if Y else [])
            N=run(V,D,verbose=False)
            res.append((N,len(V),''.join(P[i][0] for i in range(5) if S[i]),p,q))
res.sort(key=lambda r:(r[0]==0,r)); 
for r in res[:40]: print("N0",r[0],"n",r[1],"in (1,2)bar:",r[2] or '-',"singlets p,q",r[3:])
print(len(res),sum(1 for r in res if r[0]==0),round(time.time()-t0))
