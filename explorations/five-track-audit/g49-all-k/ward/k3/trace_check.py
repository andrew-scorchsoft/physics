"""for general K: every charge maps the overall trace of lambda to a multiple of Tr W only"""
from susy_full import *
p=1000003; c=(1,)*6; kr=basis_null(rank_sparse(rows(c).values(),p),nb*nf,p); ok=0
for q,r in weightvecs(kr):
    ns,inv,ny=solve(c,p,r); n=ns[0]; s=pow(n[ny+5],-1,p); v=defaultdict(dict)
    for k,val in n.items():
        if k<ny: be,m=inv[k]; v[be][m]=val*s%p
    for ad in range(2):
        for A in range(4):
            t={}
            for i in range(K): padd(t,v.get(F['l',ad,A,gl.index((i,i))],{}))
            t={k:x%p for k,x in t.items() if x%p}
            if t:
                hit=[(a,b) for a in range(2) for b in range(a,2) for w in [{k:x for k,x in tr(W[a][b]).items() if x}] if set(w)==set(t) and len({x*pow(w[k],-1,p)%p for k,x in t.items()})==1]; assert len(hit)==1; ok+=1
print('K',K,'charges',len(kr),'trace-lambda variations proportional to a single Tr W component:',ok)
