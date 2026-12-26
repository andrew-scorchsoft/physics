"""Referee 2: least Lambda(1.4) of slow-stable stars beyond the 2-sun star at s=1/3, and the lowest squared frequency either side of the end."""
from referee2_crit import *
def lmin(model,nt,s,N=60):
    E=first(model,nt,s)
    if E is None: return None
    C=curve(E,s,0,1.4,N,np.geomspace(.03,1.5,60)); G=[x['dh'] for x in C if x['nodes']==0]
    if not G: return None
    a=max(G); b=min(x['dh'] for x in C if x['dh']>a)
    for _ in range(25):
        c=.5*(a+b); a,b=(c,b) if ind(E,s,dejump(E,s,c,1.4),c,0,N)['nodes']==0 else (a,c)
    return ind(E,s,dejump(E,s,a,1.4),a,0,N),a,E
if __name__=='__main__':
    for nt in (.75,1,1.25,1.5,2):
        r={m:lmin(m,nt,1/3) for m in READ}; print(nt,{m:(round(q[0]['Lam'],1),round(q[0]['R'],2)) for m,q in r.items() if q},flush=True)
    S,d0,E=lmin('SLy',1,1/3)
    for f in (.98,1.02):
        d=d0*f; T=tail(E,1/3,dejump(E,1/3,d,1.4)); a,b=-3.,3.
        for _ in range(40):
            c=.5*(a+b); q=T.star(E.h+d,0,120,c); a,b=(c,b) if q['nodes']==0 and q['F']>0 else (a,c)
        print('core depth x%.2f: lowest omega^2 %+.3f'%(f,a))
