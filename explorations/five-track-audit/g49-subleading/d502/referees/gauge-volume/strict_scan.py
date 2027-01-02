"""Uses a2's algebra engine (alg/action/basis/coh) but asks different questions.
(1) QME of S4. (2) H^1 of functions at weight 2 (spectator rate corrections R). (3) gamma^0 canonical generators K:
which ones keep the c-linear gauge generator strict, at F=0 and at generic F, and what they do to the integral."""
import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','blind'))
from coh import *
from resp import *
ny=lambda m:sum(1 for i in m[0] if EV[i][0]=='y')
hasF=lambda m:any(EV[i][0]=='F' for i in m[0])
gp=lambda s:[(a,b) for a,b in zip(GR,s) if b]
ok=True
# (2)
B1=invariants(4,1); B0=invariants(4,0)
d1=[delta(p) for s,p in B1]; d0=[delta(p) for s,p in B0]
r1,r0=rank(d1),rank(d0)
print('weight 2: gh0 dim',len(B0),[gp(s) for s,_ in B0]); print('gh1 dim',len(B1),[gp(s) for s,_ in B1]); print('rank d0',r0,'rank d1',r1,'=> H^1 dim',len(B1)-r1-r0)
ok&=(len(B1)-r1-r0==0)
# (3)
K=[(s,p) for s,p in invariants(12,-1)]
K0=[(s,p) for s,p in K if all(ny(m)==0 for m in p)]
print('gamma^0 generators',len(K0)); 
im=[{m:v for m,v in delta(p).items() if ny(m)==0} for s,p in K0]
cpart=lambda q:{m:v for m,v in q.items() if VID['c'][1] in m[1]}
def resp0(q):
    o=response(q,3); return [(str(x[0]),str(x[1]),{k:str(v) for k,v in x[2].items()}) for x in o]
for (s,p),q in zip(K0,im):
    print(gp(s),'cpart terms: F0',sum(not hasF(m) for m in cpart(q)),'F',sum(hasF(m) for m in cpart(q)),'resp(flux)',resp0(q)[:3], 'c0 part only',resp0({m:v for m,v in q.items() if m not in cpart(q)})[:3])
def strict(sel):
    rows={}
    for i,q in enumerate(im):
        for m,v in cpart(q).items():
            if sel(m): rows.setdefault(m,{})[i]=v
    return nullspace(list(rows.values()),len(im))
for nm,sel in (('F=0',lambda m:not hasF(m)),('generic F',lambda m:True)):
    N=strict(sel); print(nm,': strict-preserving K dim',len(N))
    for v in N:
        q=comb(v,im); c0={m:x for m,x in q.items() if m not in cpart(q)}
        r=resp0(c0)
        if any(x[0]!='0' or x[1]!='0' or x[2] for x in r): print('   NONZERO integral change',[(gp(K0[i][0]),str(x)) for i,x in v.items()],r)
sys.exit(0 if ok else 1)
