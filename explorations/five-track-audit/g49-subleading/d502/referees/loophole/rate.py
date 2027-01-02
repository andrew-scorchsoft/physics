"""(a) scalar charge-rate H^1 at weight 2 with D3 sources; (b) response of exact terms with spectator slice;
(c) relation between rate on w and rate on spectator: generator c ws bs."""
from eng import *
import pickle,sys
sys.path.insert(0,'../a2'); from resp import response
from collections import Counter
from ext_maps import cone,free
fam=lambda m:' '.join(f'{g}{n}' for g,n in sorted(Counter(x.rstrip('0123456789') for x in nm(m)).items()))
ok=True
B1=[p for s,p in invariants(4,1)]; B0=[p for s,p in invariants(4,0)]; d1=[d(p) for p in B1]; d0=[d(p) for p in B0]
for n,Q in(('free',free),('cone',cone)):
    N=rk([Q(p) for p in B1]); ri=rk([Q(p) for p in d0]); kk=N-rk([Q(p) for p in d1]); 
    vv=N-rk([{**Q(a),**Q(viol(p),1)} for p,a in zip(B1,d1)]); vi=ri-rk([Q(viol(p)) for p in d0])
    print('scalar rate gh1 weight 2',n,'dim',N,'closed',kk,'exact',ri,'H1',kk-ri,'| with disk rule',vv-vi); ok&=(vv==vi)
res=lambda p:{m:c for m,c in p.items() if not any(x[0] in 'ypqC' for x in nm(m))}
K=[]
for s,p in invariants(12,-1):
    if res(p)==p: K.append(p)
print('strict (gamma=0, no source) generators',len(K)); nz=0
cs=VID['cs'][1]; gp1=V('g')
for p in K:
    O=res(d(p)); O0={m:c for m,c in O.items() if 'c' not in nm(m)}
    kap=add(*[sc(c,{(tuple(i for i in m[0] if i!=cs),()):1}) for m,c in p.items() if 'cs' in nm(m) and 'c' in nm(m) and len(m[1])==1]) if any('cs' in nm(m) for m in p) else {}
    r0=response(O0,3); rt=response(add(O0,sc(-1,mul(gp1,kap))),3)  # -<O0>/g + <kappa>, kappa = spectator rate
    z=all(o==0 and e==0 and not dv for o,e,dv in rt); nz+=not z
    if kap or not z: print('  ',fam(next(iter(p))),'body',[(str(o),str(e)) for o,e,_ in r0][:3],'body+spectator rate zero:',z)
print('generators with nonzero gauge-divided response',nz); ok&=(nz==0)
Ka=[p for p in K if set(fam(m) for m in p)=={'bs1 c1 ws1'}][0]
O=res(d(Ka)); tot=Counter()
for m,c in O.items(): tot[fam(m)]+=1
print('generator c w* wbar*:',dict(tot))
for m,c in list(O.items())[:40]:
    if fam(m) in('b1 c1 w2 ws1','F1 c1 w1 ws1'): print('   ',c,name(m))
sys.exit(0 if ok else 1)
