"""The spectator has its own trivial symmetry: K_z = c z* zbar* (weight 6, gh -1, allowed by the disk rule).
d K_z changes the RAW charge rate of z by chi_t^2 (and a triplet D_t part) without touching the active action."""
from spec import *
from collections import Counter
sys.path.insert(0,'../a2'); from resp import response
cc=V('c')
Kz=[p for s,p in invariants(12,-1) if {x.rstrip('0123456789') for m in p for x in nm(m)}=={'c','Ws','Bs'}]
assert len(Kz)==1; K=Kz[0]; K=add(K,subst(K,{VID['c']:V('C')})); assert not viol2(K)  # c_true = c'+c3
strict=lambda p:{m:c for m,c in p.items() if not any(x[0] in 'ypqC' for x in nm(m))}
O=strict(dl(K)); assert O and dl(dl(K))=={}
fam=Counter(' '.join(f'{g}{n}' for g,n in sorted(Counter(x.rstrip('0123456789') for x in nm(m)).items())) for m in O); print('d(c z* zbar*) strict part:',dict(fam))
assert not any('F' in f for f in fam)           # flux free
assert all(any(x[0] in 'WBQR' or x[:2] in('Ws','Bs','Ms','Ns') for x in nm(m)) for m in O)  # active action untouched
# coefficient of c * Pf(chi) * W0 * Ws0 : raw rate
r={name(m):c for m,c in O.items() if 'W0' in nm(m) and 'Ws0' in nm(m)}; print('terms in z_0 z_0*:',r)
pf=ac.CH2; a=sc(-1,mul(V('g'),pf)); out=response(a,3); z0=response(sc(-1,V('g')),3)
print('<chi^2>/leading at F^0,2,4 in units sqrt(2/pi):',[str(out[i][0]/z0[i][1]) for i in range(3)])
assert any('x' in k for k in r) and out[2][0]!=0
print('so the raw spectator rate is NOT invariant; only the rate modulo trivial symmetries (kappa, coefficient of c c*) is')
