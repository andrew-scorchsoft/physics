"""Order-15 CHL model (1.3.5.15): the short proof's numbers, and a direct lattice check in the untwisted sector.  usage: check15.py reps.npz"""
from kfull import *
m={1:1,3:1,5:1,15:1}
for k in (1,3,5):
    i=info(powshape(m,k));M=15//k;print(f'sector k={k}: shape {name(powshape(m,k))}, lowest left energy {i["E"]} = -1/{M};  charge (1/15 winding, momentum y): k*Q has Q^2/2 = {k}y/{M}')
    y=next(y for y in range(15) if k*y%M==2%M);print(f'   y={y}: Q^2/2 = 2/{M} mod 1, so Delta = -2/{M} (below the lowest energy, impossible) or >= 1-2/{M} > 0: too heavy')
T=R[name(m)].astype(object);BI=intker(T-np.eye(24,dtype=object));GI=BI@Gr@BI.T;KK=intker(Gr@BI.T);GK=KK@Gr@KK.T
print('fixed lattice det',int(pm(GI).matdet()),' coinvariant det',int(pm(GK).matdet()))
v=pari.qfminim(pm(GK),2)[0];print('roots in coinvariant lattice:',int(v))
