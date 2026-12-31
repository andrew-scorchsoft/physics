import numpy as np
from model import *
rng=np.random.default_rng(5)
ms={y:Model(2,y4=y) for y in(1j,-1j,1,-1)}
for t in range(6):
    x=rng.normal(size=ms[1].nb)
    print([complex(np.round(pf(np.einsum('i,ijk',x,m.M))*1e-9,5)) for m in ms.values()])
m=ms[1j]
P=np.array([pf(np.einsum('i,ijk',rng.normal(size=m.nb),m.M)) for _ in range(3000)])
print('Pf phase: min cos',(P.real/abs(P)).min(),' max|Im/Re|',abs(P.imag/abs(P)).max(),' frac negative',(P.real<0).mean())
