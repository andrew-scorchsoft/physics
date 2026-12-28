import sys; sys.path.insert(0,'code')
from dig import polys
import numpy as np
c=[p for p in polys('state/kret.txt') if len(p)>6][0]
q=0.96+(c[:,0]-131.895)*0.01/87.401; K=(402-c[:,1])/0.1513912
np.savetxt('state/kretpub.dat',np.c_[q,K])
for a,b in zip(q[::6],K[::6]): print(round(a,4),round(b,1),1/b)
print(q[-1],K[-1]); s=np.polyfit(q[:6],1/K[:6],1); print('extrap',-s[1]/s[0]); s=np.polyfit(q[:2],1/K[:2],1); print(-s[1]/s[0])
