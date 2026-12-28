import sys; sys.path.insert(0,'code')
from dig import polys
import numpy as np
c=[p for p in polys('state/maxO.txt') if len(p)>6][0]; a=6+(c[:,0]-47)/110.5; O=(435.051-c[:,1])/21.302
np.savetxt('state/Opub.dat',np.c_[a,O])
print('pub O2',[(x,round(float(np.interp(x,a,O)),3)) for x in(6.27,6.5,7,7.5,8,8.05,8.5,9,9.5,9.77,9.94)])
c=[p for p in polys('state/last.txt') if len(p)==32][1]; a=4+(c[:,0]-599)/74.168; q=0.6+(455-c[:,1])/890
np.savetxt('state/qminpub.dat',np.c_[a,q])
print(np.round(np.c_[a,q],4).tolist())
