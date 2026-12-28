import numpy as np, scipy.integrate as si, scipy.optimize as so
f=lambda z: z*z*si.quad(lambda r:r*(r*r+z*z)**-1.5*(1+r*r)**-4,0,np.inf,epsabs=1e-13)[0]
o=so.minimize_scalar(lambda z:-f(z),bounds=(.05,3),method='bounded'); print('probe z',o.x,'a',1/f(o.x))
from hv import *
G=build(.5,10,10); q=G.init()
for nm in G.names: q[nm][:,5]=np.sqrt((1+3*.25)/(1+6*.25))/(G.els[nm].ref.zz*G.els[nm].ref.w+1e-300)
rb,ri=G.residual(q,7.,mu8); 
for nm in('T1','T2','N1','N2'): print(nm, np.abs(ri[nm].reshape(-1,9,6)[[0,2,4,6]]).max(1).round(8).tolist())
G=build(1e-9,10,10,len1=5); q=G.init(); rb,ri=G.residual(q,7.,mu8)
for nm in ('E1','Qa','Qb','F1','F2'):print(nm,np.abs(ri[nm]).max(0))
