import time; from rays import *; from g3 import G3
d=pickle.load(open(H+'v8lo_last.pkl','rb')); print({k:(v if np.isscalar(v) else type(v)) for k,v in d.items()})
import resource
g=G3(d['nt'],d['y'],8.,8.,d['al']); g.setref(d['Ur']); t=time.time(); R,dd=g.F(d['U'],d['a']); print('residual',np.abs(R).max(),time.time()-t); t=time.time(); g.lin(d['U'],d['a']); print('grid',g.ny,g.nt,'one Newton/shift-invert solve %.0fs'%(time.time()-t),'peak MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e3)
