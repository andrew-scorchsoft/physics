import sys; sys.path.insert(0,'/tmp/claude-0/s/069628448717/scratchpad/blind')
from common import *
import time,pickle
gs=prep(load()); t=time.time(); out={}
for nm,mode,th in(('acc','g',0.),('rho','g',np.pi/4),('radius','g',np.pi/2),('pot','g',-np.pi/4),('free','g',None)):
    p,f=fit(gs,mode,th); L=nll(p,gs,mode,th,True); out[nm]=(p,f,L)
    print(nm,round(f,1),np.round(p,2),'scatter dex',round(np.hypot(np.exp(p[4]),np.exp(p[6]))/LN10,3),'theta deg',np.degrees(p[7]) if th is None else np.degrees(th),round(time.time()-t),flush=True)
rng=np.random.default_rng(0); I=rng.integers(0,len(gs),(5000,len(gs)))
for q in('rho','radius','pot'):
    d=(out[q][2]-out['acc'][2]); b=d[I].sum(1); print(q,'dlnL vs acc (positive=worse)',d.sum().round(1),'+-',b.std().round(1),'galaxies preferring acc',np.mean(d>0).round(2))
pickle.dump(out,open('b.pkl','wb'))
