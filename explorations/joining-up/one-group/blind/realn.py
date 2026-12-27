from slnc import *
import time
s=sm(1,1,0);F=FAM+s;Fb=neg(F)
for nm,W in (("15",FAM),("16",F),("17=16+1",F+s),("16+16b+16",F+F+Fb),("16+16",F+F)):
    V=lor(1,0,W)+lor(0,1,neg(W))
    for D in (2,3,4,5):
        t=time.time(); print("SL(%d,R) W=%s D=%d N0="%(len(V),nm,D),run(V,D,verbose=False,complexG=False),round(time.time()-t,1),flush=True)
        if time.time()-t>8: break
