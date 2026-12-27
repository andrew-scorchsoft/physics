from pde import *; import time
for nz in (12,18,24):
    s=S2(nz,1,2,2.); U=s.dirvals(.1); a=.1
    for a in (.1,.3,.5,.6,.65): r=s.solve(U,a); assert r is not None; U=r[0]
    i=s.info(U,.65); print(nz,'bare a=.65 xi2',i['xi2'],'K near axis',i['K'][-1])
