from slnc import *
import time
V=lor(1,0,F5)
for D in range(1,6):
    t=time.time(); print("SL(10,C) V=(2,1)5 D",D,"N0 anomaly-free",run(V,D),"without",run(V,D,anom=False),round(time.time()-t,1),flush=True)
