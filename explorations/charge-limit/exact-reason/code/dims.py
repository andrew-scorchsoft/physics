from heavy import *
import math
s,u,X,det=findc(4,70,16.,2.,-.09)
X4,u4=X,u
def go(ds,X,u,L=16.):
    for d in ds:
        s=Heavy(d,70,L,2.)
        try:u,X,det,g=saddle(s,u,X)
        except Exception as e:print(d,'fail',e);return
        o=s.obs(u);print("d=%.3f c=%.9f  c/d=%.5f Uinf=%.5f det=%.3g X=%s"%(d,u[-1],u[-1]/d,o['Uinf'],det,X),flush=True)
go(np.arange(4,3.0,-.1),X4,u4)
go(list(np.arange(4,10.01,.25))+list(np.arange(10.5,20,.5)),X4,u4)
