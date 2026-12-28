from op import *
import time
b=Bg(D_+'D2A10_985.npz');print('De',b.De,'q/qW',b.q/b.De,'a',b.a,'z0',b.z0,b.P.par())
t=time.time();o=Op(b,20,10,0,-2,3);print('time',time.time()-t,'decouple',o.decouple)
i=np.argsort(-o.onshell[0])[:5];print([(round(o.S[k],2),round(o.XI[k],2),o.onshell[0][k]) for k in i])
