from shoot import *
import time
t=time.time()
for e in (.25,.45):
    b=find(.1,1.0,2.0,e);s,ev=shoot(.1,b,e);print(e,b,ev,s.t[-1],s.y[:,-1],time.time()-t)
