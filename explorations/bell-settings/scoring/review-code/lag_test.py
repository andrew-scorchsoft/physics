from pauli import *
import time
for n in [1,2,3]:
    t=time.time(); L=lagrangians(n); print(n,len(L),time.time()-t)
