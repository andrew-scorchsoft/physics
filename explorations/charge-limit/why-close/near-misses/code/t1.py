from star import *
import time
t=time.time()
for A0q in np.linspace(1.5,4,11):
    s=shoot(0.1,A0q/2.,2.,2.); print(A0q,s.t[-1],s.y[:,-1],s.status)
print(time.time()-t)
