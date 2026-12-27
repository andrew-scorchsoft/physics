from lib import *
import time
r0=np.array([1,.9,.8,.7287,.6,.4,.3,.25,.24,.236,.234,.23])
for r in r0:
    a=np.sqrt(r*r*(1+2*r-3*r*r));t=time.time();o=shoot(r*r,a/r,1.,0.)
    print(r,a,o[:6],time.time()-t)
