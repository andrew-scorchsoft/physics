import sys;sys.argv=['x','none']
from thr import *
for x in [.9,.93]:
    print('b1',x,bis(lambda b:trace(x,b)[-1,2]-.677495,250,5000,11),flush=True)
for b in [100,125,150,200,300,1000]:
    lo,hi=.9,1.0756
    for _ in range(11):
        m=(lo+hi)/2
        if trace(m,b)[-1,2]<.677495:lo=m
        else:hi=m
    print('x_c at b',b,hi,flush=True)
