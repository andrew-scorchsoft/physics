import sys;sys.argv=['x','none']
from thr import *
for x in [7,10,30]:
    f=lambda b:mono(x,b)[0]
    b=bis(f,3/x**4,40/x**4,12);print('b2',x,b,b*x**4,f(3/x**4)<0,flush=True)
