import numpy as np
from fin import FN,test
n=4;d=5
for k,ep_,lb,Ht in[(.5,None,3,6.),(.3,None,3,10.),(.3,.1,5,None)]:
    if Ht: N=Ht; ep=1-(d+k)/((n-1)*(N-1))
    else: ep=ep_; N=1+(d+k)/((n-1)*(1-ep))
    test(FN(n,N,np.exp(lb),ep),b0=0.25)
# smooth convex extension beyond phi_h instead of a wall
for lb in(1.,2.):
    N=1+(5.5)/(3*.9); F=FN(n,N,np.exp(lb),.1); L=20*abs(F.U0(F.phh)); F=FN(n,N,np.exp(lb),.1,ext=L); print('extension: U1',F.U1,'2nd deriv',2*L); test(F,b0=.25,ext=1.0,dt=.004,h=.003)
