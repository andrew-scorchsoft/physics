import numpy as np
def rm(x,D):
    q=x*D;m2=D*(D-3);p=[9+6*m2-3*q*q, 3+m2-q*q, .25] # in X=r^2
    return np.sqrt(np.sort(np.roots(p)))
for D,xs in((8,(1,1.005,1.01,1.02,1.05,1.1,1.12,1.126,1.1259,1.135,1.138)),(6,(1,)),(7,(1,)),(10,(1,1.02))):
    for x in xs: print(D,x,rm(x,D))
for D in(2,5,6,7,8,10,11.6119): print(D,2*D*(D-3)+3,np.sqrt(max(0,2*D*(D-3)+3))/D)
for x in(1.139,1.15,1.2): 
    q=8*x; print('above',x,np.sqrt([z for z in np.roots([249-3*q*q,43-q*q,.25]) if z>0]))
