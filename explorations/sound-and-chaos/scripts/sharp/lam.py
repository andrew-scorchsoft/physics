# refined Lambda floor: delta>=d e^{-L}[(L-1+e^-L)^2/D+L+1-al*a], D=1/2+logLam, vs zero-cost family exponent al-1
import numpy as np
P=np.r_[1:50:.01,50:12000:.5];L=(P-1-np.log(P))/2;a=(P+2+1/P)/2
for al in(1.5,2.,3.):
    for lg in(10,100,1000):
        D=.5+lg;v=(L-1+np.exp(-L))**2/D+L+1-al*a;g=v>0;print(al,lg,'lower exponent',-(np.log(v[g])-L[g]).max()/lg,'family',al-1,'explicit eq(15) kappa',2*al-1)
