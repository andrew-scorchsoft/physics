"""How far from the light cone the 'hidden wave' is spread: kappa(T)=2 pi int_0^{T^2}(<K_m>-true) d(tau^2).
If it were exactly a massless wave, kappa(T) would reach kappa within a few spacings."""
import numpy as np
from scipy.interpolate import CubicSpline
from kick import err,k
from kappa import direct0
for ml in(.1,.3):
    y=np.concatenate([np.linspace(0,12,24001),np.geomspace(12,60/ml,60000)[1:]]); E=err(y,ml)
    f=2*np.pi*(E+np.exp(-k*y**4)/(2*np.pi*np.sqrt(6)))*2*y
    I=np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*np.diff(y))])-1; K=direct0(ml)[0]
    print(f'm l={ml}: kappa={K:.3e};  kappa(T)/kappa at T/l=4,6,10:',[round(float(np.interp(T,y,I)/K),3) for T in(4,6,10)],' at mT=1,3,10,30:',[round(float(np.interp(x/ml,y,I)/K),3) for x in(1,3,10,30)])
