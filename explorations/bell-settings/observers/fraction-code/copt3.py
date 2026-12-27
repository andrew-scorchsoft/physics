import numpy as np
from math import pi, sqrt, erf, exp
beta=(2/pi)**1.5
# side factor for l=3 on a grid: P(|g2|+|g3|<=a), computed once
y=np.linspace(0,0.5,50001); dy=y[1]-y[0]; hn=np.sqrt(2/pi)*np.exp(-y**2/2)
from scipy.signal import fftconvolve; d=fftconvolve(hn,hn)[:len(y)]*dy; cdf=np.cumsum(d)*dy
side=lambda a: np.interp(a,y,cdf)
best=(0,)
for H in np.linspace(0.3,3,271):
    pk=3*(erf((2*pi-2)/H/sqrt(2))-erf(2/H/sqrt(2)))
    for k0 in np.linspace(0.002,0.2,199):
        gain=0.25-2.25*beta*sqrt(k0/2)
        if gain<=0: continue
        p=pk*side(k0/H); c=p*gain/(2*2.25*beta*3**0.25*sqrt(2*H))
        if c>best[0]: best=(c,H,k0,p)
print("l=3 exact side factor: c_l=%.3g at H=%.2f k0=%.3f p=%.3g"%best)
